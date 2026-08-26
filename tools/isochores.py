#!/usr/bin/env python3
"""Test G+C content as the basis for a level between subband and segment.

The reason to try this is that it is the only candidate so far that does not
come from a cell at all.  Every measurement we have used until now — lamina
contacts, loop anchors — is made in some cell type and inherits that cell
type's idiosyncrasies.  Base composition is a property of the sequence, the
same in every cell of every person, and the 2013 lamina work found that the
domains that stay attached in every cell type are exactly the A/T-rich ones.
If composition alone reproduces the partition, we get it for free and
without the cell-type problem.

The thresholds are not mine.  They are the isochore families of the
published human isochore map: L1 below 37% G+C, L2 from 37 to 41, H1 from
41 to 46, H2 from 46 to 53, H3 above 53.

Usage:
    python3 tools/isochores.py --window 100000
"""

import argparse
import bisect
import glob
import gzip
import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "lad_partition", os.path.join(HERE, "lad_partition.py"))
lp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lp)

FAMILIES = [("L1", 0.0, 0.37), ("L2", 0.37, 0.41), ("H1", 0.41, 0.46),
            ("H2", 0.46, 0.53), ("H3", 0.53, 1.01)]
STAINS = ["gneg", "gpos25", "gpos50", "gpos75", "gpos100", "acen"]
CLASSES = ["always", "sometimes", "never"]


def load_sequence(path):
    parts = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                continue
            parts.append(line.strip())
    return "".join(parts).upper().encode()


def gc_windows(seq, window):
    """(start, end, gc) per window.  gc is None where the window is mostly
    unreadable sequence — the centromere and the telomere gaps are written
    as N, and a G+C fraction computed over a handful of real bases there
    would be noise presented as a measurement."""
    out = []
    for s in range(0, len(seq), window):
        chunk = seq[s:s + window]
        g = chunk.count(b"G") + chunk.count(b"C")
        a = chunk.count(b"A") + chunk.count(b"T")
        real = g + a
        out.append((s, s + len(chunk),
                    g / real if real >= len(chunk) * 0.5 else None))
    return out


def family_of(gc):
    if gc is None:
        return "gap"
    for name, lo, hi in FAMILIES:
        if lo <= gc < hi:
            return name
    return FAMILIES[-1][0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", default="data/seq/chr7.fa.gz")
    ap.add_argument("--window", type=int, default=100000)
    ap.add_argument("--merge-below", type=int, default=0)
    ap.add_argument("--xml", default=lp.XML)
    ap.add_argument("--cytoband", default="data/hg38.cytoband.tsv")
    args = ap.parse_args()

    seq = load_sequence(args.fasta)
    win = gc_windows(seq, args.window)
    real = [w for w in win if w[2] is not None]
    print("chromosome 7: {:,} bases, {} windows of {} kb, "
          "{} readable, overall G+C {:.1f}%".format(
              len(seq), len(win), args.window // 1000, len(real),
              sum(w[2] * (w[1] - w[0]) for w in real)
              / sum(w[1] - w[0] for w in real) * 100))

    blocks = lp.merge_runs([(s, e, family_of(g)) for s, e, g in win])
    blocks = lp.drop_fragments(blocks, args.merge_below)
    lo, hi = blocks[0][0], blocks[-1][1]
    span = hi - lo

    print("\nisochore families")
    print("  {:>6} {:>9} {:>8} {:>9} {:>12}".format(
        "family", "size", "share", "blocks", "median block"))
    order = [f[0] for f in FAMILIES] + ["gap"]
    for f in order:
        sel = [(s, e) for s, e, k in blocks if k == f]
        if not sel:
            continue
        sz = sorted(e - s for s, e in sel)
        cov = sum(sz)
        print("  {:>6} {:>6.1f} Mb {:>7.1f}% {:>9} {:>9.0f} kb".format(
            f, cov / 1e6, cov / span * 100, len(sel), sz[len(sz) // 2] / 1e3))

    tx = lp.transcribed_intervals(args.xml)
    ex = lp.exonic_intervals(args.xml)
    nb, nbd, frac, chance, ratio = lp.score(blocks, tx, lo, hi)
    print("\nboundary test")
    print("  blocks {}   interior boundaries {}".format(nb, nbd))
    print("  inside a transcribed region {:.1f}%   chance {:.1f}%   ratio {:.2f}"
          .format(frac * 100, chance * 100, ratio))

    print("\nwhat each family is made of")
    ex_rate = lp.overlap([(lo, hi)], ex) / span
    gene_rate = len(tx) / (span / 1e6)
    print("  {:>6} {:>11} {:>11} {:>11} {:>11}".format(
        "family", "genes/Mb", "vs chance", "exonic %", "vs chance"))
    for f in order:
        sel = [(s, e) for s, e, k in blocks if k == f]
        if not sel:
            continue
        cov = sum(e - s for s, e in sel)
        cs = [s for s, e in sel]
        n = 0
        for s, e in tx:
            i = bisect.bisect_right(cs, s) - 1
            if i >= 0 and sel[i][0] <= s < sel[i][1]:
                n += 1
        o = lp.overlap(sel, ex)
        print("  {:>6} {:>11.1f} {:>11.2f} {:>10.2f}% {:>11.2f}".format(
            f, n / (cov / 1e6), (n / (cov / 1e6)) / gene_rate,
            o / cov * 100, (o / cov) / ex_rate))

    # against the lamina classes
    per = [lp.read_lads(p, "all")
           for p in sorted(glob.glob(os.path.join(lp.LAD_DIR, "*_LADs.bed.gz")))]
    runs = lp.merge_runs(lp.sharing_profile(per))
    lad = lp.merge_runs(lp.classify(runs, len(per), False))
    print("\nG+C of each lamina class")
    print("  {:>10} {:>10} {:>12}".format("class", "mean G+C", "vs chromosome"))
    whole = sum(w[2] * (w[1] - w[0]) for w in real) / sum(w[1] - w[0] for w in real)
    for c in CLASSES:
        sel = [(s, e) for s, e, k in lad if k == c]
        num = den = 0.0
        for s, e, g in real:
            o = lp.overlap([(s, e)], sel)
            num += g * o
            den += o
        print("  {:>10} {:>9.1f}% {:>12.3f}".format(
            c, num / den * 100, (num / den) / whole))

    print("\nlamina class by isochore family (share of the family)")
    print("  {:>6}".format("") + "".join("{:>12}".format(c) for c in CLASSES))
    for f in order:
        sel = [(s, e) for s, e, k in blocks if k == f]
        if not sel:
            continue
        cov = sum(e - s for s, e in sel)
        row = "  {:>6}".format(f)
        for c in CLASSES:
            csel = [(s, e) for s, e, k in lad if k == c]
            row += "{:>11.1f}%".format(lp.overlap(sel, csel) / cov * 100)
        print(row)

    # against the subbands
    bands = []
    for line in open(args.cytoband):
        f = line.rstrip("\n").split("\t")
        if f[0] == "chr7":
            bands.append((int(f[1]), int(f[2]), f[3], f[4]))
    bands.sort()
    print("\nmean G+C by Giemsa stain")
    print("  {:>9} {:>10} {:>12}".format("stain", "mean G+C", "vs chromosome"))
    for k in STAINS:
        sel = [(s, e) for s, e, n, st in bands if st == k]
        if not sel:
            continue
        num = den = 0.0
        for s, e, g in real:
            o = lp.overlap([(s, e)], sel)
            num += g * o
            den += o
        if den:
            print("  {:>9} {:>9.1f}% {:>12.3f}".format(
                k, num / den * 100, (num / den) / whole))


if __name__ == "__main__":
    main()
