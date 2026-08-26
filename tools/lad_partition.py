#!/usr/bin/env python3
"""Test whether lamina-associated domains give a level between subband and
transcribed region.

The test is the one the user proposed: coverage percentages are not a fair
measure, because a partition into larger pieces automatically contains more
of anything.  What is fair is to ask where the *boundaries* fall.  A boundary
that lands in the middle of a transcribed region cuts an object the hierarchy
must not cut.  The chance baseline is the fraction of the chromosome that is
transcribed: a boundary thrown at random lands inside a transcribed region
that often.  A candidate partition is only worth having if its boundaries
land inside transcribed regions *less* often than chance.

Usage:
    python3 tools/lad_partition.py --subtype T1
    python3 tools/lad_partition.py --subtype all --merge-below 50000
"""

import argparse
import glob
import gzip
import os
import re
import xml.etree.ElementTree as ET

CHROM = "chr7"
LAD_DIR = "data/lads12"
XML = "examples/chr7_GRCh38_gencode_v50.xml"


def read_lads(path, subtype):
    """chr7 intervals from one cell type's LAD calls.

    The name column carries the subtype the paper assigns to each domain,
    written as T1LAD<n> or T2LAD<n>.  subtype "all" keeps both.
    """
    out = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3 or f[0] != CHROM:
                continue
            if subtype != "all":
                name = f[3] if len(f) > 3 else ""
                m = re.match(r"(T[12])LAD", name)
                if not m or m.group(1) != subtype:
                    continue
            out.append((int(f[1]), int(f[2])))
    out.sort()
    return out


def sharing_profile(per_cell):
    """Cut chr7 at every LAD edge and count, in each piece, how many of the
    cell types call it lamina-associated.  Returns (start, end, count) runs."""
    edges = {0}
    for ivs in per_cell:
        for s, e in ivs:
            edges.add(s)
            edges.add(e)
    edges = sorted(edges)
    import bisect
    counts = [0] * (len(edges) - 1)
    for ivs in per_cell:
        for s, e in ivs:
            i = bisect.bisect_left(edges, s)
            j = bisect.bisect_left(edges, e)
            for k in range(i, j):
                counts[k] += 1
    return [(edges[k], edges[k + 1], counts[k]) for k in range(len(counts))]


def classify(runs, n_cells, binary):
    """always / sometimes / never, or the two-class version."""
    def cls(c):
        if binary:
            return "always" if c == n_cells else "other"
        if c == n_cells:
            return "always"
        if c == 0:
            return "never"
        return "sometimes"
    return [(s, e, cls(c)) for s, e, c in runs]


def merge_runs(runs):
    out = []
    for s, e, c in runs:
        if out and out[-1][2] == c and out[-1][1] == s:
            out[-1] = (out[-1][0], e, c)
        else:
            out.append((s, e, c))
    return out


def drop_fragments(runs, floor):
    """Absorb any block shorter than floor into whichever neighbour is longer,
    then merge again.  A partition is not improved by slivers."""
    if floor <= 0:
        return runs
    changed = True
    runs = list(runs)
    while changed:
        changed = False
        for i, (s, e, c) in enumerate(runs):
            if e - s >= floor or len(runs) == 1:
                continue
            left = runs[i - 1] if i > 0 else None
            right = runs[i + 1] if i + 1 < len(runs) else None
            take_left = left is not None and (
                right is None or (left[1] - left[0]) >= (right[1] - right[0]))
            if take_left:
                runs[i - 1] = (left[0], e, left[2])
            else:
                runs[i + 1] = (s, right[1], right[2])
            runs.pop(i)
            runs = merge_runs(runs)
            changed = True
            break
    return runs


def transcribed_intervals(xml_path):
    """Union of the transcribed stretches, read from the built hierarchy.

    A transcribed region that holds exactly one segment is written as a
    segment, so both tags have to be collected; segments nested inside a
    transcribed region are already covered by their parent."""
    ivs = []
    depth_stack = []
    for event, el in ET.iterparse(xml_path, events=("start", "end")):
        if event == "start":
            if el.tag in ("transcribed_region", "segment"):
                if not any(t == "transcribed_region" for t in depth_stack):
                    ivs.append((int(el.get("start")), int(el.get("end"))))
            depth_stack.append(el.tag)
        else:
            depth_stack.pop()
            el.clear()
    ivs.sort()
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def exonic_intervals(xml_path):
    """Union of the exonic stretches, read from the built hierarchy."""
    import xml.etree.ElementTree as ET
    ivs = []
    for _, el in ET.iterparse(xml_path, events=("end",)):
        if el.tag in ("exon", "exonic_region") and el.get("start"):
            ivs.append((int(el.get("start")), int(el.get("end"))))
        el.clear()
    ivs.sort()
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def overlap(a, b):
    """Total bases where interval list a meets interval list b."""
    import bisect
    starts = [x for x, _ in b]
    tot = 0
    for s, e in a:
        i = max(0, bisect.bisect_right(starts, s) - 1)
        while i < len(b) and b[i][0] < e:
            tot += max(0, min(e, b[i][1]) - max(s, b[i][0]))
            i += 1
    return tot


def describe(blocks, tx, ex, lo, hi):
    """What each class is made of.

    Base coverage alone is misleading here, for the same reason it was
    misleading as a score: a class whose genes are long is blanketed by a
    handful of them, and a class whose genes are short leaves gaps between
    many.  So report three things side by side — how many transcribed
    regions begin per megabase, how much of the class is exonic, and how
    long its typical gene is."""
    import bisect
    import statistics
    span = hi - lo
    gene_rate = len(tx) / (span / 1e6)
    ex_rate = overlap([(lo, hi)], ex) / span
    print("  {:<10}{:>8}{:>11}{:>11}{:>11}{:>11}{:>13}".format(
        "class", "Mb", "genes/Mb", "vs chance", "exonic %", "vs chance",
        "median gene"))
    for cls in ("always", "sometimes", "never", "other"):
        sel = [(s, e) for s, e, c in blocks if c == cls]
        if not sel:
            continue
        cov = sum(e - s for s, e in sel)
        cs = [s for s, e in sel]
        lens = []
        for s, e in tx:
            i = bisect.bisect_right(cs, s) - 1
            if i >= 0 and sel[i][0] <= s < sel[i][1]:
                lens.append(e - s)
        o = overlap(sel, ex)
        print("  {:<10}{:>8.1f}{:>11.1f}{:>11.2f}{:>10.2f}%{:>11.2f}{:>10.0f} kb"
              .format(cls, cov / 1e6, len(lens) / (cov / 1e6),
                      (len(lens) / (cov / 1e6)) / gene_rate,
                      o / cov * 100, (o / cov) / ex_rate,
                      statistics.median(lens) / 1e3 if lens else 0))


def score(blocks, tx, lo, hi):
    """Fraction of interior boundaries that fall inside a transcribed region,
    and the same fraction for a boundary thrown at random."""
    import bisect
    starts = [s for s, _ in tx]
    def inside(p):
        i = bisect.bisect_right(starts, p) - 1
        return i >= 0 and tx[i][0] < p < tx[i][1]
    bounds = [s for s, e, c in blocks[1:] if lo < s < hi]
    hit = sum(1 for p in bounds if inside(p))
    covered = sum(min(e, hi) - max(s, lo) for s, e in tx if e > lo and s < hi)
    chance = covered / (hi - lo)
    frac = hit / len(bounds) if bounds else 0.0
    return len(blocks), len(bounds), frac, chance, (frac / chance if chance else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--subtype", default="all", choices=["all", "T1", "T2"])
    ap.add_argument("--merge-below", type=int, default=0)
    ap.add_argument("--binary", action="store_true")
    ap.add_argument("--xml", default=XML)
    ap.add_argument("--describe", action="store_true",
                    help="report what each class is made of")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(LAD_DIR, "*_LADs.bed.gz")))
    per_cell = [read_lads(p, args.subtype) for p in files]
    names = [os.path.basename(p).split("_")[1] for p in files]
    for n, ivs in zip(names, per_cell):
        cov = sum(e - s for s, e in ivs)
        print(f"  {n:<18} {len(ivs):>5} domains  {cov/1e6:>8.1f} Mb")

    runs = merge_runs(sharing_profile(per_cell))
    lo, hi = runs[0][0], runs[-1][1]
    blocks = drop_fragments(
        merge_runs(classify(runs, len(per_cell), args.binary)),
        args.merge_below)

    tx = transcribed_intervals(args.xml)
    n_blocks, n_bounds, frac, chance, ratio = score(blocks, tx, lo, hi)

    print()
    print(f"subtype={args.subtype} merge_below={args.merge_below} "
          f"binary={args.binary}")
    print(f"  blocks               {n_blocks}")
    print(f"  interior boundaries  {n_bounds}")
    print(f"  inside a transcribed region  {frac*100:.1f}%")
    print(f"  chance                       {chance*100:.1f}%")
    print(f"  ratio                        {ratio:.2f}")
    if args.describe:
        print()
        describe(blocks, tx, exonic_intervals(args.xml), lo, hi)
        print()

    sizes = sorted(e - s for s, e, c in blocks)
    if sizes:
        print(f"  block size  median {sizes[len(sizes)//2]/1e3:.0f} kb  "
              f"min {sizes[0]/1e3:.0f} kb  max {sizes[-1]/1e6:.1f} Mb")


if __name__ == "__main__":
    main()
