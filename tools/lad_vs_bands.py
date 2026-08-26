#!/usr/bin/env python3
"""Compare the lamina partition with the subbands.

Two questions, and they have different answers.  The first is whether the
two agree about the *character* of a stretch: do the always-attached blocks
sit in the dark subbands and the never-attached ones in the light subbands?
The second is whether they agree about *where the lines are*: does a block
edge fall near a subband edge?  Agreement on the first and disagreement on
the second is the interesting case, because it means the subband already
tells the reader what kind of neighbourhood this is, and the blocks are a
genuinely finer division inside it rather than a redrawing of it.
"""

import argparse
import bisect
import glob
import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "lad_partition", os.path.join(HERE, "lad_partition.py"))
lp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lp)

STAINS = ["gneg", "gpos25", "gpos50", "gpos75", "gpos100", "acen"]
CLASSES = ["always", "sometimes", "never"]


def read_bands(path, chrom="chr7"):
    out = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] != chrom:
            continue
        out.append((int(f[1]), int(f[2]), f[3], f[4]))
    out.sort()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--subtype", default="all", choices=["all", "T1", "T2"])
    ap.add_argument("--merge-below", type=int, default=0)
    ap.add_argument("--cytoband", default="data/hg38.cytoband.tsv")
    args = ap.parse_args()

    per = [lp.read_lads(p, args.subtype)
           for p in sorted(glob.glob(os.path.join(lp.LAD_DIR, "*_LADs.bed.gz")))]
    runs = lp.merge_runs(lp.sharing_profile(per))
    lo, hi = runs[0][0], runs[-1][1]
    span = hi - lo
    blocks = lp.drop_fragments(
        lp.merge_runs(lp.classify(runs, len(per), False)), args.merge_below)

    bands = read_bands(args.cytoband)
    by_stain = {k: [(s, e) for s, e, n, st in bands if st == k] for k in STAINS}
    tot = {k: sum(e - s for s, e in v) for k, v in by_stain.items()}
    by_class = {c: [(s, e) for s, e, k in blocks if k == c] for c in CLASSES}
    cls_tot = {c: sum(e - s for s, e in v) for c, v in by_class.items()}

    print("chromosome 7 by stain")
    for k in STAINS:
        print("  {:<9}{:>7.1f} Mb {:>6.1f}%  {} subbands"
              .format(k, tot[k] / 1e6, tot[k] / span * 100, len(by_stain[k])))

    print("\nwhere each class sits (share of the class, and that share against chance)")
    print("  {:<11}".format("") + "".join("{:>17}".format(k) for k in STAINS))
    for c in CLASSES:
        row = "  {:<11}".format(c)
        for k in STAINS:
            o = lp.overlap(by_class[c], by_stain[k]) if by_stain[k] else 0
            pct = o / cls_tot[c] * 100
            ch = tot[k] / span * 100
            row += "{:>10.1f}% [{:.2f}]".format(pct, pct / ch if ch else 0)
        print(row)

    print("\nwhat each stain is made of")
    print("  {:<11}".format("") + "".join("{:>12}".format(c) for c in CLASSES))
    for k in STAINS:
        row = "  {:<11}".format(k)
        for c in CLASSES:
            o = lp.overlap(by_stain[k], by_class[c]) if by_stain[k] else 0
            row += "{:>11.1f}%".format(o / tot[k] * 100 if tot[k] else 0)
        print(row)

    inner = sorted({b[0] for b in bands} | {b[1] for b in bands})
    inner = [x for x in inner if lo < x < hi]
    cross = [b for b in blocks if any(b[0] < x < b[1] for x in inner)]
    extra = sum(sum(1 for x in inner if b[0] < x < b[1]) for b in blocks)
    edges = [b[0] for b in blocks[1:]]
    d = sorted(min(abs(x - y) for y in edges) for x in inner)
    print("\nwhere the lines fall")
    print("  blocks                          {}".format(len(blocks)))
    print("  blocks crossing a subband edge  {} ({:.0f}% of the chromosome)"
          .format(len(cross), sum(e - s for s, e, c in cross) / span * 100))
    print("  blocks after splitting them     {}".format(len(blocks) + extra))
    print("  subband edge to nearest block edge: median {:.0f} kb, "
          "{} of {} within 50 kb, max {:.1f} Mb"
          .format(d[len(d) // 2] / 1e3, sum(1 for x in d if x < 50000),
                  len(d), d[-1] / 1e6))


if __name__ == "__main__":
    main()
