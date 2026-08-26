#!/usr/bin/env python3
"""How stable is the three-class lamina partition inside the one study.

Agreement with an outside study can always be blamed on the two studies
defining a domain differently.  This test avoids that objection by using
only the twelve cell types of a single study, measured the same way by the
same lab, and asking whether the answer depends on which of them you happen
to look at.

Two experiments:

  --curve   Draw k of the twelve at random and build the three classes from
            those k alone.  Report how much of the chromosome each class
            takes.  Two of the three classes shrink mechanically as k grows,
            so what matters is not the level but whether the curve flattens.

  --split   Split the twelve into two disjoint halves of six, build the
            partition separately from each half, and ask how often the two
            halves put the same base in the same class.  This is the honest
            reproducibility test: the two halves share no data at all.  Each
            agreement is reported against the chance value, which is simply
            how much of the chromosome the other half assigns to that class.
"""

import argparse
import bisect
import glob
import importlib.util
import itertools
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "lad_partition", os.path.join(HERE, "lad_partition.py"))
lp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lp)

CLASSES = ["always", "sometimes", "never"]


def centromere(path="data/hg38.cytoband.tsv", chrom="chr7"):
    out = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == chrom and f[4] == "acen":
            out.append((int(f[1]), int(f[2])))
    return sorted(out)


def subtract(ivs, mask):
    """ivs minus mask.  The centromere is repeat sequence that no mapping
    method can read, so no method ever calls it attached, and it lands in the
    never-attached class for a reason that has nothing to do with the lamina.
    Removing it is the control that shows whether it is driving a result."""
    out = []
    for s, e in ivs:
        cur = [(s, e)]
        for ms, me in mask:
            nxt = []
            for a, b in cur:
                if me <= a or ms >= b:
                    nxt.append((a, b))
                    continue
                if a < ms:
                    nxt.append((a, ms))
                if me < b:
                    nxt.append((me, b))
            cur = nxt
        out += cur
    return out


def partition(cells):
    runs = lp.merge_runs(lp.sharing_profile(cells))
    lo, hi = runs[0][0], runs[-1][1]
    blocks = lp.merge_runs(lp.classify(runs, len(cells), False))
    return blocks, lo, hi


def by_class(blocks):
    return {c: [(s, e) for s, e, k in blocks if k == c] for c in CLASSES}


def curve(per, trials, seed):
    """Draw k of the cell types at random and report, for each of the three
    classes, not only the average share of the chromosome but the spread
    across draws.  The average alone hides the thing worth knowing: whether
    the answer depends on which cell types you happen to pick."""
    random.seed(seed)
    stats = {c: {} for c in CLASSES}
    blocks_at = {}
    for k in range(1, len(per) + 1):
        combos = list(itertools.combinations(range(len(per)), k))
        if len(combos) > trials:
            combos = random.sample(combos, trials)
        acc = {c: [] for c in CLASSES}
        nb = []
        for combo in combos:
            blocks, lo, hi = partition([per[i] for i in combo])
            span = hi - lo
            groups = by_class(blocks)
            for c in CLASSES:
                acc[c].append(sum(e - s for s, e in groups[c]) / span * 100)
            nb.append(len(blocks))
        for c in CLASSES:
            stats[c][k] = (sum(acc[c]) / len(acc[c]), min(acc[c]), max(acc[c]),
                           len(acc[c]))
        blocks_at[k] = (sum(nb) / len(nb), min(nb), max(nb))
    for c in CLASSES:
        print("\n  {} — share of the chromosome".format(c))
        print("  {:>3} {:>9} {:>9} {:>9} {:>9} {:>8}".format(
            "k", "mean", "min", "max", "spread", "draws"))
        for k in sorted(stats[c]):
            m, lo_, hi_, n = stats[c][k]
            print("  {:>3} {:>8.1f}% {:>8.1f}% {:>8.1f}% {:>8.1f} {:>8}".format(
                k, m, lo_, hi_, hi_ - lo_, n))
    print("\n  blocks in the partition")
    print("  {:>3} {:>9} {:>9} {:>9}".format("k", "mean", "min", "max"))
    for k in sorted(blocks_at):
        m, lo_, hi_ = blocks_at[k]
        print("  {:>3} {:>9.0f} {:>9} {:>9}".format(k, m, lo_, hi_))


def split_half(per, trials, seed, mask=()):
    random.seed(seed)
    n = len(per)
    halves = [c for c in itertools.combinations(range(n), n // 2)
              if 0 in c]
    if len(halves) > trials:
        halves = random.sample(halves, trials)
    agree = {c: [] for c in CLASSES}
    chance = {c: [] for c in CLASSES}
    sizes = {c: [] for c in CLASSES}
    for left in halves:
        right = tuple(i for i in range(n) if i not in left)
        (ba, lo, hi) = partition([per[i] for i in left])
        (bb, _, _) = partition([per[i] for i in right])
        span = (hi - lo) - sum(e - s for s, e in mask)
        ga, gb = by_class(ba), by_class(bb)
        for c in CLASSES:
            ga[c] = subtract(ga[c], mask)
            gb[c] = subtract(gb[c], mask)
            ca = sum(e - s for s, e in ga[c])
            cb = sum(e - s for s, e in gb[c])
            if not ca or not cb:
                continue
            same = lp.overlap(ga[c], gb[c])
            agree[c].append(same / ca * 100)
            chance[c].append(cb / span * 100)
            sizes[c].append(ca / span * 100)
    print("  {} random splits into two disjoint halves of six".format(len(halves)))
    print("  {:>10} {:>10} {:>12} {:>10} {:>10}".format(
        "class", "size", "agreement", "chance", "ratio"))
    for c in CLASSES:
        if not agree[c]:
            continue
        a = sum(agree[c]) / len(agree[c])
        ch = sum(chance[c]) / len(chance[c])
        sz = sum(sizes[c]) / len(sizes[c])
        print("  {:>10} {:>9.1f}% {:>11.1f}% {:>9.1f}% {:>10.2f}".format(
            c, sz, a, ch, a / ch))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--subtype", default="all", choices=["all", "T1", "T2"])
    ap.add_argument("--trials", type=int, default=25)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--curve", action="store_true")
    ap.add_argument("--split", action="store_true")
    ap.add_argument("--mask-centromere", action="store_true",
                    help="drop the centromere, which no method can map")
    args = ap.parse_args()
    if not (args.curve or args.split):
        args.curve = args.split = True

    per = [lp.read_lads(p, args.subtype)
           for p in sorted(glob.glob(os.path.join(lp.LAD_DIR, "*_LADs.bed.gz")))]

    if args.curve:
        print("share of the chromosome held by each class, "
              "averaged over random draws of k cell types")
        curve(per, args.trials, args.seed)
    if args.split:
        print("\nsplit-half agreement")
        split_half(per, args.trials, args.seed,
                   centromere() if args.mask_centromere else ())


if __name__ == "__main__":
    main()
