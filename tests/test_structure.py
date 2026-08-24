#!/usr/bin/env python3
"""
test_structure.py
=================
Asserts the structural properties the design rests on. These are not
cosmetic checks: every one of them caught a real bug during development.

    python3 tests/test_structure.py path/to/output.xml

Exits non-zero on failure.
"""

import sys
import xml.etree.ElementTree as ET

LEAF_TAGS = {"exon", "intron", "start_site", "exonic_region",
             "non_exonic_region", "untranscribed_region"}

failures = []


def check(name, ok, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  — {detail}" if detail else ""))
    if not ok:
        failures.append(name)


def extent(node):
    """Declared span of a container, allowing for a recorded overrun."""
    lo = int(node.get("content_start") or node.get("start"))
    hi = int(node.get("end"))
    bn = node.find("boundary_note")
    if bn is not None and bn.get("content_end"):
        hi = int(bn.get("content_end"))
    return lo, hi


def tiles(node):
    """Do the node's positioned children cover it exactly once?"""
    lo, hi = extent(node)
    spans = sorted((int(c.get("start")), int(c.get("end")))
                   for c in node if c.get("start"))
    if not spans:
        return None
    if spans[0][0] != lo or spans[-1][1] != hi:
        return False
    return all(a[1] == b[0] for a, b in zip(spans, spans[1:]))


def main(path):
    root = ET.parse(path).getroot()
    print(f"checking {path}\n")

    # 1. every container is tiled exactly once by its children.
    #    This is what caught the double-coverage bug, where a fold domain
    #    overran its subband and the next subband rewrote the same bases.
    for tag in ("subband", "tad", "cluster", "transcribed_region", "segment"):
        res = [tiles(n) for n in root.iter(tag)]
        res = [r for r in res if r is not None]
        check(f"{tag} tiled exactly once by children",
              all(res), f"{sum(res)}/{len(res)}")

    # 2. no two leaf blocks overlap anywhere on an arm.
    for arm in root.iter("arm"):
        spans = sorted((int(n.get("start")), int(n.get("end")))
                       for n in arm.iter()
                       if n.tag in LEAF_TAGS and n.get("start"))
        laps = [(a, b) for a, b in zip(spans, spans[1:]) if b[0] < a[1]]
        check(f"{arm.get('id')}: no overlapping leaf blocks",
              not laps, f"{len(spans)} blocks, {len(laps)} overlaps")

    # 3. a segment's first exon touches its start point. An intron cannot
    #    precede exon 1: transcription begins at the start point and what it
    #    reads next is in the RNA.
    bad = []
    for seg in root.iter("segment"):
        if seg.get("length") is None:      # only the collapsed single form
            continue
        kids = [c for c in seg if c.tag in ("exon", "intron")]
        if kids and kids[0].tag == "intron":
            bad.append(seg.get("name"))
    check("no segment begins with an intron", not bad,
          f"{len(bad)} offenders" + (f": {bad[:3]}" if bad else ""))

    # 4. start sites are the padded length, not a swallowed neighbouring block
    lens = [int(x.get("length")) for x in root.iter("start_site")]
    pad = int(root.get("promoter_pad") or 1000)
    check("start sites no longer than the promoter pad",
          all(l <= pad for l in lens) if lens else True,
          f"max {max(lens) if lens else 0}, pad {pad}")

    # 5. exons never overlap inside one RNA. The only absolute in the subject.
    bad = []
    for seg in root.iter("segment"):
        ex = sorted((int(c.get("start")), int(c.get("end")))
                    for c in seg if c.tag == "exon")
        if any(b[0] < a[1] for a, b in zip(ex, ex[1:])):
            bad.append(seg.get("name"))
    check("no overlapping exons within a segment", not bad,
          f"{len(bad)} offenders")

    # 6. exon and intron numbering is dense from 1
    bad = []
    for seg in root.iter("segment"):
        for tag in ("exon", "intron"):
            nums = [int(c.get("number")) for c in seg
                    if c.tag == tag and c.get("number")]
            if nums and sorted(nums) != list(range(1, len(nums) + 1)):
                bad.append((seg.get("name"), tag))
    check("exon/intron numbering dense from 1", not bad,
          f"{len(bad)} offenders")

    print()
    if failures:
        print(f"{len(failures)} check(s) failed")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
