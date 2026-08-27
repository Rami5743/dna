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

# Which tags are levels - real intervals, nodes in the hierarchy - and which
# merely describe the interval they sit in. The file declares this in its
# <vocabulary> block; the list below is the fallback for files written before
# that block existed.
#
# The distinction matters here and not only in the browser: an <element>
# inside <contains> carries a start and an end, but two of them may overlap,
# because that is what an annotation does. Only levels are required not to
# overlap. Reading tags off a coordinate alone would make this check fail on
# a correct file.
FALLBACK_LEVELS = {
    "chromosome", "arm", "region", "band", "subband", "tad", "cluster",
    "transcribed_region", "untranscribed_region", "segment", "start_site",
    "exon", "intron", "exonic_region", "non_exonic_region", "telomere",
    "centromere", "band", "enhancer", "silencer", "anchor", "cpg_island",
    "conserved_unassigned", "control_region", "no_function_region",
}


def levels_of(root):
    voc = root.find("vocabulary")
    if voc is None:
        return FALLBACK_LEVELS
    declared = {el.get("tag") for el in voc.findall("level")}
    return declared or FALLBACK_LEVELS

failures = []


def check(name, ok, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  — {detail}" if detail else ""))
    if not ok:
        failures.append(name)


def extent(node):
    """Declared span of a container, allowing for a recorded overrun."""
    lo = int(node.get("content_start") or node.get("start"))
    hi = int(node.get("content_end") or node.get("end"))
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
    LEVELS = levels_of(path and root)
    print(f"checking {path}\n")

    # 1. every container is tiled exactly once by its children.
    #    This is what caught the double-coverage bug, where a fold domain
    #    overran its subband and the next subband rewrote the same bases.
    for tag in ("region", "subband", "no_housekeeping_area", "arm",
                "tad", "cluster", "transcribed_region",
                "segment", "intron", "untranscribed_region",
                "non_exonic_region"):
        res = [tiles(n) for n in root.iter(tag)]
        res = [r for r in res if r is not None]
        check(f"{tag} tiled exactly once by children",
              all(res), f"{sum(res)}/{len(res)}")

    # 1b. the same, at the very top. The chromosome carries no start of its
    #     own, so tiles() cannot be used on it, and for a long time nothing
    #     checked it - which is how the centromere came to be written twice,
    #     once as its own node between the arms and once as a subband inside
    #     each of them, with its four megabases counted in both.
    spans = sorted((int(c.get("start")), int(c.get("end")))
                   for c in root if c.get("start"))
    length = int(root.get("length") or 0)
    ok = (bool(spans) and spans[0][0] == 0
          and (not length or spans[-1][1] == length)
          and all(a[1] == b[0] for a, b in zip(spans, spans[1:])))
    check("chromosome tiled exactly once by arms and centromere", ok,
          " ".join(f"{a:,}-{b:,}" for a, b in spans))

    # 2. no two leaf blocks overlap anywhere on an arm.
    for arm in root.iter("arm"):
        leaves = []

        def walk(n):
            kids = [c for c in n if c.tag in LEVELS
                    and c.get("start") is not None]
            if kids:
                for c in kids:
                    walk(c)
            elif n.get("start") is not None:
                leaves.append(n)

        for c in arm:
            if c.tag in LEVELS and c.get("start") is not None:
                walk(c)
        spans = sorted((int(n.get("start")), int(n.get("end")))
                       for n in leaves)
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

    # 4. start sites are the padded length, not a swallowed neighbouring block.
    #    A start site may serve more than one segment: two segments starting
    #    close together on opposite strands share a promoter, and rule 1 says
    #    union rather than choose. Such a block is the union of that many pads,
    #    so the bound is pad times the number of segments served. On real
    #    chromosome 7 this happens 157 times, and the earlier form of this
    #    check - which assumed one pad - failed on all of them.
    pad = int(root.get("promoter_pad") or 1000)
    bad, worst = [], 0
    for x in root.iter("start_site"):
        served = len([n for n in (x.get("serves") or "").split(",") if n]) or 1
        length = int(x.get("length"))
        worst = max(worst, length)
        if length > pad * served:
            bad.append(x.get("serves"))
    check("start sites no longer than one pad per segment served",
          not bad, f"max {worst}, pad {pad}, {len(bad)} offenders")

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

    # 7. the relevance split: a block that has a job is named by what it is,
    #    and a block with none has nothing functional inside it. This is the
    #    whole point of the split - if a no_function_region turned out to
    #    contain an enhancer, the split would be decorative.
    KINDS = {"enhancer", "silencer", "anchor", "cpg_island",
             "conserved_unassigned"}
    bad = [n.get("id") for n in root.iter("no_function_region")
           if any(c.tag in KINDS or (c.tag == "element" and c.get("type") in KINDS)
                  for c in n.iter() if c is not n)]
    check("no_function_region holds nothing with a known job",
          not bad, f"{len(bad)} offenders")

    # a block of exactly one kind is called that kind; only a block of more
    # than one is a control_region. This is the naming rule, checked.
    bad = []
    for n in root.iter("control_region"):
        kinds = {c.get("type") for c in n.iter("element")}
        if len(kinds) < 2:
            bad.append(n.get("id"))
    check("control_region only where more than one kind meets",
          not bad, f"{len(bad)} offenders")

    named = [n for tag in KINDS for n in root.iter(tag)
             if n.get("start") is not None]
    check("every block with a job carries an id",
          all(n.get("id") or n.get("name") for n in named),
          f"{len(named)} blocks")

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
