#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_browser.py - turn a hierarchy XML into a self-contained Hebrew browser.

    python3 src/build_browser.py --xml examples/chr7_hierarchy_handwritten.xml \
                                 --out examples/chr7_browser.html

Reads either dialect of the file: the hand-written sample (start_bp/end_bp,
est="true") and the output of build_chr7.py (start/end, nothing estimated).
The output is one HTML file with the data embedded - no server, no network,
no dependencies. Open it by double-clicking.

What becomes a node in the tree and what does not:

  A node is an INTERVAL. chromosome, arm, region, band, subband, tad,
  cluster, transcribed_region, untranscribed_region, segment, exon, intron,
  start_site, exonic_region, non_exonic_region, telomere, centromere.
  The tree stops at exonic-region resolution, exactly as the XML does.

  Everything else - the functional / no_known_function element lists, the
  contents of an exonic region, the constituent segments of a transcribed
  region, splice sites, proportions, prose notes - describes ONE interval
  and belongs in the panel of that interval, not in the tree. Putting them
  in the tree would break the one property the tree is for: every row is a
  real stretch of bases, and siblings tile their parent exactly once.

Coordinates are never invented. A node whose range the file does not give
is shown without a range and says so.
"""

import argparse
import html
import json
import os
import re
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from labels_he import (LEVELS, DESCRIPTIONS, ELEMENTS, FACTS, VALUES,
                       NOTE_LABELS, ANNOTATION_LABELS)
from notes_he import NOTES_HE

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "browser_template.html")

# --- tags that are intervals, i.e. rows in the tree ------------------------
TREE_TAGS = [
    "chromosome", "arm", "region", "band", "subband", "tad", "cluster",
    "transcribed_region", "untranscribed_region", "segment", "start_site",
    "exon", "intron", "exonic_region", "non_exonic_region",
    # the relevance split inside an intron or an untranscribed region
    "enhancer", "silencer", "anchor", "cpg_island", "conserved_unassigned",
    "control_region", "no_function_region",
    "telomere", "centromere",
]
TRUNC_TAGS = {"truncated_for_brevity", "not_expanded"}

# unique within their parent, so a running number would only be noise
NO_ORDINAL = {"chromosome", "arm", "start_site", "telomere", "centromere"}

# tags whose <name> is the human label and whose id is an accession
NAME_FIRST = {"segment"}

# --- tags that describe the interval they sit in ---------------------------
GROUPS = {
    "functional":               ("בעל תפקיד", "עובר את הסף: ידוע שיש לו תפקיד."),
    "functional_content":       ("בעל תפקיד", "עובר את הסף: ידוע שיש לו תפקיד."),
    "no_known_function":        ("ללא תפקיד ידוע", "לא נמצא לו תפקיד. זה רוב החומר."),
    "no_known_function_content":("ללא תפקיד ידוע", "לא נמצא לו תפקיד. זה רוב החומר."),
    "contains":                 ("מה יושב בתוכו", ""),
    "constituent_segments":     ("המקטעים שמרכיבים אותו", ""),
}
PROSE_TAGS = {"note", "summary", "composition", "comment", "ordering",
              "overlap_note", "boundary_note", "origin", "sequence",
              "shared_control"}

# attributes consumed by the layout itself, so not repeated as facts
SKIP_ATTRS = {"start", "end", "start_bp", "end_bp", "length", "length_bp",
              "id", "name", "est", "note", "est_length", "type"}


# --------------------------------------------------------------------------
# The vocabulary the file declares about itself
#
# build_chr7.py writes a <vocabulary> block saying which tags are levels
# (intervals, and therefore rows in the tree) and which are descriptions
# (properties of the interval they sit in, and therefore never rows). When
# it is there we believe the file over the built-in lists below, so that a
# generator that grows a new level does not need this viewer changed too.
# --------------------------------------------------------------------------
VOC = {"levels": {}, "desc": {}, "elem": {}, "type_notes": set()}


def load_vocabulary(root):
    """Fill VOC from the file's own <vocabulary> block, if it has one."""
    voc = root.find("vocabulary")
    if voc is None:
        return False
    for el in voc:
        entry = {"he": el.get("he", "")}
        for ch in el:
            if ch.tag in ("what", "holds"):
                entry[ch.tag] = text_of(ch)
            elif ch.tag == "type_note":
                VOC["type_notes"].add(text_of(ch))
        if el.tag == "level":
            VOC["levels"][el.get("tag")] = entry
        elif el.tag == "description":
            VOC["desc"][el.get("tag")] = entry
        elif el.tag == "element_type":
            VOC["elem"][el.get("type")] = entry
    return True


def level_info(tag):
    """Hebrew name and explanation for a level: the file first, then labels_he."""
    out = dict(LEVELS.get(tag, {}))
    out.update({k: v for k, v in VOC["levels"].get(tag, {}).items() if v})
    return out


def he_note(text):
    """(Hebrew text, was_translated). Never guesses: unknown text is returned
    as it stands, flagged, so it shows in the panel marked as untranslated."""
    key = re.sub(r"\s+", " ", text).strip()
    if key in NOTES_HE:
        return NOTES_HE[key], True
    return text, False


UNTRANSLATED = []


def note_entry(label, text):
    """One prose block, ready for the panel."""
    if re.sub(r"\s+", " ", text).strip() in VOC["type_notes"]:
        return None            # a canned type note; the vocabulary states it
    he, ok = he_note(text)
    if not ok:
        UNTRANSLATED.append(text)
    return [label, he, "" if ok else "en"]


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------
def text_of(el):
    """Element text, whitespace normalised. Empty string if there is none."""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def as_int(v):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return None


def coords(el):
    """(start, end, length) as the file gives them. None where it does not."""
    s = as_int(el.get("start", el.get("start_bp")))
    e = as_int(el.get("end", el.get("end_bp")))
    ln = as_int(el.get("length", el.get("length_bp")))
    if ln is None and s is not None and e is not None:
        ln = e - s
    if ln is None:
        ln = as_int(el.get("span_bp"))     # a cluster states its extent this way
    return s, e, ln


def fmt_value(key, raw):
    """Render one attribute value in Hebrew."""
    if raw in VALUES:
        return VALUES[raw]
    # overlap_shape can be several shapes at once, joined with +
    if "+" in str(raw) and all(p in VALUES for p in str(raw).split("+")):
        return " + ".join(VALUES[p] for p in str(raw).split("+"))
    if key in ("fraction", "exonic_fraction"):
        try:
            return "{:g}%".format(round(float(raw) * 100, 2))
        except ValueError:
            return raw
    n = as_int(raw)
    if n is not None and re.fullmatch(r"-?\d+", str(raw).strip()) and abs(n) >= 1000:
        return "{:,}".format(n).replace(",", ",")
    return raw


def facts_of(el):
    out = []
    for k, v in el.attrib.items():
        if k in SKIP_ATTRS:
            continue
        out.append([FACTS.get(k, k), fmt_value(k, v)])
    return out


def elem_item(el):
    """One row in a content list: an <element>, or an <exon>/<cpg_island>/… ."""
    key = el.get("type") if el.tag == "element" else el.tag
    if key in VOC["elem"]:
        he = VOC["elem"][key].get("he") or key
        what = VOC["elem"][key].get("what", "")
    else:
        he, what = ELEMENTS.get(key, (LEVELS.get(key, {}).get("he", key), ""))

    q = []
    if el.get("count") is not None:
        q.append("×" + el.get("count"))
    if el.get("number") is not None:
        q.append("מספר " + el.get("number"))
    if el.get("family"):
        q.append("משפחה " + el.get("family"))
    if el.get("subtype"):
        q.append(el.get("subtype"))
    if el.get("segment"):
        q.append("של " + el.get("segment"))
    for k in ("bases", "length_bp", "length"):
        n = as_int(el.get(k))
        if n is not None:
            q.append("{:,} בסיסים".format(n))
            break
    if el.get("fraction"):
        q.append(fmt_value("fraction", el.get("fraction")) + " מהקטע")
    if el.get("product"):
        q.append(fmt_value("product", el.get("product")))
    if el.get("biotype"):
        q.append(fmt_value("biotype", el.get("biotype")))
    for flag, lbl in (("translated", "מתורגם"),
                      ("mostly_untranslated", "רובו אינו מתורגם"),
                      ("partly_translated", "מתורגם בחלקו")):
        if el.get(flag) == "true":
            q.append(lbl)
    if el.get("est") == "true":
        q.append("◇ הערכה")

    item = {"he": he, "q": " · ".join(q)}
    note = el.get("note") or (text_of(el) if el.tag != "element" else "")
    if note:
        ne = note_entry("", note)
        if ne:
            item["note"] = ne[1]
            item["en"] = ne[2]
    if what:
        item["what"] = what
    return item


# --------------------------------------------------------------------------
# the walk
# --------------------------------------------------------------------------
def describe(el, ordinal_of_type):
    """Everything about one interval except its children."""
    tag = el.tag
    key = "truncated" if tag in TRUNC_TAGS else tag
    lvl = level_info(key)
    s, e, ln = coords(el)

    # The label is the name a person would use. For a segment that is the
    # gene symbol, not the accession. Everywhere else the id IS the name a
    # person uses - 7p22.3 is an address - so the id wins. Where both exist
    # the other one still shows as a fact.
    if tag in NAME_FIRST:
        nm = el.get("name") or el.get("id") or ""
    else:
        nm = el.get("id") or el.get("name") or ""
    if not nm and el.get("number"):
        nm = el.get("number")
    if not nm and tag not in NO_ORDINAL and ordinal_of_type:
        nm = str(ordinal_of_type)
    if tag in TRUNC_TAGS:
        nm = ""

    node = {
        "t": key,
        "he": lvl.get("he", tag),
        "nm": nm,
        "s": s, "e": e, "len": ln,
        "est": el.get("est") == "true" or el.get("est_length") == "true",
        "what": lvl.get("what", "הקובץ משתמש כאן בסוג צומת שאין לו הסבר בטבלת המונחים."),
        "holds": lvl.get("holds", ""),
        "facts": facts_of(el),
        "find": [],
        "notes": [],
        "groups": [],
        "kids": [],
    }

    seen_what = set()

    def add_note(label, txt):
        ne = note_entry(label, txt)
        if ne:
            node["notes"].append(ne)

    if el.get("name") and el.get("id"):
        node["facts"].insert(0, [FACTS["id"], el.get("id")])
    if el.get("note"):
        add_note(NOTE_LABELS["note"], el.get("note"))
    if tag in TRUNC_TAGS and text_of(el):
        add_note("מה היה אמור להימשך כאן", text_of(el))

    for ch in el:
        t = ch.tag
        if t in GROUPS:
            label, desc = GROUPS[t]
            items = [elem_item(g) for g in ch]
            if t == "constituent_segments":
                node["find"] = [g.get("name") for g in ch if g.get("name")]
            for it in items:                      # say what a kind is once
                if it.get("what") in seen_what:
                    it.pop("what", None)
                elif it.get("what"):
                    seen_what.add(it["what"])
            if items:
                node["groups"].append({"label": label, "desc": desc, "items": items})
        elif t in PROSE_TAGS:
            txt = ch.get("note") or text_of(ch)
            if txt:
                add_note(NOTE_LABELS.get(t, t), txt)
        elif t == "splice_sites":
            if ch.get("note"):
                add_note(NOTE_LABELS["splice_sites"], ch.get("note"))
        elif t == "justification":
            for g in ch:
                if text_of(g):
                    add_note(NOTE_LABELS.get(g.tag, g.tag), text_of(g))
        elif t == "proportions":
            for g in ch:
                if g.get("value") is not None:
                    node["facts"].append([NOTE_LABELS.get(g.tag, g.tag),
                                          fmt_value(g.tag, g.get("value"))])
                elif text_of(g):
                    add_note(NOTE_LABELS.get(g.tag, "הערה"), text_of(g))
        elif t == "annotations":
            items = []
            for a in ch:
                ne = note_entry("", text_of(a))
                items.append({
                    "he": ANNOTATION_LABELS.get(a.get("type", ""), a.get("type", "")),
                    "q": "",
                    "note": ne[1] if ne else "",
                    "en": ne[2] if ne else "",
                })
            if items:
                node["groups"].append({
                    "label": "אנוטציות שנתלות על העץ",
                    "desc": "קיבוצים אמיתיים שאינם מכסים את כל הציר, ולכן אינם "
                            "רובד בעץ אלא הערה שנתלית עליו.",
                    "items": items})
    return node


def is_tree_node(el, parent_tag):
    """True only for tags that are intervals. Everything else describes the
    interval it sits in and belongs in the panel, not in the child list."""
    if el.tag == "vocabulary":
        return False          # the file's self-description
    if el.tag in TRUNC_TAGS:
        return True
    if el.tag == "segment" and parent_tag == "constituent_segments":
        return False          # a listing of what composes a region, not a child
    if VOC["levels"] or VOC["desc"]:          # the file declared its own tags
        if el.tag in VOC["desc"]:
            return False
        if el.tag in VOC["levels"]:
            return True
    if el.tag in TREE_TAGS:
        return True
    if el.tag in GROUPS or el.tag in DESCRIPTIONS or el.tag in PROSE_TAGS:
        return False
    # anything unknown that carries a range is still a real interval
    return coords(el)[0] is not None


def walk(el, parent_tag=None):
    seen = {}
    kids = []
    for ch in el:
        if not is_tree_node(ch, el.tag):
            continue
        seen[ch.tag] = seen.get(ch.tag, 0) + 1
        node = describe(ch, seen[ch.tag])
        node["kids"] = walk(ch, ch.tag)
        kids.append(node)

    # chromosomal order. Nodes the file gives no start for keep their place.
    run = [0]
    def key(n):
        if n["s"] is not None:
            run[0] = n["s"]
        return run[0]
    keyed = [(key(n), i, n) for i, n in enumerate(kids)]
    keyed.sort(key=lambda t: (t[0], t[1]))
    return [t[2] for t in keyed]


def count(node):
    return 1 + sum(count(k) for k in node["kids"])


def subtree(node, wanted):
    """The node with this id, with its ancestors kept above it so the reader
    still sees where it sits. Ancestors keep only the path, not their other
    children."""
    if node["nm"] == wanted:
        return node
    for k in node["kids"]:
        found = subtree(k, wanted)
        if found is not None:
            trimmed = dict(node)
            trimmed["kids"] = [found]
            trimmed["notes"] = node["notes"] + [
                ["הצגה חלקית",
                 "בדף הזה נשמר רק הענף שמוביל אל %s. שאר הענפים קיימים "
                 "בקובץ ה-XML ואינם מוצגים כאן." % wanted]]
            return trimmed
    return None


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xml", required=True, help="hierarchy XML to render")
    ap.add_argument("--out", required=True, help="HTML file to write")
    ap.add_argument("--title", default=None, help="override the page title")
    ap.add_argument("--subtree", default=None, metavar="ID",
                    help="keep only the node with this id and everything under "
                         "it, with its ancestors above it for context. The "
                         "relevance split multiplies the node count, and a "
                         "whole chromosome at that resolution makes a page too "
                         "large to carry its own data.")
    args = ap.parse_args()

    raw = open(args.xml, encoding="utf-8").read()
    root = ET.fromstring(raw)
    if root.tag != "chromosome":
        sys.exit("expected a <chromosome> root, got <%s>" % root.tag)

    declared = load_vocabulary(root)
    node = describe(root, 0)
    node["nm"] = root.get("id", "")
    node["kids"] = walk(root, root.tag)
    if node["len"] is None:
        node["len"] = as_int(root.get("length", root.get("length_bp")))
    # A chromosome is the whole axis: base 0 to its stated length. Not an
    # invented coordinate - it is what "length" of the root means.
    if node["s"] is None and node["len"] is not None:
        node["s"], node["e"] = 0, node["len"]

    if args.subtree:
        node = subtree(node, args.subtree)
        if node is None:
            sys.exit("no node with id %r in %s" % (args.subtree, args.xml))

    n = count(node)
    title = args.title or ("דפדפן הגנום — כרומוזום " + root.get("id", "?"))

    src = os.path.basename(args.xml)
    sub = "%s · %s צמתים · רזולוציה: אזור אקסוני" % (src, "{:,}".format(n))
    synthetic = "SYNTHETIC" in raw[:4000].upper()
    if synthetic:
        sub = "⚠ נתונים סינתטיים · " + sub
    elif 'est="true"' in raw:
        sub += " · ◇ = מספר משוער"

    tpl = open(TEMPLATE, encoding="utf-8").read()
    data = json.dumps(node, ensure_ascii=False, separators=(",", ":"))
    meta = json.dumps({"subtitle": sub, "source": src,
                       "synthetic": synthetic}, ensure_ascii=False)
    out = (tpl.replace("__TITLE__", html.escape(title))
              .replace("__DATA__", data.replace("</", "<\\/"))
              .replace("__META__", meta.replace("</", "<\\/")))

    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write(out)
    print("wrote %s  (%s nodes, %.1f KB)" % (args.out, "{:,}".format(n),
                                             len(out) / 1024))
    print("  vocabulary: %s" % ("declared by the file"
                                if declared else "not in the file, using the "
                                                 "built-in lists"))
    if UNTRANSLATED:
        uniq = sorted(set(re.sub(r"\s+", " ", t).strip() for t in UNTRANSLATED))
        print("  %d note(s) with no Hebrew in notes_he.py - shown as they "
              "stand, marked untranslated:" % len(uniq))
        for t in uniq[:8]:
            print("     %s%s" % (t[:70], "..." if len(t) > 70 else ""))
        if len(uniq) > 8:
            print("     ... and %d more" % (len(uniq) - 8))


if __name__ == "__main__":
    main()
