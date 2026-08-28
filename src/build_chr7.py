#!/usr/bin/env python3
"""
build_chr7.py
=============
Builds the full chromosome-7 hierarchy as XML, at exonic-region resolution,
from real annotation. Output is a few tens of MB.

The hierarchy implemented here is the one worked out in conversation:

    chromosome
      arm
        region            (numbering tier only)
          band
            subband
              tad                       [optional, needs --tads]
                cluster                 [partial level, only where one exists]
                  transcribed_region
                    exonic_region       <- leaf; contents described, not split
                    non_exonic_region   <- split: functional / no known function
                  untranscribed_region  <- split: functional / no known function

Three rules, applied exactly:

  1. UNION. Overlapping entities are unioned and split into connected
     components. Nothing has to "win".
  2. FIRST-BASE ASSIGNMENT. A child crossing a parent boundary is assigned
     by its first base. A convention, not a discovery.
  3. NON-COVERING GROUPINGS HANG OFF. Clusters appear only where they exist;
     elsewhere transcribed regions attach straight to the parent.

Threshold for "transcribed": every gene biotype except the ones listed in
DROP_BIOTYPES (see below), which are the broken copies with no evidence of
function. Start sites are merged in by padding upstream.

--------------------------------------------------------------------------
INPUTS
--------------------------------------------------------------------------
Required:
  gencode.v4x.annotation.gtf.gz     https://ftp.ebi.ac.uk/pub/databases/gencode/
                                    Gencode_human/latest_release/
  cytoBand.txt.gz                   https://hgdownload.soe.ucsc.edu/goldenPath/
                                    hg38/database/cytoBand.txt.gz

Optional (each adds detail; all are skipped cleanly if absent):
  --tads BED        TAD boundaries or domains, chr7 rows used
  --enhancers BED   e.g. an ENCODE cCRE file, enhancer-like rows
  --anchors BED     CTCF-bound sites
  --repeats OUT     RepeatMasker .out or a BED of repeat copies
  --conserved BED   constrained elements (phastCons / GERP)

--------------------------------------------------------------------------
USAGE
--------------------------------------------------------------------------
  pip install --break-system-packages lxml     # optional, only speeds output

  python3 build_chr7.py \
      --gtf gencode.v47.annotation.gtf.gz \
      --cytoband cytoBand.txt.gz \
      --out chr7_full.xml

  # everything:
  python3 build_chr7.py --gtf ... --cytoband ... \
      --tads chr7_tads.bed --enhancers cCREs.bed --anchors ctcf.bed \
      --repeats rmsk.out --conserved constrained.bed --out chr7_full.xml

  # sanity check the result:
  python3 -c "import xml.etree.ElementTree as E; E.parse('chr7_full.xml'); print('ok')"
  xmllint --noout chr7_full.xml        # if xmllint is around
"""

import argparse
import gzip
import os
import re
import sys
from collections import defaultdict
from xml.sax.saxutils import escape, quoteattr

CHROM_NAMES = {"chr7", "7"}
CHR7_LENGTH = 159345973          # GRCh38

# Upstream padding folded into each transcribed region, standing in for the
# start site. Conversation rule: the start site belongs to the unit, the
# enhancers do not.
PROMOTER_PAD = 1000

# --------------------------------------------------------------------------
# WHICH TRANSCRIBED SEQUENCES COUNT
#
# The rule: a transcribed sequence enters the hierarchy only if there is
# evidence that it does something. Two ways to pass.
#
#   1. It has a known job. GENCODE records this in the gene's biotype: a
#      protein-coding gene, an immune-receptor gene, or one of the RNA
#      classes that are named after what they do.
#   2. Somebody has characterised it and given it a name. This is the test
#      that decides the lncRNA, and it is severe: of the 1,654 lncRNA genes
#      on chromosome 7, 1,391 carry only an Ensembl identifier, 144 are
#      named after the gene they sit opposite, and 62 are a LINC catalogue
#      number. A sequence nobody has named is a sequence nobody has
#      characterised.
#
# The second half of the rule we wrote down - "or it is known to do
# something, because it is held stable across species" - is NOT implemented,
# and deliberately so. The obvious way to implement it is the conservation
# track, and that way is measurably wrong here: processed pseudogenes score
# a median 78.7% conserved exonic bases against 24.2% for protein-coding
# genes. A processed pseudogene is a fresh copy of a real messenger RNA, so
# the cross-species alignment matches it and the conservation caller marks
# it. It inherits its parent's conservation and none of its parent's
# function. The same track also fails the other way: snRNA and snoRNA score
# near zero because they are too short to form an element, though their jobs
# are known. A test that cannot tell a copy from an original is not a test.
# See tools/transcribed_sets.py for the measurement.
#
# Nothing is deleted. Every sequence that fails is written under the subband
# that holds its first base, as a description, with its name and its kind -
# so a reader sees that it is there and sees why it is not counted.
# --------------------------------------------------------------------------

# RNA classes named after the job they do.
NAMED_RNA_BIOTYPES = {
    "snoRNA", "miRNA", "scaRNA", "snRNA", "misc_RNA", "sRNA", "scRNA",
    "rRNA", "Mt_tRNA", "Mt_rRNA", "ribozyme", "vault_RNA",
}

# Names that are catalogue entries rather than names: an Ensembl identifier,
# a sequencing-clone address, a LINC serial number, or a name borrowed from
# the neighbour the sequence sits opposite.
_CLONE_NAME = re.compile(
    r"^(A[BCFLP]\d{6}|Z\d{5}|AL\d+|BX\d+|CT\d+|CU\d+|FP\d+|LL\d+"
    r"|U\d{5})\.\d+$")
_NEIGHBOUR_NAME = re.compile(r"-(AS|DT|OT|IT)\d*$")


# A name that is the label of a whole class rather than of one gene. These
# come from the RNA family databases: every Y RNA copy in the annotation is
# called "Y_RNA", every U3 copy "U3". A name shared by fifty entries names
# none of them.
_CLASS_LABEL = {"Y_RNA", "U1", "U2", "U3", "U4", "U5", "U6", "U7", "U8",
                "Vault", "Metazoa_SRP", "7SK", "uc_338"}

# The nomenclature suffix for a broken copy: RNU1-14P, GTF2IP1, RNY4P25.
_COPY_SUFFIX = re.compile(r"P\d*$")


def is_named(name):
    """A name that identifies the thing, not a slot in a catalogue and not
    the mark of a copy."""
    return not (name.startswith("ENSG")
                or _CLONE_NAME.match(name)
                or name.startswith("LINC")
                or _NEIGHBOUR_NAME.search(name)
                or _COPY_SUFFIX.search(name)
                or name in _CLASS_LABEL)


def has_function_evidence(biotype, name):
    """Does this transcribed sequence earn a place in the hierarchy.

    One rule for every transcribed sequence, whichever machine copies it.
    A gene that is translated into protein needs no name: being translated
    is the evidence. Everything else must carry a name somebody gave it
    after characterising it - and that includes the RNA classes whose
    category already states a job, because the category describes what the
    sequence looks like and not whether this copy of it works. All eighty-four
    snRNA entries on chromosome 7 are marked copies of genes that live on
    other chromosomes; the category admits them, the name does not."""
    if biotype in TRANSLATED_BIOTYPES:
        return True
    if biotype in DROP_BIOTYPES:
        return False
    return is_named(name)


# Biotypes dropped from the transcribed set. These are the broken copies:
# they fail "known to have a function" on every test we discussed.
DROP_BIOTYPES = {
    "processed_pseudogene",
    "unprocessed_pseudogene",
    "transcribed_processed_pseudogene",
    "transcribed_unprocessed_pseudogene",
    "transcribed_unitary_pseudogene",
    "unitary_pseudogene",
    "polymorphic_pseudogene",
    "rRNA_pseudogene",
    "IG_pseudogene",
    "IG_C_pseudogene",
    "IG_J_pseudogene",
    "IG_V_pseudogene",
    "TR_J_pseudogene",
    "TR_V_pseudogene",
    "pseudogene",
}

TRANSLATED_BIOTYPES = {
    "protein_coding",
    "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_V_gene",
    "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene",
}

# Segments whose short RNA is carved out of a host intron and which therefore
# have no start site of their own. Flagged in the output because they are the
# one genuine case of a sub-component rather than a neighbour.
INTRON_HOSTED = {"snoRNA", "miRNA", "scaRNA", "snRNA", "misc_RNA"}


# ==========================================================================
# interval algebra
# ==========================================================================

def merge(intervals):
    """Union of half-open [start, end) intervals -> sorted disjoint list.

    This is rule 1. It only ever merges; it can never split, so no new small
    fragment can be created by running it.
    """
    if not intervals:
        return []
    iv = sorted(intervals)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def complement(intervals, lo, hi):
    """[lo, hi) minus a disjoint sorted list."""
    out, cur = [], lo
    for s, e in intervals:
        if e <= lo or s >= hi:
            continue
        s, e = max(s, lo), min(e, hi)
        if s > cur:
            out.append((cur, s))
        cur = max(cur, e)
    if cur < hi:
        out.append((cur, hi))
    return out


def overlaps(a, b):
    return a[0] < b[1] and b[0] < a[1]


class Index:
    """Bucketed lookup over a static disjoint or non-disjoint interval list.

    Linear scanning would be O(n*m) with n,m in the tens of thousands.
    """
    BUCKET = 100_000

    def __init__(self, items):
        # items: list of (start, end, payload)
        self.buckets = defaultdict(list)
        for it in items:
            s, e = it[0], it[1]
            for b in range(s // self.BUCKET, e // self.BUCKET + 1):
                self.buckets[b].append(it)

    def hits(self, s, e):
        seen, out = set(), []
        for b in range(s // self.BUCKET, e // self.BUCKET + 1):
            for it in self.buckets.get(b, ()):
                key = id(it)
                if key in seen:
                    continue
                seen.add(key)
                if it[0] < e and s < it[1]:
                    out.append(it)
        # sort on coordinates only: payloads are dicts and not comparable
        out.sort(key=lambda it: (it[0], it[1]))
        return out

    def count(self, s, e):
        return len(self.hits(s, e))

    def covered_bases(self, s, e):
        spans = merge([(max(h[0], s), min(h[1], e)) for h in self.hits(s, e)])
        return sum(b - a for a, b in spans)


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# ==========================================================================
# readers
# ==========================================================================

def parse_attrs(field):
    d = {}
    for part in field.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        k, _, v = part.partition(" ")
        d[k] = v.strip().strip('"')
    return d


def read_gtf(path, evidence_filter=True):
    """chr7 genes and their exons, one flattened exon set per gene.

    Returns (genes, unevidenced). The second list holds every transcribed
    sequence that failed the evidence rule, with its name, its kind and the
    position of its first base - enough to record it under the subband that
    holds it without giving it a node of its own."""
    genes, exons = {}, defaultdict(list)
    cds = defaultdict(list)
    unevidenced = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in CHROM_NAMES:
                continue
            feat = f[2]
            if feat not in ("gene", "exon", "CDS"):
                continue
            a = parse_attrs(f[8])
            gid = a.get("gene_id")
            if not gid:
                continue
            start, end = int(f[3]) - 1, int(f[4])       # GTF is 1-based closed
            if feat == "gene":
                bt = a.get("gene_type", a.get("gene_biotype", "unknown"))
                nm = a.get("gene_name", gid)
                if evidence_filter and not has_function_evidence(bt, nm):
                    unevidenced.append({"id": gid, "name": nm, "biotype": bt,
                                        "start": start, "end": end})
                    continue
                if not evidence_filter and bt in DROP_BIOTYPES:
                    unevidenced.append({"id": gid, "name": nm, "biotype": bt,
                                        "start": start, "end": end})
                    continue
                genes[gid] = {
                    "id": gid,
                    "name": a.get("gene_name", gid),
                    "biotype": bt,
                    "strand": f[6],
                    "start": start,
                    "end": end,
                }
            elif feat == "exon":
                exons[gid].append((start, end))
            else:
                cds[gid].append((start, end))
    for gid, g in genes.items():
        raw = exons.get(gid, [(g["start"], g["end"])])
        g["raw_exons"] = sorted(set(raw))   # distinct per-transcript exons
        g["exons"] = merge(raw)
        g["cds"] = merge(cds.get(gid, []))
        g["n_exons"] = len(g["exons"])
        # the segment's own introns: the gaps between consecutive exons,
        # inside the segment's own boundaries. Numbered like the exons:
        # intron 1 sits between exon 1 and exon 2.
        gaps = complement(g["exons"], g["start"], g["end"])
        if g["strand"] == "-":
            gaps = list(reversed(gaps))
        g["introns"] = {(a, b): i for i, (a, b) in enumerate(gaps, 1)}
        # padded span = the transcribed region plus its start site
        if g["strand"] == "+":
            g["span"] = (max(0, g["start"] - PROMOTER_PAD), g["end"])
        else:
            g["span"] = (g["start"], min(CHR7_LENGTH, g["end"] + PROMOTER_PAD))
    genes = {gid: g for gid, g in genes.items() if g["exons"]}

    # Sanity check. The first exon must touch the segment's start point: the
    # machinery begins there and what it reads next is in the RNA, so an
    # intron cannot precede exon 1. Same at the far end. Real annotation
    # always tiles exons out to both boundaries; a hit here means the input
    # is partial or malformed, and the leading gap will surface in the output
    # as an impossible "intron 1" before the first exon.
    bad = []
    for g in genes.values():
        if g["exons"][0][0] != g["start"] or g["exons"][-1][1] != g["end"]:
            bad.append(g["name"])
    if bad:
        sys.stderr.write(
            f"  WARNING: {len(bad)} segments whose first or last exon does "
            f"not reach the segment boundary. This cannot happen in real "
            f"annotation. Examples: {', '.join(bad[:5])}\n")
    unevidenced.sort(key=lambda g: g["start"])
    return genes, unevidenced


def read_trna(path):
    """The nuclear tRNA genes, which the main annotation does not carry.

    GENCODE ships them separately because they are found by a different
    predictor. Their kind is written as the amino acid they carry -
    Trp_tRNA, Pro_tRNA - and a broken copy is written Pseudo_tRNA, which is
    the same distinction the evidence rule makes everywhere else. Their name
    in the file is a bare number, so the name is built from the kind."""
    genes = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in CHROM_NAMES or f[2] != "tRNA":
                continue
            a = parse_attrs(f[8])
            kind = a.get("gene_type", "tRNA")
            if kind.startswith("Pseudo"):
                continue
            gid = "tRNA_" + a.get("gene_id", f[3])
            acid = kind.split("_")[0]
            genes[gid] = {
                "id": gid,
                "name": acid,
                "biotype": "tRNA",
                "strand": f[6],
                "start": int(f[3]) - 1,
                "end": int(f[4]),
            }
    return genes


def read_transcribed_enhancers(path):
    """Enhancers that were caught in the act of being transcribed.

    This is not a catalogue of candidates found by their chemical marks. It
    is the set of places where transcription starting in both directions was
    actually measured, which is what identifies an active enhancer. So every
    entry here is a transcribed sequence by observation, and it enters the
    hierarchy for the same reason a gene does: something copies it. What the
    short RNA does after it is made is a separate question, recorded as a
    type note and not decided here."""
    genes = {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or f[0] not in CHROM_NAMES:
                continue
            s, e = int(f[1]), int(f[2])
            gid = f"ENH_{s}_{e}"
            genes[gid] = {
                "id": gid,
                "name": f"{s:,}",
                "biotype": "transcribed_enhancer",
                "strand": ".",
                "start": s,
                "end": e,
                "samples": f[4] if len(f) > 4 else None,
            }
    return genes


def complete_single_exon(genes):
    """Give a single-exon gene the fields the builder expects of a gene.

    A tRNA and a transcribed enhancer have no exon table of their own: the
    whole element is one piece. They still need the same shape as every
    other segment so the rest of the builder does not have to know the
    difference."""
    for g in genes.values():
        g["raw_exons"] = [(g["start"], g["end"])]
        g["exons"] = [(g["start"], g["end"])]
        g["cds"] = []
        g["n_exons"] = 1
        g["introns"] = {}
        # No upstream pad. A transcribed enhancer has no promoter of its own
        # to fold in, and a tRNA gene's promoter is inside the gene, not in
        # front of it - the machine that copies it reads two stretches within
        # the seventy bases themselves. Padding either would invent a start
        # site where there is none.
        g["span"] = (g["start"], g["end"])
    return genes


# Kinds every cell transcribes, whatever else it is doing. The housekeeping
# list cannot say anything about these: it is built from messenger-RNA
# measurements and every row in it carries a RefSeq NM_ identifier, which
# only a protein-coding gene has. But a cell with no transfer RNA cannot
# build a protein, a cell with no small nucleolar RNA cannot finish a
# ribosome, and the Y RNAs are present in every cell type looked at. They
# belong in the same class as a housekeeping gene and are marked with them.
#
# miRNA is deliberately not here. It is among the most tissue-specific
# things in the genome - suppressing particular genes in particular cells is
# what it is for - so a gene that every cell transcribed would be a miRNA
# doing nothing.
ALWAYS_TRANSCRIBED_BIOTYPES = {"tRNA", "snoRNA", "scaRNA", "misc_RNA"}


def read_housekeeping(path):
    """Gene names transcribed in every tissue that has been looked at.

    The list is the HRT Atlas human housekeeping set, built by mining 11,281
    RNA-seq samples from 52 non-diseased tissues and cell types. It names
    genes, not positions, so it is joined to the annotation by name. It is
    also, by construction, a list of protein-coding genes only: every row
    carries a RefSeq NM_ identifier and most carry a CCDS one, and neither
    exists for a non-coding gene. So it says nothing about tRNA or the
    structural RNAs, though those are transcribed everywhere too."""
    names = set()
    with opener(path) as fh:
        head = fh.readline()
        sep = ";" if head.count(";") > head.count(",") else ","
        cols = [c.strip() for c in head.rstrip("\n").split(sep)]
        try:
            col = cols.index("Gene.name")
        except ValueError:
            col = 1
        for line in fh:
            f = line.rstrip("\n").split(sep)
            if len(f) > col and f[col].strip():
                names.add(f[col].strip())
    return names


def read_cytoband(path):
    """chr7 bands -> region / band / subband tree, from names like p22.3."""
    rows = []
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or f[0] not in CHROM_NAMES:
                continue
            rows.append((int(f[1]), int(f[2]), f[3], f[4]))
    rows.sort()
    tree = {}   # arm -> region -> band -> [subbands]
    for s, e, name, stain in rows:
        # The centromere is not part of either arm. The standard gives it two
        # names, 7p11.1 and 7q11.1, one on each side of the midpoint, but it
        # is one object and the midpoint is a convention. It is written once,
        # as its own node between the two arms, so leaving these rows in the
        # subband tree would put half of it inside each arm and count its
        # four megabases twice.
        if stain == "acen":
            continue
        arm = name[0]
        rest = name[1:]
        major, _, minor = rest.partition(".")
        region = major[0] if major else "?"
        band = major
        tree.setdefault(arm, {}).setdefault(region, {}).setdefault(band, [])
        tree[arm][region][band].append(
            {"name": f"7{arm}{rest}", "start": s, "end": e, "stain": stain}
        )
    return tree, rows


def read_bed(path):
    if not path or not os.path.exists(path):
        return []
    out = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or f[0] not in CHROM_NAMES:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue
            out.append((s, e, f[3] if len(f) > 3 else ""))
    return out


def read_repeats(path):
    """RepeatMasker .out, or fall back to BED."""
    if not path or not os.path.exists(path):
        return []
    out = []
    with opener(path) as fh:
        head = fh.readline()
        fh.seek(0)
        if head.startswith(("chr", "7\t")) and "\t" in head:
            return read_bed(path)
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            if f[4] not in CHROM_NAMES:
                continue
            out.append((int(f[5]) - 1, int(f[6]), f[10]))   # class/family
    return out


# ==========================================================================
# hierarchy construction
# ==========================================================================

def build_transcribed_regions(genes):
    """Rule 1 applied to gene spans. Each component carries its members."""
    spans = [g["span"] for g in genes.values()]
    comps = merge(spans)
    idx = Index([(g["span"][0], g["span"][1], g) for g in genes.values()])
    regions = []
    for s, e in comps:
        members = [h[2] for h in idx.hits(s, e)]
        members.sort(key=lambda g: g["span"])
        exonic = merge([x for g in members for x in g["exons"]])
        exonic = [(max(a, s), min(b, e)) for a, b in exonic]
        regions.append({
            "start": s, "end": e,
            "members": members,
            "exonic": exonic,
            "non_exonic": complement(exonic, s, e),
        })
    return regions


def sub_region(members, lo, hi):
    """A region-shaped dict over a subset of the members, clipped to a span."""
    exonic = merge([x for g in members for x in g["exons"]])
    exonic = [(max(a, lo), min(b, hi)) for a, b in exonic
              if a < hi and b > lo]
    return {"start": lo, "end": hi, "members": members,
            "exonic": exonic, "non_exonic": complement(exonic, lo, hi)}


def hosted_in_introns(members):
    """Members that sit entirely inside another member's intron.

    A gene lying inside another gene's intron is the one overlap the union
    rule handles badly. The union merges the two, and the host's intron then
    comes out as several unnamed pieces around the guest's exons - a fragment
    of an intron, which is not an intron. But it is one intron, it has a
    number, and the guest sits inside it. So the intron is drawn as a node
    and the guest is drawn underneath it, between two stretches with no known
    function. That is what the reader is actually looking at.

    Returns {(host, intron_start, intron_end, number): [guests]}.
    """
    out = {}
    for host in members:
        for (a, b), num in host["introns"].items():
            guests = [g for g in members
                      if g is not host and a <= g["span"][0]
                      and g["span"][1] <= b]
            if guests:
                out[(host["id"], a, b, num)] = sorted(
                    guests, key=lambda g: g["span"])
    # A guest that two hosts both claim goes to the innermost intron, so that
    # the nesting stays a tree.
    seen = {}
    for key in sorted(out, key=lambda k: k[2] - k[1]):
        for g in out[key]:
            seen.setdefault(g["id"], key)
    return {k: [g for g in v if seen[g["id"]] == k]
            for k, v in out.items()
            if any(seen[g["id"]] == k for g in v)}


def classify_overlap(region):
    """Which of the overlap shapes from the conversation this region is."""
    m = region["members"]
    if len(m) < 2:
        return "single"
    shapes = set()
    for i in range(len(m)):
        for j in range(i + 1, len(m)):
            a, b = m[i], m[j]
            if not overlaps(a["span"], b["span"]):
                continue
            same = a["strand"] == b["strand"]
            a_in_b = b["span"][0] <= a["span"][0] and a["span"][1] <= b["span"][1]
            b_in_a = a["span"][0] <= b["span"][0] and b["span"][1] <= a["span"][1]
            if a_in_b or b_in_a:
                shapes.add("nested_same_strand" if same else "full_antisense")
            elif same:
                shapes.add("partial_same_strand")
            else:
                # head-to-head if the two 5' ends face each other
                a5 = a["span"][0] if a["strand"] == "+" else a["span"][1]
                b5 = b["span"][0] if b["strand"] == "+" else b["span"][1]
                shapes.add("head_to_head" if abs(a5 - b5) < 5000 else "tail_overlap")
    return "+".join(sorted(shapes)) if shapes else "adjacent"


# Kinds whose members are related to each other without their names saying
# so. A tRNA gene is named after the amino acid it carries, so two tRNA
# genes side by side share no prefix, yet a run of them is a cluster in
# exactly the sense meant here. Transcribed enhancers are deliberately not
# in this set: there are thousands of them, they sit between everything, and
# making them a kind would both bury the gene clusters and cut every one of
# them in half.
CLUSTER_KINDS = {"tRNA"}


def cluster_key(g):
    """What relates this sequence to its neighbours, or None if nothing
    visible does."""
    if g.get("biotype") in CLUSTER_KINDS:
        return g["biotype"]
    # TRBV10-1, TRBJ1-1, HOXA13, MIR153-2. The hyphenated form was not read
    # before, which is why the largest cluster on chromosome 7 - the T-cell
    # receptor genes, most of whose names carry a hyphen - was never found,
    # though the docstring claimed it was.
    m = re.match(r"^([A-Z][A-Z0-9]*?)[0-9]+(?:-[0-9]+)?[A-Z]?$", g["name"])
    return m.group(1) if m else None


def find_clusters(members_by_region, max_gap=200_000, min_members=4):
    """Partial level. A run of related sequences in close proximity.

    A name-prefix heuristic stands in for the real criteria - shared origin,
    sequence similarity, shared control - which need alignment data. It finds
    the textbook clusters and misses the subtler ones. Anything it misses
    simply has no cluster node, which is the intended behaviour of a partial
    level.

    A sequence that no key relates to anything does not break a run. It sits
    inside the cluster and the cluster carries on around it, because a
    cluster is defined by what its members share and not by having nothing
    else between them. Breaking the run was what shattered the T-cell
    receptor cluster into six pieces and hid the HOXA cluster completely.
    """
    clusters = []
    flat = sorted(members_by_region, key=lambda g: g["span"])
    run = []
    for g in flat:
        k = cluster_key(g)
        if run and k and cluster_key(run[-1]) == k and \
                g["span"][0] - run[-1]["span"][1] < max_gap:
            run.append(g)
            continue
        if k is None and run:
            continue                      # unrelated neighbour: step over it
        if len(run) >= min_members:
            clusters.append((cluster_key(run[0]), list(run)))
        run = [g] if k else []
    if len(run) >= min_members:
        clusters.append((cluster_key(run[0]), list(run)))
    return clusters


# A transcribed sequence that is one piece, not a message spliced from
# several. Calling its body an exon would say it is part of something
# assembled, which is exactly what it is not: the whole element is the
# thing. So the piece carries the name of the thing.
WHOLE_PIECE_TAG = {
    "transcribed_enhancer": "transcribed_enhancer",
    "tRNA": "tRNA",
}


def piece_tag(g):
    return WHOLE_PIECE_TAG.get(g.get("biotype"), "exon")


def emit_with_clusters(w, cur, lo, hi, trs, idxs, exon_lookup):
    """Emit a span, opening a cluster node wherever a cluster is found.

    The cluster is a partial level: it appears only where a cluster exists,
    and elsewhere the transcribed regions attach straight to whatever holds
    them. It has nothing to do with fold domains. That is worth saying,
    because the search for clusters used to sit inside the loop over fold
    domains: with no fold-domain track there were no domains, so the loop
    never ran, so nothing on the chromosome was ever examined for clusters.
    """
    mem = [g for t in trs for g in t["members"]]
    cl = find_clusters(mem)
    if not cl:
        return emit_span(w, lo, hi, trs, idxs, exon_lookup)
    spans = []
    for cname, gs in cl:
        ids = {x["id"] for x in gs}
        holders = [t for t in trs
                   if any(g["id"] in ids for g in t["members"])]
        if not holders:
            continue
        clo, chi = min(t["start"] for t in holders), max(t["end"]
                                                         for t in holders)
        if spans and clo < spans[-1][1]:
            continue                  # two runs whose spans meet: keep one
        spans.append((clo, chi, cname, len(gs)))
    for clo, chi, cname, n in spans:
        if clo > cur:
            cur = emit_span(w, cur, clo,
                            [t for t in trs if cur <= t["start"] < clo],
                            idxs, exon_lookup)
        w.open("cluster", id=cname, members=n, start=clo, end=chi,
               partial_level="true", note=TN("cluster"))
        # everything that starts inside the cluster's reach belongs inside
        # it, member or not: the cluster is an interval, and an interval's
        # children have to tile it
        cur = emit_span(w, max(cur, clo), chi,
                        [t for t in trs if clo <= t["start"] < chi],
                        idxs, exon_lookup)
        w.close("cluster")
    return emit_span(w, cur, hi,
                     [t for t in trs if t["start"] >= cur], idxs, exon_lookup)


def assign(items, containers, key=lambda x: x["start"]):
    """Rule 2. Bucket items into containers by first base."""
    out = defaultdict(list)
    bounds = [(c["start"], c["end"], i) for i, c in enumerate(containers)]
    bounds.sort()
    import bisect
    starts = [b[0] for b in bounds]
    for it in items:
        pos = key(it)
        i = bisect.bisect_right(starts, pos) - 1
        if i < 0:
            i = 0
        out[bounds[i][2]].append(it)
    return out


def emit_span(w, lo, hi, trs, idxs, exon_lookup):
    """Walk [lo, hi) in coordinate order, alternating transcribed and not.

    Returns the cursor. A transcribed region assigned here by its first base
    may run past hi; the cursor then sits past hi, and the caller resumes
    from there. That is the first-base rule showing through.
    """
    cur = lo
    for t in sorted(trs, key=lambda x: x["start"]):
        if t["start"] > cur:
            describe_content(w, "untranscribed_region", cur, t["start"], idxs)
        write_transcribed(w, t, idxs, exon_lookup)
        cur = max(cur, t["end"])
    if cur < hi:
        describe_content(w, "untranscribed_region", cur, hi, idxs)
        cur = hi
    return cur


# ==========================================================================
# XML writing (streamed, so memory stays flat)
# ==========================================================================


# --------------------------------------------------------------------------
# Type-level notes.
#
# Each of these explains what a KIND of node is. Each was identical on
# every node of its kind, which is what makes it a description of the type
# rather than a fact about the object - so it is stated once, in the
# <vocabulary> block, instead of on tens of thousands of nodes.
# --inline-type-notes puts them back on every node, which is what earlier
# versions of this script did.
# --------------------------------------------------------------------------
INLINE_TYPE_NOTES = False
FLAT_CONTENT = False

TYPE_NOTES = {
    'no_housekeeping_area':
        "A stretch of the arm in which no gene is transcribed by every cell "
        "type that has been looked at. Its name is the band address it "
        "crosses, at the 850-band resolution - the address the subband level "
        "used to carry before it was dropped, kept here so that a position "
        "in this file can still be matched to a position in the literature. "
        "An area that spans several subbands is written as a range.",
    'intron_hosting':
        "This intron has one or more transcribed sequences living inside it, "
        "and they are drawn underneath it. The union rule would otherwise "
        "merge host and guest and leave the host's intron as several unnamed "
        "pieces around the guest's exons - and a piece of an intron is not "
        "an intron. It is one intron, it has a number, and what sits in it "
        "sits in it, so it is drawn as what it is.",
    'transcribed_enhancer':
        "A stretch that raises the rate at which some segment is copied, and "
        "that is itself copied while it does so. It is here because two-way "
        "transcription was measured starting inside it, which is the "
        "observation that says an enhancer is switched on - not a chemical "
        "mark that says it could be. The RNA made from it is short, carries "
        "neither of the two tags that protect an RNA, and is taken apart "
        "within minutes. Whether that RNA does a job before it is taken "
        "apart is not settled: in the few tens of cases tested by destroying "
        "the RNA while letting transcription continue, the served segment "
        "weakened in some and did not in others. The stretch is a transcribed "
        "region either way. Which segment it serves is not written here, "
        "because that relation is a graph and this file is a partition of "
        "the line - see the enhancer_target_graph annotation.",
    'tRNA':
        "Carries one amino acid to the machine that builds proteins, and "
        "reads three bases of the message to know where that amino acid "
        "goes. Copied by a different machine from the one that copies genes, "
        "which is why the main annotation does not list these at all and "
        "they arrive from a file of their own. About seventy bases long. "
        "Broken copies are marked as such at the source and are not "
        "admitted, by the same rule applied everywhere else.",
    'unevidenced_transcription':
        "Transcribed sequences that sit inside this subband and were not "
        "given a place in the hierarchy, because there is no evidence that "
        "they do anything. Two ways to pass the test: a known job, which "
        "GENCODE records as the gene's kind, or a name somebody gave it "
        "after characterising it. These failed both. They are listed here "
        "and not deleted, because 'nobody has shown what this does' is a "
        "statement about the state of knowledge and not about the sequence, "
        "and it may be wrong tomorrow. They carry no coordinates on purpose: "
        "giving them a range would make them look like intervals of the "
        "tree, and the tree is tiled exactly once by its levels.",
    'splice_sites':
        "A fixed two-base pair at each end, a pyrimidine-rich stretch and "
        "a lone branch-point adenine near the far end. All four marks sit "
        "in the intron, none in the exon: a mark inside an exon would ride "
        "along into every finished RNA. Two bases recur by chance every "
        "sixteen or so, which is why the cut is a choice among candidates "
        "rather than the reading of a sign.",
    'no_control_track':
        "No enhancer / anchor / conservation track supplied.",
    'merged_variant_exon':
        "Not an exon of any single splice variant: two or more variant exons "
        "with different boundaries were unioned into this block. In one cell "
        "only one of them exists.",
    'none_found':
        "The tracks were searched and nothing in this stretch passes the "
        "threshold. A statement about what is known, not about what is "
        "there.",
    'no_repeat_track':
        "No repeat track supplied. Expect roughly half the bases here to "
        "be dead copies of mobile elements - the single largest "
        "constituent, and the reason a window inside a transcribed region "
        "looks almost identical to a window outside one.",
    'transcribed_region_multi':
        "Holds more than one segment because their spans overlap, so the "
        "union made them one component. The union is geometric, not "
        "biological: unless the shape is full_antisense there is usually "
        "no functional relation between the members.",
    'start_site':
        "Folded into the segment by the threshold rule. The stretch just "
        "before the start point, on which the transcription machinery "
        "assembles. Neither exon nor intron.",
    'cpg_at_start':
        "Two thirds of segments carry a CpG island here. Unmethylated "
        "means the segment is accessible; methylated means shut, sometimes "
        "permanently.",
    'control_in_exon':
        "Control inside an exon. Possible but constrained: these bases "
        "already carry a job, so a site here is under two pressures at "
        "once. Common in the first and last exons, which are largely "
        "untranslated; rare in fully translated middle ones.",
    'exonic_region_union':
        "Not an exon of any one segment or variant: the boundaries differ, "
        "so the union made a block that is an exon in none of them.",
    'control_in_exon_shared':
        "Control sitting inside an exon. Possible but constrained: these "
        "bases already carry a job, so a control site here is under two "
        "pressures at once. Common in first and last exons, which are "
        "largely untranslated; rare in fully translated middle exons.",
    'start_site_outside':
        "Outside the boundaries of every member, so it is the stretch "
        "folded in as the start site. When two members sit head to head "
        "this is the piece between their two start points and both use it, "
        "which is why such pairs tend to be expressed together.",
    'non_exonic_shared_intron':
        "Exactly an intron of more than one member at once.",
    'telomere':
        "Tandem repeat of a six-base unit, folded so the cell does not "
        "read the chromosome end as a break. Hangs directly off the arm: "
        "not a fold domain, not a transcribed region, not exonic.",
    'region':
        "Numbering tier only. Has no content of its own: it is the span "
        "between two landmark bands, and exists so addresses stay stable "
        "when resolution improves. Numbers count from the centromere out, "
        "so on the short arm they run opposite to the coordinates: region "
        "1 is centromere-proximal and comes LAST in this file.",
    'band':
        "A stripe of even staining on a condensed chromosome. Light means "
        "dense in transcribed segments and loosely packed; dark the "
        "reverse. Biologically arbitrary; used as an address.",
    'subband_empty':
        "Nothing written here: a fold domain or transcribed region "
        "assigned to the previous subband by its first base already covers "
        "this stretch.",
    'tad':
        "Touches itself a lot and its neighbours little. An enhancer "
        "inside reaches only segments inside. The one grouping here "
        "resting on a real relation.",
    'cluster':
        "Descends by repeated duplication of one ancestral segment; opens "
        "and closes as a block. Real but covering only a small fraction, "
        "so a partial level: where absent, regions attach straight to the "
        "fold domain.",
    'boundary_note':
        "Content assigned here by the first-base rule runs past the "
        "subband boundary. Written once, here; the next subband resumes "
        "after it.",
    'centromere':
        "A 171-base unit repeated end to end. The sequence carries almost "
        "no information; a protein mark on top decides the function, and "
        "that mark is inherited without being written in the sequence. "
        "Outside both arms, so outside the tree.",
}



# What each kind of element is. Type-level, like TYPE_NOTES: it was repeated on
# every element of the kind, so it is stated once in the vocabulary instead.
ELEMENT_NOTES = {
    "enhancer":
        "Bound by control proteins; raises transcription rate. May serve a "
        "segment far away, reached by the DNA looping. Its link to that "
        "segment is not proximity and is not captured by any partition of "
        "the line.",
    "anchor":
        "Bound by the single loop-forming protein. Defines the ends of a "
        "fold domain.",
    "conserved_unassigned":
        "Nearly unchanged across mammals, no identified job. Passes the "
        "threshold on conservation alone.",
}


def EN(element_type):
    """The type-level note for an element kind, or None when the vocabulary
    carries it."""
    return (ELEMENT_NOTES.get(element_type)
            if INLINE_TYPE_NOTES else None)


def join_notes(*parts):
    """Join the parts of a note that are present. None when none are."""
    kept = [p.strip() for p in parts if p]
    return " ".join(kept) if kept else None


def TN(key):
    """The type-level note for `key`, or None when the vocabulary carries it."""
    return TYPE_NOTES[key] if INLINE_TYPE_NOTES else None

class W:
    def __init__(self, fh):
        self.fh, self.d = fh, 0

    # the element name is _tag, with an underscore, so that a tag may itself
    # carry an attribute called "tag" - the vocabulary block needs exactly that
    def open(self, _tag, **kw):
        self.fh.write("  " * self.d + "<" + _tag + self._a(kw) + ">\n")
        self.d += 1

    def leaf(self, _tag, text=None, **kw):
        a = self._a(kw)
        if text is None:
            self.fh.write("  " * self.d + f"<{_tag}{a}/>\n")
        else:
            self.fh.write("  " * self.d + f"<{_tag}{a}>{escape(str(text))}</{_tag}>\n")

    def close(self, _tag):
        self.d -= 1
        self.fh.write("  " * self.d + f"</{_tag}>\n")

    def comment(self, text):
        for ln in text.strip().split("\n"):
            # a double hyphen is illegal inside an XML comment
            safe = ln.strip().replace("--", "\u2013\u2013")
            self.fh.write("  " * self.d + f"<!-- {safe} -->\n")

    @staticmethod
    def _a(kw):
        return "".join(
            f" {k}={quoteattr(str(v))}"
            for k, v in kw.items() if v is not None and v != ""
        )



# ---------------------------------------------------------------------------
# The vocabulary block.
#
# The file uses two kinds of tag and they must not be confused:
#
#   LEVEL        an interval of bases. It has a start and an end, it is a node
#                in the hierarchy, and the levels inside it tile it exactly
#                once. These are the only tags a browser should draw as rows
#                of a tree.
#
#   DESCRIPTION  a property of the interval that contains it. <functional>,
#                <element>, <contains>, <splice_sites>, <boundary_note> and
#                the rest are not stretches of DNA and have no coordinates.
#                Drawing them as nodes would break the one guarantee the tree
#                gives - that every row is a real stretch of bases and that
#                siblings tile their parent - so they belong in the reader's
#                description of the interval, not in its child list.
#
# Stating this in the file rather than leaving each reader to infer it is the
# point of the block: the distinction is the design, not a rendering detail.
# ---------------------------------------------------------------------------
def write_vocabulary(w):
    """Declare every tag as a level or a description, with its Hebrew name."""
    try:
        from labels_he import LEVELS, DESCRIPTIONS, ELEMENTS, VALUES
    except ImportError:            # generator must still run without the labels
        return
    VALUES_HE = VALUES
    w.open("vocabulary",
           note="Which tags are objects in the hierarchy and which describe the "
                "object they sit in. A level is an interval of bases and a node "
                "in the tree. A description has no coordinates, belongs to the "
                "interval that contains it, and is never a node.")
    for tag in LEVEL_ORDER:
        lv = LEVELS.get(tag)
        if not lv:
            continue
        w.open("level", tag=tag, he=lv["he"])
        w.leaf("what", text=lv["what"])
        if lv.get("holds"):
            w.leaf("holds", text=lv["holds"])
        for key in TYPE_NOTE_OF.get(tag, ()):
            w.leaf("type_note", text=TYPE_NOTES[key], key=key)
        w.close("level")
    for tag, (he, what) in DESCRIPTIONS.items():
        w.open("description", tag=tag, he=he)
        w.leaf("what", text=what)
        for key in TYPE_NOTE_OF.get(tag, ()):
            w.leaf("type_note", text=TYPE_NOTES[key], key=key)
        w.close("description")
    for etype, (he, what) in ELEMENTS.items():
        w.open("element_type", type=etype, he=he)
        w.leaf("what", text=what)
        if etype in ELEMENT_NOTES:
            w.leaf("type_note", text=ELEMENT_NOTES[etype], key=etype)
        w.close("element_type")
    w.close("vocabulary")


# Which type-level notes belong to which tag, so a reader can tell a canned
# explanation apart from something said about one particular object.
TYPE_NOTE_OF = {
    "unevidenced_transcription": ("unevidenced_transcription",),
    "no_housekeeping_area": ("no_housekeeping_area",),
    "intron": ("intron_hosting",),
    "transcribed_enhancer": ("transcribed_enhancer",),
    "tRNA": ("tRNA",),
    "telomere": ("telomere",),
    "centromere": ("centromere",),
    "region": ("region",),
    "subband": ("subband_empty",),
    "tad": ("tad",),
    "cluster": ("cluster",),
    "start_site": ("start_site", "start_site_outside"),
    "transcribed_region": ("transcribed_region_multi",),
    "exon": ("merged_variant_exon",),
    "exonic_region": ("exonic_region_union", "control_in_exon_shared"),
    "non_exonic_region": ("non_exonic_shared_intron",),
    "splice_sites": ("splice_sites",),
    "boundary_note": ("boundary_note",),
    "element": ("no_control_track", "no_repeat_track", "cpg_at_start",
                "control_in_exon", "none_found"),
}

LEVEL_ORDER = ["chromosome", "arm", "no_housekeeping_area", "tad",
               "cluster", "transcribed_region", "untranscribed_region",
               "segment", "start_site", "exon", "transcribed_enhancer",
               "tRNA", "intron", "exonic_region",
               "non_exonic_region", "enhancer", "silencer", "anchor",
               "cpg_island", "conserved_unassigned", "control_region",
               "no_function_region", "telomere", "centromere"]


# ---------------------------------------------------------------------------
# Splitting a non-coding stretch into what has a job and what does not
#
# An intron and an untranscribed region used to be leaves. The file said
# "18 enhancers, 5 anchors" and stopped there. That is a count, not a place,
# and a reader who wants to know WHERE inside the intron has nowhere to go.
#
# Where the tracks give coordinates the stretch is now split into blocks that
# tile it exactly once:
#
#   a block with a job     named and typed by what it is - enhancer, anchor,
#                          conserved_unassigned. Where two annotations
#                          overlap, rule 1 applies: take the union, nothing
#                          has to win. A block that is exactly one kind is
#                          called that kind; a block holding more than one
#                          kind is a control_region, and says what is in it.
#
#   a block with none      no_function_region. Far from empty - this is where
#                          the mobile-element debris lives, which is most of
#                          the bases - but nothing in it is known to do
#                          anything. This is the relevance split the design
#                          asked for, made into blocks instead of counts.
#
# Without the tracks there are no coordinates to split on, and the stretch
# stays a leaf described by counts, exactly as before. Coordinates are never
# invented.
#
# An annotation that runs past the end of the stretch is CLIPPED to it, and
# says so with clipped="true" and its full extent. The first-base rule is for
# assigning a child to one container out of several; it cannot be used here,
# because letting a block overrun would break the tiling of the intron by its
# own children. The part of an enhancer that lies inside this intron is
# itself a real stretch of bases, which is what a block is.
# ---------------------------------------------------------------------------
FUNCTIONAL_TRACKS = (("enhancer", "enh"), ("anchor", "anc"),
                     ("conserved_unassigned", "cons"))

BLOCK_ID_PREFIX = {"enhancer": "ENH", "anchor": "ANC",
                   "conserved_unassigned": "CNS", "control_region": "CTL"}


def functional_blocks(s, e, idxs):
    """[(start, end, members)] - the union of everything with a job in [s,e),
    split into connected components. members are the annotations the block was
    made of, clipped to the stretch."""
    items = []
    for etype, key in FUNCTIONAL_TRACKS:
        idx = idxs.get(key)
        if idx is None:
            continue
        for h in idx.hits(s, e):
            bs, be = max(h[0], s), min(h[1], e)
            if be > bs:
                items.append({"start": bs, "end": be, "type": etype,
                              "name": h[2] or None,
                              "full_start": h[0], "full_end": h[1]})
    if not items:
        return []
    return [(cs, ce, [i for i in items if i["start"] < ce and cs < i["end"]])
            for cs, ce in merge([(i["start"], i["end"]) for i in items])]


def write_no_known_function(w, s, e, idxs, fn_bases=0):
    """The element list for bases with no known job: what the debris is."""
    length = e - s
    w.open("no_known_function")
    rep = idxs.get("rep")
    if rep is not None:
        by_fam = defaultdict(int)
        for h in rep.hits(s, e):
            fam = (h[2] or "?").split("/")[0]
            by_fam[fam] += min(h[1], e) - max(h[0], s)
        for fam, b in sorted(by_fam.items(), key=lambda x: -x[1])[:6]:
            w.leaf("element", type="mobile_element_copy", family=fam, bases=b)
        rb = sum(by_fam.values())
        w.leaf("element", type="unassigned_sequence",
               bases=max(0, length - fn_bases - rb))
    else:
        w.leaf("element", type="mobile_element_copy",
               note=TN("no_repeat_track"))
        w.leaf("element", type="unassigned_sequence",
               bases=max(0, length - fn_bases))
    w.close("no_known_function")


def write_dead_block(w, s, e, idxs):
    w.open("no_function_region", start=s, end=e, length=e - s)
    write_no_known_function(w, s, e, idxs)
    w.close("no_function_region")


def write_live_block(w, s, e, members):
    """One block that has a job. Named and typed by what it is."""
    kinds = {m["type"] for m in members}
    tag = members[0]["type"] if len(kinds) == 1 else "control_region"
    named = [m["name"] for m in members if m["name"]]
    clipped = any(m["full_start"] < s or m["full_end"] > e for m in members)
    attrs = dict(
        # the id is built from the coordinate, so it is stable and obviously
        # derived. A name, when the track carries one, is the real identity.
        id="%s-%d" % (BLOCK_ID_PREFIX.get(tag, "REG"), s),
        name=named[0] if len(named) == 1 else None,
        start=s, end=e, length=e - s,
        elements=len(members) if len(members) > 1 else None,
        clipped="true" if clipped else None,
    )
    if len(members) == 1 and not clipped:
        w.leaf(tag, **attrs)
        return
    w.open(tag, **attrs)
    w.open("contains")
    for m in members:
        w.leaf("element", type=m["type"], name=m["name"],
               start=m["start"], end=m["end"],
               full_start=m["full_start"] if m["full_start"] < s else None,
               full_end=m["full_end"] if m["full_end"] > e else None)
    w.close("contains")
    w.close(tag)


def write_relevance_split(w, s, e, idxs):
    """Tile [s,e) with blocks that have a job and blocks that do not.
    False when there is nothing to split on, and the caller falls back to
    describing the stretch by counts."""
    if FLAT_CONTENT:
        return False
    blocks = functional_blocks(s, e, idxs)
    if not blocks:
        return False
    cur = s
    for bs, be, members in blocks:
        if bs > cur:
            write_dead_block(w, cur, bs, idxs)
        write_live_block(w, bs, be, members)
        cur = be
    if cur < e:
        write_dead_block(w, cur, e, idxs)
    return True


def describe_content(w, tag, s, e, idxs, number=None, **extra):
    """A non-coding stretch: split into blocks where that is possible, and
    described by counts where it is not."""
    length = e - s
    w.open(tag, number=number, start=s, end=e, length=length, **extra)
    if tag == "intron":
        w.leaf("splice_sites",
               note=TN("splice_sites"))

    if not write_relevance_split(w, s, e, idxs):
        # Nothing to split on. Either the tracks are absent, or they are
        # present and this stretch has nothing in them.
        w.open("functional")
        total_fn = 0
        rows = []
        for label, idx in (("enhancer", idxs.get("enh")),
                           ("anchor", idxs.get("anc")),
                           ("conserved_unassigned", idxs.get("cons"))):
            if idx is None:
                continue
            n = idx.count(s, e)
            b = idx.covered_bases(s, e)
            total_fn += b
            if n:
                rows.append((label, n, b))
        for label, n, b in rows:
            w.leaf("element", type=label, count=n, bases=b, note=EN(label))
        if not any(k in idxs for k in ("enh", "anc", "cons")):
            w.leaf("element", type="unavailable",
                   note=TN("no_control_track"))
        elif not rows:
            # say it once, instead of three rows each reading zero
            w.leaf("element", type="none_found", note=TN("none_found"))
        w.close("functional")
        write_no_known_function(w, s, e, idxs, total_fn)
    w.close(tag)


def emit_hosting_intron(w, a, b, host, number, guests, idxs, exon_lookup):
    """One intron of one gene, with the genes that live inside it.

    The children tile the intron: a stretch with no known function, the
    guest, a stretch with no known function, and so on. Where the functional
    tracks are present those flanking stretches are split by relevance like
    any other; where they are not they are described by counts.
    """
    w.open("intron", number=number, start=a, end=b, length=b - a,
           segment=host["name"], hosts=len(guests),
           note=TN("intron_hosting"))
    w.leaf("splice_sites", note=TN("splice_sites"))
    # Guests can overlap each other, so apply rule 1 among them too: the
    # connected components of their spans are what gets drawn, each with its
    # own members.
    spans = merge([(max(a, g["span"][0]), min(b, g["span"][1]))
                   for g in guests])
    cur = a
    for lo, hi in spans:
        if lo > cur:
            write_flank(w, cur, lo, idxs)
        here = [g for g in guests
                if g["span"][0] < hi and lo < g["span"][1]]
        write_transcribed(w, sub_region(here, lo, hi), idxs, exon_lookup)
        cur = hi
    if cur < b:
        write_flank(w, cur, b, idxs)
    w.close("intron")


def write_flank(w, s, e, idxs):
    """A stretch of an intron on either side of what lives inside it.

    It has to be a node and not a description, because it is one of the
    children that tile the intron. Without the functional tracks it is one
    block with no known function; with them it is split by relevance like
    any other stretch."""
    if write_relevance_split(w, s, e, idxs):
        return
    write_dead_block(w, s, e, idxs)


def write_transcribed(w, tr, idxs, exon_lookup):
    m = tr["members"]
    ex_bases = sum(b - a for a, b in tr["exonic"])
    span = tr["end"] - tr["start"]
    single = len(m) == 1

    if single and piece_tag(m[0]) != "exon":
        # The area is exactly one thing that is one piece. Name it that
        # thing. Wrapping it in a segment, and the segment in turn around a
        # single child of the same extent, would be one interval written
        # three times.
        g = m[0]
        w.leaf(piece_tag(g), name=g["name"], id=g["id"],
               housekeeping="true" if tr.get("housekeeping") else None,
               strand=g["strand"] if g["strand"] in "+-" else None,
               start=tr["start"], end=tr["end"], length=span)
        return

    if single:
        # No point in a wrapper holding one item. The region IS the segment,
        # so name it that and put the segment's own attributes on it. The
        # start/end are still the union-derived ones, which for a lone
        # segment means its span plus the folded-in start site.
        g = m[0]
        w.open("segment",
               name=g["name"], id=g["id"], biotype=g["biotype"],
               housekeeping="true" if tr.get("housekeeping") else None,
               strand=g["strand"], start=tr["start"], end=tr["end"],
               length=span, exons=g["n_exons"],
               segment_start=g["start"], segment_end=g["end"],
               translated="true" if g["biotype"] in TRANSLATED_BIOTYPES else "false",
               intron_hosted="true" if g["biotype"] in INTRON_HOSTED else None,
               exonic_bases=ex_bases,
               exonic_fraction=round(ex_bases / max(1, span), 4))
        container = "segment"
    else:
        # Name the region after its members. Without this the row reads
        # "transcribed region 12" and the gene a reader came looking for -
        # CFTR, EGFR, BRAF - appears nowhere in the tree, only in a list
        # inside the panel. On real chromosome 7 that is 79% of all segments.
        # The lead member is the longest protein-coding one, or just the
        # longest; the rest are counted.
        lead = sorted(m, key=lambda g: (g["biotype"] in TRANSLATED_BIOTYPES,
                                        g["end"] - g["start"]))[-1]
        label = lead["name"] if len(m) == 1 else "%s +%d" % (lead["name"],
                                                            len(m) - 1)
        w.open("transcribed_region", name=label,
               housekeeping=",".join(tr["housekeeping"])
               if tr.get("housekeeping") else None,
               start=tr["start"], end=tr["end"], length=span,
               segments=len(m), overlap_shape=classify_overlap(tr),
               exonic_bases=ex_bases,
               exonic_fraction=round(ex_bases / max(1, span), 4),
               note=TN("transcribed_region_multi"))
        w.open("constituent_segments")
        for g in m:
            w.leaf("segment", name=g["name"], id=g["id"], biotype=g["biotype"],
                   strand=g["strand"], start=g["start"], end=g["end"],
                   exons=g["n_exons"],
                   translated="true" if g["biotype"] in TRANSLATED_BIOTYPES else "false",
                   intron_hosted="true" if g["biotype"] in INTRON_HOSTED else None)
        w.close("constituent_segments")
        container = "transcribed_region"

    # A member that sits entirely inside another member's intron is lifted
    # out of the union and drawn under that intron instead. See
    # hosted_in_introns.
    nests = {} if single else hosted_in_introns(m)
    if nests:
        guests = {g["id"] for v in nests.values() for g in v}
        outer = [g for g in m if g["id"] not in guests]
        if outer:
            tr = sub_region(outer, tr["start"], tr["end"])
            nests = {(a, b): (hid, num, v)
                     for (hid, a, b, num), v in nests.items()}
        else:
            nests = {}

    parts = ([("E", a, b) for a, b in tr["exonic"]] +
             [("N", a, b) for a, b in tr["non_exonic"]])
    parts.sort(key=lambda p: p[1])

    if single:
        # No overlap, so the union produced exactly this segment's own exons
        # and introns. Use the real names and the real numbering. Two things
        # still need care:
        #   - the padded upstream stretch is neither exon nor intron; it is
        #     the start site, and gets its own tag
        #   - a merged block can still cover two exons of two different
        #     splice variants whose boundaries differ, in which case it is
        #     not an exon of any single variant. Flagged where it happens.
        g = m[0]
        rev = g["strand"] == "-"
        # exactly the stretch folded in by the threshold rule, nothing more
        pad = (g["end"], tr["end"]) if rev else (tr["start"], g["start"])
        ei = ii = 0
        ordered = list(reversed(parts)) if rev else parts

        def emit_start_site(s, e):
            w.open("start_site", start=s, end=e, length=e - s,
                   note=TN("start_site"))
            if "cons" in idxs and idxs["cons"].count(s, e):
                w.leaf("element", type="cpg_island_or_conserved",
                       count=idxs["cons"].count(s, e),
                       note=TN("cpg_at_start"))
            w.close("start_site")

        for kind, s, e in ordered:
            if kind == "N":
                ps, pe = max(s, pad[0]), min(e, pad[1])
                if ps < pe:
                    # split the block: the pad, and whatever else it holds
                    rest = [(a, b) for a, b in
                            ((s, ps), (pe, e)) if b > a]
                    pieces = ([(ps, pe, "pad")] +
                              [(a, b, "flank") for a, b in rest])
                    pieces.sort(key=lambda x: x[0], reverse=rev)
                    for a, b, what in pieces:
                        if what == "pad":
                            emit_start_site(a, b)
                        else:
                            ii += 1
                            describe_content(w, "intron", a, b, idxs, number=ii)
                    continue
                ii += 1
                describe_content(w, "intron", s, e, idxs, number=ii)
                continue

            if kind == "E":
                ei += 1
                n_raw = sum(1 for rs, re_ in g["raw_exons"]
                            if rs < e and s < re_)
                clean = (s, e) in g["raw_exons"]
                translated = None
                if g["cds"]:
                    ov = any(cs < e and s < ce for cs, ce in g["cds"])
                    full = any(cs <= s and e <= ce for cs, ce in g["cds"])
                    translated = "full" if full else ("partial" if ov else "none")
                extra = [(lab, key) for lab, key in
                         (("enhancer", "enh"), ("anchor", "anc"))
                         if key in idxs and idxs[key].count(s, e)]
                attrs = dict(
                    number=ei, start=s, end=e, length=e - s,
                    translated=translated,
                    variant_exons=n_raw if n_raw > 1 else None,
                    merged_variants=None if clean else "true",
                    note=None if clean else TN("merged_variant_exon"),
                )
                tag = piece_tag(g)
                if tag != "exon":
                    # one piece, not a spliced message: the numbering and
                    # the translation question do not apply to it
                    attrs = dict(start=s, end=e, length=e - s)
                # nothing inside -> leaf
                if not extra:
                    w.leaf(tag, **attrs)
                else:
                    w.open(tag, **attrs)
                    for label, key in extra:
                        w.leaf("element", type=label,
                               count=idxs[key].count(s, e),
                               note=TN("control_in_exon"))
                    w.close(tag)
            else:
                ii += 1
                describe_content(w, "intron", s, e, idxs, number=ii)
        w.close(container)
        return

    for kind, s, e in parts:
        if kind == "E":
            hits = exon_lookup(s, e)
            extra = [(lab, key) for lab, key in
                     (("enhancer", "enh"), ("anchor", "anc"))
                     if key in idxs and idxs[key].count(s, e)]

            def translation_of(gg, es, ee):
                if not gg["cds"]:
                    return None
                ov = any(cs < ee and es < ce for cs, ce in gg["cds"])
                full = any(cs <= es and ee <= ce for cs, ce in gg["cds"])
                return "full" if full else ("partial" if ov else "none")

            # One exon, boundaries matching the block exactly, nothing else
            # inside: the block IS that exon, so name it that and make it a
            # leaf. This is the common case even here.
            if len(hits) == 1 and not extra and \
                    hits[0][2] == s and hits[0][3] == e:
                gg, num, es, ee = hits[0]
                tag = piece_tag(gg)
                if tag == "exon":
                    w.leaf(tag, segment=gg["name"], number=num,
                           start=s, end=e, length=e - s,
                           translated=translation_of(gg, es, ee))
                else:
                    w.leaf(tag, name=gg["name"], start=s, end=e,
                           length=e - s)
                continue

            # Otherwise the block is not an exon of anything: it is the union
            # of two or more exons with different boundaries, or it carries
            # something besides an exon.
            w.open("exonic_region", start=s, end=e, length=e - s,
                   exons_unioned=len(hits) if len(hits) > 1 else None,
                   note=TN("exonic_region_union")
                        if len(hits) > 1 else None)
            w.open("contains")
            for gg, num, es, ee in hits:
                tag = piece_tag(gg)
                if tag == "exon":
                    w.leaf(tag, segment=gg["name"], number=num,
                           exon_start=es, exon_end=ee,
                           translated=translation_of(gg, es, ee))
                else:
                    w.leaf(tag, name=gg["name"], start=es, end=ee)
            for label, key in extra:
                w.leaf("element", type=label, count=idxs[key].count(s, e),
                       note=TN("control_in_exon_shared"))
            w.close("contains")
            w.close("exonic_region")
        else:
            # Same principle as for exons. A block with no exons in it is
            # usually just an intron of one of the members; only name it
            # something vaguer when it genuinely is not one.
            body = merge([(gg["start"], gg["end"]) for gg in m])

            def emit_pad(a, b):
                users = []
                for gg in m:
                    p = (gg["end"], gg["span"][1]) if gg["strand"] == "-" \
                        else (gg["span"][0], gg["start"])
                    if p[0] < b and a < p[1]:
                        users.append(gg["name"])
                w.leaf("start_site", start=a, end=b, length=b - a,
                       serves=",".join(users) if users else None,
                       shared="true" if len(users) > 1 else None,
                       note=TN("start_site_outside"))

            def emit_body(a, b):
                if (a, b) in nests:
                    hid, num, v = nests[(a, b)]
                    host = next(gg for gg in m if gg["id"] == hid)
                    emit_hosting_intron(w, a, b, host, num, v, idxs,
                                        exon_lookup)
                    return
                owners = [gg for gg in m if (a, b) in gg["introns"]]
                inside = [gg for gg in m if gg["start"] <= a and b <= gg["end"]]
                if len(owners) == 1:
                    gg = owners[0]
                    also = [x["name"] for x in inside if x is not gg]
                    describe_content(
                        w, "intron", a, b, idxs,
                        number=gg["introns"][(a, b)],
                        segment=gg["name"],
                        also_inside=",".join(also) if also else None,
                    )
                else:
                    holders = [x["name"] for x in inside]
                    describe_content(
                        w, "non_exonic_region", a, b, idxs,
                        within=",".join(holders) if holders else None,
                        note=TN("non_exonic_shared_intron") if owners else
                             "Not an intron of any one member. The members' "
                             "exons do not line up, so one member's exon cuts "
                             "another member's intron into pieces, and a "
                             "piece of an intron is not an intron.",
                    )

            # split the block at the boundary between real segment body and
            # the folded-in pad, so a pad label never swallows a tail
            pieces = ([(a, b, "pad") for a, b in complement(body, s, e)] +
                      [(max(a, s), min(b, e), "body") for a, b in body
                       if a < e and s < b])
            for a, b, what in sorted(pieces):
                if b <= a:
                    continue
                (emit_pad if what == "pad" else emit_body)(a, b)
    w.close(container)


# ==========================================================================
# main
# ==========================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--cytoband", default=os.path.join(
                        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "data", "hg38.cytoband.tsv"),
                    help="band table. Defaults to the copy in data/, which is "
                         "GRCh38 at 850-band resolution and has not changed "
                         "since 2013. Pass a path to override it.")
    ap.add_argument("--tads")
    ap.add_argument("--enhancers")
    ap.add_argument("--anchors")
    ap.add_argument("--repeats")
    ap.add_argument("--conserved")
    ap.add_argument("--out", default="chr7_full.xml")
    ap.add_argument("--flat-content", action="store_true",
                    help="do not split introns and untranscribed regions into "
                         "blocks by relevance; describe them by counts, as "
                         "before. Smaller file, far fewer nodes, and no "
                         "answer to the question of WHERE inside the intron.")
    ap.add_argument("--trna", metavar="GTF",
                    help="the nuclear tRNA genes, which GENCODE ships in a "
                         "file of their own. Without this the hierarchy has "
                         "no tRNA at all, because the main annotation has "
                         "none.")
    ap.add_argument("--transcribed-enhancers", metavar="BED",
                    help="enhancers identified by measured two-way "
                         "transcription rather than by chemical marks. They "
                         "enter the transcribed set for the same reason a "
                         "gene does: something copies them.")
    ap.add_argument("--housekeeping", metavar="CSV",
                    help="names of the genes transcribed in every tissue. "
                         "The level under the arm is built around them: "
                         "without this the whole arm is one stretch holding "
                         "no housekeeping gene.")
    ap.add_argument("--no-evidence-filter", action="store_true",
                    help="admit every transcribed sequence except the "
                         "pseudogenes, as the generator did before the "
                         "evidence rule was applied. Restores the earlier "
                         "output: 3,055 sequences covering 72.8%% of "
                         "chromosome 7 instead of 1,420 covering 51.9%%.")
    ap.add_argument("--inline-type-notes", action="store_true",
                    help="repeat each type-level note on every node instead of "
                         "stating it once in <vocabulary>. Larger file, same "
                         "information.")
    args = ap.parse_args()
    global INLINE_TYPE_NOTES, FLAT_CONTENT
    INLINE_TYPE_NOTES = args.inline_type_notes
    FLAT_CONTENT = args.flat_content

    sys.stderr.write("reading annotation...\n")
    genes, unevidenced = read_gtf(args.gtf, not args.no_evidence_filter)
    for label, path, reader in (
            ("nuclear tRNA", args.trna, read_trna),
            ("transcribed enhancers", args.transcribed_enhancers,
             read_transcribed_enhancers)):
        if not path:
            continue
        extra = complete_single_exon(reader(path))
        genes.update(extra)
        sys.stderr.write(f"  {len(extra)} {label}\n")
    band_tree, band_rows = read_cytoband(args.cytoband)
    sys.stderr.write(f"  {len(genes)} segments, {len(band_rows)} bands\n")

    idxs = {}
    for key, path, rd in (("enh", args.enhancers, read_bed),
                          ("anc", args.anchors, read_bed),
                          ("cons", args.conserved, read_bed),
                          ("rep", args.repeats, read_repeats)):
        if path:
            data = rd(path)
            if data:
                idxs[key] = Index(data)
                sys.stderr.write(f"  {key}: {len(data)} rows\n")

    exon_items = []
    for g in genes.values():
        for i, (s, e) in enumerate(g["exons"], 1):
            n = i if g["strand"] == "+" else g["n_exons"] - i + 1
            exon_items.append((s, e, (g, n)))
    exon_idx = Index(exon_items)

    def exon_lookup(s, e):
        return [(h[2][0], h[2][1], h[0], h[1]) for h in exon_idx.hits(s, e)]

    sys.stderr.write("building regions...\n")
    trs = build_transcribed_regions(genes)
    sys.stderr.write(f"  {len(trs)} transcribed regions\n")

    housekeeping = read_housekeeping(args.housekeeping) \
        if args.housekeeping else set()
    for t in trs:
        hk = [g["name"] for g in t["members"]
              if g["name"] in housekeeping
              or g["biotype"] in ALWAYS_TRANSCRIBED_BIOTYPES]
        if hk:
            t["housekeeping"] = sorted(set(hk))
    n = sum(1 for t in trs if t.get("housekeeping"))
    kinds = defaultdict(int)
    for t in trs:
        for g in t["members"]:
            if g["name"] in housekeeping:
                kinds["housekeeping gene"] += 1
            elif g["biotype"] in ALWAYS_TRANSCRIBED_BIOTYPES:
                kinds[g["biotype"]] += 1
    sys.stderr.write(f"  {n} of them hold something every cell transcribes\n")
    for k, v in sorted(kinds.items(), key=lambda x: -x[1]):
        sys.stderr.write(f"    {v:>4} {k}\n")
    if not housekeeping:
        sys.stderr.write("  no housekeeping list given, so only the "
                         "always-transcribed RNA kinds are marked\n")

    tads = [{"start": s, "end": e, "name": n} for s, e, n in read_bed(args.tads)] \
        if args.tads else []

    with open(args.out, "w") as fh:
        w = W(fh)
        fh.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        w.comment("""
        CHROMOSOME 7, full, at exonic-region resolution.
        Generated by build_chr7.py from GENCODE and the UCSC cytoband table.
        Every coordinate here comes from those files. Nothing is estimated.

        HIERARCHY
          chromosome > arm > transcribed_region holding a housekeeping gene
                           | no_housekeeping_area > [cluster]
            > transcribed_region > exon | intron | exonic_region
                                 | non_exonic_region
            > untranscribed_region

        The arm's children alternate between a transcribed area holding a
        gene that every cell type copies, and an area holding none of them.
        The second kind carries in its name the band address it crosses, at
        the 850-band resolution: the region and subband levels are gone, but
        the address they carried is not.

        A cluster is a partial level: where there is none, transcribed
        regions attach to the parent. An intron that has genes living inside
        it is drawn as a node with those genes under it.

        THREE RULES
          1. Overlapping entities are unioned and split into connected
             components. Nothing has to win.
          2. A child crossing a parent boundary is assigned by its first
             base. A convention, not a discovery.
          3. Groupings that do not cover become annotations, not levels.

        THRESHOLD
          A transcribed region is the union of gene spans of every biotype
          except the broken copies, each padded upstream to fold in its
          start site.

        CAVEAT
          Everything below the subband is a union over all cell types and
          all splice variants. No single cell realises all of it. In one
          cell, on one strand, on one parental copy, in a short window,
          the alternation is clean.
        """)
        w.open("chromosome", id="7", assembly="GRCh38", length=CHR7_LENGTH,
               promoter_pad=PROMOTER_PAD)
        write_vocabulary(w)

        for arm in ("p", "q"):
            if arm not in band_tree:
                continue
            arm_rows = [r for r in band_rows
                        if r[2].startswith(arm) and r[3] != "acen"]
            TELOMERE = 10000
            a_lo, a_hi = min(r[0] for r in arm_rows), max(r[1] for r in arm_rows)
            w.open("arm", id=f"7{arm}", start=a_lo, end=a_hi)

            if arm == "p":
                w.leaf("telomere", start=0, end=TELOMERE,
                       note=TN("telomere"))

            # One cursor for the whole arm. Every level below writes forward
            # from it, so a domain or region that overruns its parent's
            # boundary is written once and the next parent resumes after it.
            # Without this the overrun stretch appears twice.
            # The telomere hangs off the arm and skips every level below it,
            # so the levels below must not write over its bases: they would
            # then be described twice, once as telomere and once as an
            # untranscribed region. Start the arm's content after the one at
            # the near end, and stop it before the one at the far end.
            cur = a_lo + TELOMERE if arm == "p" else a_lo
            content_hi = a_hi - TELOMERE if arm == "q" else a_hi

            # The region and the subband are no longer levels. What sits
            # under the arm is an alternation: an area built around a
            # sequence that every cell transcribes, and an area holding
            # none of them. The first is where a reader is looking for
            # something; the second is the ground between. The subband was
            # the standard address, so an area that holds no housekeeping
            # gene carries the subbands it crosses in its name - the same
            # move that kept the band when the band level was dropped.
            arm_trs = [t for t in trs if a_lo <= t["start"] < a_hi]
            marks = [t for t in arm_trs if t.get("housekeeping")]

            def address(lo, hi):
                names = [r[2] for r in arm_rows if r[0] < hi and r[1] > lo]
                if not names:
                    return None
                return ("7" + names[0] if len(names) == 1
                        else "7%s\u20137%s" % (names[0], names[-1]))

            def open_ground(lo, hi):
                w.open("no_housekeeping_area", name="(%s)" % address(lo, hi),
                       start=lo, end=hi, length=hi - lo,
                       subbands=address(lo, hi),
                       note=TN("no_housekeeping_area"))
                inside = [g for g in unevidenced if lo <= g["start"] < hi]
                if inside:
                    w.open("unevidenced_transcription", count=len(inside),
                           bases=sum(g["end"] - g["start"] for g in inside),
                           note=TN("unevidenced_transcription"))
                    for g in inside:
                        w.leaf("sequence", name=g["name"], id=g["id"],
                               biotype=g["biotype"])
                    w.close("unevidenced_transcription")

            for t in sorted(marks, key=lambda x: x["start"]):
                hi = min(t["end"], content_hi)
                if hi <= cur:
                    continue
                lo = max(t["start"], cur)
                if lo > cur:
                    open_ground(cur, lo)
                    cur = emit_with_clusters(
                        w, cur, cur, lo,
                        [x for x in arm_trs if cur <= x["start"] < lo],
                        idxs, exon_lookup)
                    w.close("no_housekeeping_area")
                # A housekeeping area is exactly one transcribed area, so it
                # is written as that area and not as a wrapper holding a copy
                # of itself. The housekeeping members are named on it.
                cur = emit_span(w, cur, hi, [t], idxs, exon_lookup)
            if cur < content_hi:
                open_ground(cur, content_hi)
                cur = emit_with_clusters(
                    w, cur, cur, content_hi,
                    [x for x in arm_trs if x["start"] >= cur],
                    idxs, exon_lookup)
                w.close("no_housekeeping_area")

            if arm == "q":
                w.leaf("telomere", start=a_hi - TELOMERE, end=a_hi,
                       note=TN("telomere"))
            w.close("arm")

            if arm == "p":
                acen = [r for r in band_rows if r[3] == "acen"]
                if acen:
                    w.leaf("centromere", id="D7Z1",
                           start=min(r[0] for r in acen),
                           end=max(r[1] for r in acen),
                           note=TN("centromere"))

        w.open("annotations")
        w.leaf("annotation", type="enhancer_target_graph",
               text="An enhancer's link to the segment it serves is not "
                    "proximity, so no partition of the line captures it. It "
                    "belongs to a graph: nodes are enhancers and segments, "
                    "edges are 'this serves that'.")
        w.leaf("annotation", type="replication",
               text="Excluded as a level on purpose: a process, not "
                    "information, with no defining sequence and no sharp "
                    "position. What can be marked on a part is timing.")
        w.leaf("annotation", type="union_caveat",
               text="Every level below the subband is a union over all cell "
                    "types and all splice variants. No single cell realises "
                    "all of it. In one cell, on one strand, on one parental "
                    "copy, in a short window, the alternation is clean.")
        w.close("annotations")
        w.close("chromosome")

    size = os.path.getsize(args.out) / 1e6
    sys.stderr.write(f"wrote {args.out}  ({size:.1f} MB)\n")


if __name__ == "__main__":
    main()
