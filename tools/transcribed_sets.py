#!/usr/bin/env python3
"""Which transcribed sequences count as relevant, and does the choice matter.

The rule we set was that a transcribed sequence is relevant if there is
evidence it does something: either it has a known function, or it is known
to do something — it is held stable across species, or removing it causes
trouble.  The generator as it stands implements only a crude version of
that: it drops pseudogenes and keeps everything else, so the 1,654 lncRNA
genes of chromosome 7 are all in, with no evidence test at all.

This script measures the alternatives.  It also runs the control that
decides whether the conservation half of the rule can be implemented from
the phastCons track — and finds that it cannot, because a processed
pseudogene is a fresh copy of a real messenger RNA and therefore scores as
conserved for a reason that has nothing to do with it having a function.
"""

import argparse
import bisect
import glob
import gzip
import importlib.util
import os
import re
import statistics
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "lad_partition", os.path.join(HERE, "lad_partition.py"))
lp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lp)

GENE_RE = re.compile(
    r'gene_id "([^"]+)".*?gene_type "([^"]+)".*?gene_name "([^"]+)"')
GID_RE = re.compile(r'gene_id "([^"]+)"')
CLONE_RE = re.compile(
    r'^(A[BCFLP]\d{6}|Z\d{5}|AL\d+|BX\d+|CT\d+|CU\d+|FP\d+|LL\d+|U\d{5})\.\d+$')

DROP = {"processed_pseudogene", "unprocessed_pseudogene",
        "transcribed_processed_pseudogene", "transcribed_unprocessed_pseudogene",
        "transcribed_unitary_pseudogene", "unitary_pseudogene",
        "polymorphic_pseudogene", "rRNA_pseudogene", "IG_pseudogene",
        "IG_C_pseudogene", "IG_J_pseudogene", "IG_V_pseudogene",
        "TR_J_pseudogene", "TR_V_pseudogene", "pseudogene"}
CODING = {"protein_coding", "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_V_gene",
          "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene"}
NAMED_RNA = {"snoRNA", "miRNA", "scaRNA", "snRNA", "misc_RNA", "sRNA", "rRNA",
             "Mt_tRNA", "Mt_rRNA", "ribozyme", "vault_RNA", "scRNA"}
PROMOTER_PAD = 1000


def named_lncrna(name):
    """A lncRNA whose name is a name and not a catalogue entry.  An Ensembl
    identifier, a clone address, a LINC number and a name borrowed from the
    neighbour it sits opposite all say the same thing: nobody has
    characterised this one."""
    return not (name.startswith("ENSG") or CLONE_RE.match(name)
                or name.startswith("LINC")
                or re.search(r"-(AS|DT|OT|IT)\d*$", name))


TIERS = [
    ("A  build as it stands: all but pseudogenes",
     lambda t, n: t not in DROP),
    ("B  protein-coding only",
     lambda t, n: t == "protein_coding"),
    ("C  coding + RNA with a named job",
     lambda t, n: t in CODING or t in NAMED_RNA),
    ("D  C + lncRNA that carries a real symbol",
     lambda t, n: t in CODING or t in NAMED_RNA
     or (t == "lncRNA" and named_lncrna(n))),
]


def merge(ivs):
    ivs = sorted(ivs)
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def read_genes(gene_gtf, exon_gtf=None):
    genes = {}
    for line in open(gene_gtf):
        f = line.split("\t")
        m = GENE_RE.search(f[8])
        genes[m.group(1)] = {"type": m.group(2), "name": m.group(3),
                             "span": (int(f[3]) - 1, int(f[4])), "ex": []}
    if exon_gtf:
        for line in open(exon_gtf):
            f = line.split("\t")
            gid = GID_RE.search(f[8]).group(1)
            if gid in genes:
                genes[gid]["ex"].append((int(f[3]) - 1, int(f[4])))
    return genes


def conservation_control(genes, cons_path):
    cons = []
    with gzip.open(cons_path, "rt") as fh:
        for line in fh:
            f = line.split()
            cons.append((int(f[1]), int(f[2])))
    cons = merge(cons)
    starts = [x for x, _ in cons]

    def covered(ivs):
        tot = 0
        for s, e in ivs:
            i = max(0, bisect.bisect_right(starts, s) - 1)
            while i < len(cons) and cons[i][0] < e:
                tot += max(0, min(e, cons[i][1]) - max(s, cons[i][0]))
                i += 1
        return tot

    agg = defaultdict(list)
    for g in genes.values():
        ex = merge(g["ex"])
        n = sum(e - s for s, e in ex)
        if n:
            agg[g["type"]].append((covered(ex) / n, n))
    print("conserved elements: {} covering {:.2f}% of the chromosome"
          .format(len(cons), sum(e - s for s, e in cons) / 159345973 * 100))
    print("  {:<38}{:>7}{:>13}{:>13}{:>11}".format(
        "biotype", "genes", "any overlap", "median share", "exonic Mb"))
    for bt, v in sorted(agg.items(), key=lambda kv: -sum(x[1] for x in kv[1])):
        fr = [x[0] for x in v]
        print("  {:<38}{:>7}{:>12.1f}%{:>12.1f}%{:>10.2f}".format(
            bt, len(v), sum(1 for x in fr if x > 0) / len(fr) * 100,
            statistics.median(fr) * 100, sum(x[1] for x in v) / 1e6))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene-gtf", required=True,
                    help="chr7 gene rows of the GENCODE annotation")
    ap.add_argument("--exon-gtf", help="chr7 exon rows, for the control")
    ap.add_argument("--conserved", default="data/conserved.100way.chr7.bed.gz")
    ap.add_argument("--control", action="store_true")
    args = ap.parse_args()

    genes = read_genes(args.gene_gtf, args.exon_gtf if args.control else None)

    if args.control:
        conservation_control(genes, args.conserved)
        print()

    per = [lp.read_lads(p, "all")
           for p in sorted(glob.glob(os.path.join(lp.LAD_DIR, "*_LADs.bed.gz")))]
    runs = lp.merge_runs(lp.sharing_profile(per))
    lo, hi = runs[0][0], runs[-1][1]
    blocks = lp.merge_runs(lp.classify(runs, len(per), False))

    print("{:<44}{:>7}{:>11}{:>10}{:>15}{:>8}".format(
        "transcribed set", "genes", "coverage", "of chr7",
        "boundaries in", "ratio"))
    for label, keep in TIERS:
        sel = [g for g in genes.values() if keep(g["type"], g["name"])]
        ivs = merge((max(0, g["span"][0] - PROMOTER_PAD),
                     g["span"][1] + PROMOTER_PAD) for g in sel)
        nb, nbd, frac, chance, ratio = lp.score(blocks, ivs, lo, hi)
        print("{:<44}{:>7}{:>8.1f} Mb{:>9.1f}%{:>14.1f}%{:>8.2f}".format(
            label, len(sel), sum(e - s for s, e in ivs) / 1e6,
            chance * 100, frac * 100, ratio))


if __name__ == "__main__":
    main()
