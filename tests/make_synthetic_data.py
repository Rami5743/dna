#!/usr/bin/env python3
"""
make_synthetic_data.py
======================
Generates fake GENCODE-shaped inputs so build_chr7.py can be exercised
without reaching any annotation database. Useful in a sandbox, in CI, or
before committing to a 50 MB download.

    python3 tests/make_synthetic_data.py --out testdata/
    python3 src/build_chr7.py \
        --gtf testdata/test.gtf.gz --cytoband testdata/cytoBand.txt.gz \
        --tads testdata/tads.bed --enhancers testdata/enh.bed \
        --anchors testdata/anc.bed --repeats testdata/rmsk.out \
        --conserved testdata/cons.bed --out /tmp/out.xml

THE COORDINATES MEAN NOTHING. This exercises code paths, not biology.

Two properties are deliberately faithful, because getting them wrong hid
real bugs during development:

  - exons tile out to BOTH segment boundaries, so the first exon touches the
    start point. Anything else is impossible in real annotation, and when
    the generator got this wrong a minus-strand segment appeared to begin
    with an intron.
  - band names follow the real scheme, so the centromere-outward numbering
    (numbers running opposite to coordinates on the p arm) is exercised.

Overlapping segments are injected at a controllable rate so the multi-segment
path, the overlap-shape classifier and the union rule all get hit.
"""

import argparse
import gzip
import os
import random

# The real chromosome 7 subbands, GRCh38, all 44 of them. Only this table
# is real; every gene, domain and track below is generated. It used to be
# a truncated hand-typed list with a 34 Mb hole in the long arm, which
# meant the structural check "a region is tiled by its children" could
# never pass on synthetic output and so was never run.
BANDS = [
    ("p22.3", 0, 2800000, "gneg"),
    ("p22.2", 2800000, 4500000, "gpos25"),
    ("p22.1", 4500000, 7200000, "gneg"),
    ("p21.3", 7200000, 13700000, "gpos100"),
    ("p21.2", 13700000, 16500000, "gneg"),
    ("p21.1", 16500000, 20900000, "gpos100"),
    ("p15.3", 20900000, 25500000, "gneg"),
    ("p15.2", 25500000, 27900000, "gpos50"),
    ("p15.1", 27900000, 28800000, "gneg"),
    ("p14.3", 28800000, 34900000, "gpos75"),
    ("p14.2", 34900000, 37100000, "gneg"),
    ("p14.1", 37100000, 43300000, "gpos75"),
    ("p13", 43300000, 45400000, "gneg"),
    ("p12.3", 45400000, 49000000, "gpos75"),
    ("p12.2", 49000000, 50500000, "gneg"),
    ("p12.1", 50500000, 53900000, "gpos75"),
    ("p11.2", 53900000, 58100000, "gneg"),
    ("p11.1", 58100000, 60100000, "acen"),
    ("q11.1", 60100000, 62100000, "acen"),
    ("q11.21", 62100000, 67500000, "gneg"),
    ("q11.22", 67500000, 72700000, "gpos50"),
    ("q11.23", 72700000, 77900000, "gneg"),
    ("q21.11", 77900000, 86700000, "gpos100"),
    ("q21.12", 86700000, 88500000, "gneg"),
    ("q21.13", 88500000, 91500000, "gpos75"),
    ("q21.2", 91500000, 93300000, "gneg"),
    ("q21.3", 93300000, 98400000, "gpos75"),
    ("q22.1", 98400000, 104200000, "gneg"),
    ("q22.2", 104200000, 104900000, "gpos50"),
    ("q22.3", 104900000, 107800000, "gneg"),
    ("q31.1", 107800000, 115000000, "gpos75"),
    ("q31.2", 115000000, 117700000, "gneg"),
    ("q31.31", 117700000, 121400000, "gpos75"),
    ("q31.32", 121400000, 124100000, "gneg"),
    ("q31.33", 124100000, 127500000, "gpos75"),
    ("q32.1", 127500000, 129600000, "gneg"),
    ("q32.2", 129600000, 130800000, "gpos25"),
    ("q32.3", 130800000, 132900000, "gneg"),
    ("q33", 132900000, 138500000, "gpos50"),
    ("q34", 138500000, 143400000, "gneg"),
    ("q35", 143400000, 148200000, "gpos75"),
    ("q36.1", 148200000, 152800000, "gneg"),
    ("q36.2", 152800000, 155200000, "gpos25"),
    ("q36.3", 155200000, 159345973, "gneg"),
]

BIOTYPES = ["protein_coding"] * 3 + ["lncRNA", "processed_pseudogene", "snoRNA"]


def emit_gene(lines, gid, name, biotype, strand, start, end, n_exons, rng):
    lines.append(
        f"chr7\tSYNTH\tgene\t{start + 1}\t{end}\t.\t{strand}\t.\t"
        f'gene_id "{gid}"; gene_type "{biotype}"; gene_name "{name}";'
    )
    # tile exons across the span, touching both boundaries
    if n_exons == 1:
        exons = [(start, end)]
    else:
        cuts = sorted(rng.sample(range(start + 300, end - 300),
                                 2 * (n_exons - 1)))
        exons = []
        pts = [start] + cuts + [end]
        for i in range(n_exons):
            a, b = pts[2 * i], pts[2 * i + 1]
            if i == 0:
                b = min(b, a + rng.randint(120, 500))
            elif i == n_exons - 1:
                a, b = max(a, end - rng.randint(200, 3000)), end
            else:
                b = min(b, a + rng.randint(120, 400))
            if b > a:
                exons.append((a, b))
        exons = sorted(set(exons))
        if exons[0][0] != start:
            exons[0] = (start, exons[0][1])
        if exons[-1][1] != end:
            exons[-1] = (exons[-1][0], end)

    for i, (a, b) in enumerate(exons):
        lines.append(
            f"chr7\tSYNTH\texon\t{a + 1}\t{b}\t.\t{strand}\t.\t"
            f'gene_id "{gid}"; gene_type "{biotype}"; gene_name "{name}";'
        )
        # translated stretch skips the first and last exon, as in real data
        if biotype == "protein_coding" and 0 < i < len(exons) - 1:
            lines.append(
                f"chr7\tSYNTH\tCDS\t{a + 1}\t{b}\t.\t{strand}\t0\t"
                f'gene_id "{gid}"; gene_type "{biotype}"; gene_name "{name}";'
            )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="testdata")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--overlap-rate", type=float, default=0.12,
                    help="fraction of segments given an overlapping partner")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    os.makedirs(args.out, exist_ok=True)
    p = lambda f: os.path.join(args.out, f)

    with gzip.open(p("cytoBand.txt.gz"), "wt") as fh:
        for name, s, e, stain in BANDS:
            fh.write(f"chr7\t{s}\t{e}\t{name}\t{stain}\n")

    lines, n = [], 0
    pos = 200_000
    while pos < 58_000_000:
        n += 1
        length = rng.choice([3000, 20000, 80000, 200000])
        strand = rng.choice("+-")
        bt = rng.choice(BIOTYPES)
        emit_gene(lines, f"G{n:05d}", f"GEN{n}", bt, strand,
                  pos, pos + length, rng.randint(2, 12), rng)
        if rng.random() < args.overlap_rate:
            n += 1
            # opposite strand, overlapping: exercises the union rule and the
            # overlap-shape classifier
            emit_gene(lines, f"G{n:05d}", f"GEN{n}", "lncRNA",
                      "-" if strand == "+" else "+",
                      pos + length // 3, pos + length + 2000, 3, rng)
        pos += length + rng.randint(20_000, 300_000)

    # a cluster, to exercise the partial level
    for i in range(1, 14):
        emit_gene(lines, f"H{i:03d}", f"HOXA{i}", "protein_coding", "+",
                  26_300_000 + i * 8000, 26_300_000 + i * 8000 + 3000, 2, rng)

    with gzip.open(p("test.gtf.gz"), "wt") as fh:
        fh.write("\n".join(lines) + "\n")

    def bed(path, count, span, label):
        with open(path, "w") as fh:
            for i in range(count):
                s = rng.randint(0, 58_000_000)
                fh.write(f"chr7\t{s}\t{s + span}\t{label}{i}\n")

    bed(p("enh.bed"), 4000, 400, "E")
    bed(p("anc.bed"), 2500, 50, "A")
    bed(p("cons.bed"), 6000, 200, "C")

    # contiguous fold domains, so any gap in the output is a code bug
    with open(p("tads.bed"), "w") as fh:
        s = 0
        while s < 58_000_000:
            e = min(58_100_000, s + rng.randint(300_000, 1_200_000))
            fh.write(f"chr7\t{s}\t{e}\tTAD\n")
            s = e

    with open(p("rmsk.out"), "w") as fh:
        fh.write("SW\n\n")
        for i in range(60_000):
            s = rng.randint(0, 58_000_000)
            L = rng.choice([300, 300, 300, 1200, 6000])
            fam = rng.choice(["SINE/Alu", "LINE/L1", "LTR/ERV", "DNA/hAT"])
            fh.write(f"100 1.0 0.0 0.0 chr7 {s+1} {s+L} 0 + REP {fam} 1 {L} 0 {i}\n")

    print(f"wrote synthetic inputs to {args.out}/")


if __name__ == "__main__":
    main()
