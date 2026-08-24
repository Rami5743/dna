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

# real chr7 band names and roughly real extents (GRCh38), truncated
BANDS = [
    ("p22.3", 0, 2900000, "gneg"),
    ("p22.2", 2900000, 5100000, "gpos25"),
    ("p22.1", 5100000, 7300000, "gneg"),
    ("p21.3", 7300000, 13800000, "gpos75"),
    ("p21.2", 13800000, 16500000, "gneg"),
    ("p21.1", 16500000, 20900000, "gpos75"),
    ("p15.3", 20900000, 25500000, "gneg"),
    ("p15.2", 25500000, 27600000, "gpos25"),
    ("p15.1", 27600000, 28800000, "gneg"),
    ("p14.3", 28800000, 35800000, "gpos75"),
    ("p14.1", 35800000, 43300000, "gneg"),
    ("p13", 43300000, 45100000, "gpos25"),
    ("p12.3", 45100000, 47300000, "gneg"),
    ("p12.1", 47300000, 50500000, "gpos75"),
    ("p11.2", 50500000, 58100000, "gneg"),
    ("p11.1", 58100000, 60100000, "acen"),
    ("q11.1", 60100000, 62100000, "acen"),
    ("q11.21", 62100000, 67500000, "gneg"),
    ("q11.22", 67500000, 72700000, "gpos50"),
    ("q31.2", 116000000, 121000000, "gneg"),
    ("q36.3", 155000000, 159345973, "gneg"),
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
