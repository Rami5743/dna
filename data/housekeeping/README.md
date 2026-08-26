# Housekeeping genes

`Housekeeping_GenesHuman.csv` — the human housekeeping list of HRT Atlas
v1.0 (Hounkpe et al., *Nucleic Acids Research* 49:D947, 2021), built by
mining 11,281 RNA-seq samples from 52 non-diseased human tissues and cell
types.  2,833 transcripts belonging to 2,176 genes.

Downloaded from the project's own repository, because the project website
refuses requests from this environment:

    https://raw.githubusercontent.com/Bidossessih/HRT_Atlas/master/www/Housekeeping_GenesHuman.csv

Semicolon-separated, columns `Ensembl;Gene.name;Refseq;CCDS.ID`.  The
Ensembl column holds transcript identifiers, not gene identifiers, so the
join to GENCODE is on `Gene.name`.

95 of the 2,176 genes sit on chromosome 7 — 34 on the short arm and 61 on
the long arm — covering 4.1 Mb, which is 2.6% of the chromosome.
