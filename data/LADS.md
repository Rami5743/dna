# data/lad.chr7.hg38.bed.gz

Lamina-associated domains on chromosome 7: the stretches of DNA that sit
pressed against the protein mesh lining the inside of the nucleus. 71 of
them, covering 41.3% of the chromosome, mean length 928 kb.

**Where it came from.** UCSC's `laminB1Lads` table, which is the DamID map
of Guelen et al. 2008 measured in human Tig3 fibroblasts. That table exists
only for hg19, so it was converted to hg38 with pyliftover and the UCSC
hg19-to-hg38 chain file.

**The conversion was checked rather than assumed.** All 71 intervals
survived, the median change in length was 0 bases, the largest was 94,625,
and no two neighbouring intervals came out overlapping. A conversion that
silently drops rows is the failure mode here, and this one dropped none.

**What it is good for, and what it is not.** Alternating LAD and inter-LAD
gives 143 blocks that tile the chromosome exactly once by construction -
every base is either against the lamina or not - with a median block of
554 kb. 1,125 of the 1,206 transcribed regions (93.3%) sit wholly inside a
single block; 81 are cut, and 64 of those are cut in two.

It is measured in ONE cell type, so it is a LAD map and not a constitutive
one. Whether a stretch lies against the lamina changes as a cell
differentiates - that is much of what differentiation is. A cell-type
independent version needs the twelve-cell-type atlas, which is not in this
repository. This file demonstrates that the shape works. It does not claim
to be the partition we want.
