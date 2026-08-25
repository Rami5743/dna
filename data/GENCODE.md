# GENCODE v50 annotation, whole genome

Split into 60 MB parts because GitHub refuses any single file over 100 MB,
and Git LFS was not an option: the machine that consumes this cannot install
git-lfs and would receive pointer files instead of data.

Reassemble:

    cat data/gencode.v50.annotation.gtf.gz.part* > gencode.v50.annotation.gtf.gz
    sha256sum -c data/gencode.v50.annotation.gtf.gz.sha256

Only chromosome 7 is ever read from it. The whole genome is kept so the file
does not have to be downloaded again.
