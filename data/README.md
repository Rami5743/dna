# data/

## hg38.cytoband.tsv

The band and subband coordinates of the human genome, GRCh38, at the
850-band resolution. 862 rows, 44 of them chromosome 7.

**Where it came from.** It is UCSC's `cytoBand` table, obtained here as the
copy bundled in the `bioframe` package on PyPI, because UCSC itself was
unreachable from the machine that assembled this. It was checked against a
second, independent copy — the band data shipped with `ideogram.js` on npm,
which comes from NCBI — and all 44 chromosome 7 subbands agree to the base.

**Why it is committed rather than downloaded.** It is 30 KB, it has not
changed since GRCh38 was released in 2013, and every reader of this
repository would otherwise have to fetch it. It also removes one of the two
downloads the generator used to require; only the annotation is left.

**What the numbers are worth.** 97% of the boundaries in this file are exact
multiples of 100,000. They are a mapping of a stained image onto the
sequence, rounded, not a measurement. The identity of a band is standardised
and stable; the coordinate is a fixed convention with a precision of about
100 kb. Both statements are true at once.
