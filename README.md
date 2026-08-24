# Full chromosome 7 at exonic-region resolution

## Why this is a script and not a file

My sandbox can reach pypi and npm and nothing else. GENCODE, Ensembl, UCSC
and NCBI are all blocked — I checked all four before writing this. So I have
no source for the coordinates of chromosome 7's ~40,000 exons.

I could have emitted a 20 MB file with 40,000 invented coordinates. It would
look exactly like the real thing and be worth nothing, and you would have no
way to tell from looking at it. The logic is the part that took the
conversation to work out; the data is two downloads on your machine.

## Run it

```bash
# 1. annotation (~50 MB compressed) - the one download that is still needed
curl -O https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/gencode.v48.annotation.gtf.gz

# 2. build. The band table is in data/ and does not need downloading.
python3 src/build_chr7.py \
    --gtf gencode.v48.annotation.gtf.gz \
    --out chr7_full.xml
```

Only chromosome 7 is read, so the annotation can be cut down first and the
output is identical:

```bash
zcat gencode.v48.annotation.gtf.gz | awk -F'\t' '$1=="chr7"' | gzip > chr7.gtf.gz
```

That turns 50 MB into about 4 MB, which matters if the file has to be moved
between machines.

Two minutes, no dependencies beyond the standard library. Expect roughly
20–40 MB out. If the GENCODE version number has moved on, check the
`latest_release` directory listing.

## Optional inputs

Each adds a layer and each is skipped cleanly if you leave it out.

| Flag | What it adds | Where to get it |
|---|---|---|
| `--tads` | The fold-domain level, between subband and transcribed region | A TAD/domain BED. Take constitutive boundaries only, per the discussion — the coarse ones are stable across cell types, the inner ones are not |
| `--anchors` | Anchor counts on every part | CTCF ChIP-seq peaks, ENCODE |
| `--enhancers` | Enhancer counts on every part | ENCODE cCREs, enhancer-like rows |
| `--conserved` | The "conserved, no job identified" category | phastCons or GERP constrained elements |
| `--repeats` | Mobile-element fractions per part | UCSC `rmsk.txt.gz`, or the RepeatMasker `.out` |

`--flat-content` leaves introns and untranscribed regions as leaves described
by counts, instead of splitting them into blocks by relevance. Far fewer
nodes — on the synthetic demo, 8.3 MB becomes 1.3 MB — and no answer to the
question of *where* inside the intron.

`--inline-type-notes` repeats each type-level note on every node of its kind,
as the script did before those notes moved into `<vocabulary>`. Same
information, about a third larger file.

Without `--repeats` the output says so explicitly rather than staying silent
about what half the bases are.

Without `--tads` the fold level is simply absent and transcribed regions
attach directly to the subband. This is the honest default: TAD calls vary
by dataset and by cell type, and it is better to have no level than a level
you cannot reproduce.

## What the script implements

The three rules, exactly as agreed:

1. **Union.** Overlapping entities are unioned and split into connected
   components. Nothing has to win. Implemented in `merge()`, which is
   monotone — it only ever joins, never splits, so it cannot manufacture
   small fragments.
2. **First-base assignment.** A child crossing a parent boundary goes to
   the container holding its first base. A convention, not a discovery.
3. **Non-covering groupings hang off.** Clusters appear only where one
   exists. Elsewhere transcribed regions attach to the parent directly.

Threshold: every gene biotype except the broken copies listed in
`DROP_BIOTYPES`, each padded 1000 bases upstream to fold in its start site.
Enhancers and silencers are deliberately not merged in — that was the
choice that would have collapsed 500 regions into a handful of blobs.

Exonic regions are leaves. Their contents are described — which exons of
which segments, whether translated in full, in part or not at all, and any
control sitting inside them — but they are not subdivided.

## Two places the output is weaker than the rest

**Cluster detection** falls back on a name-prefix heuristic, because the
real criteria — shared origin, sequence similarity, shared control — need
alignment data the script does not load. It finds HOXA, TRB and the histone
runs, and misses subtler cases. A miss produces no cluster node, which is
the intended behaviour of a partial level, so nothing breaks.

**`overlap_shape`** on each transcribed region classifies the overlap into
the shapes we worked through — head-to-head, nested, full antisense,
partial same-strand, tail. The head-to-head test uses a 5 kb window between
the two 5' ends, which is a threshold I picked, not one from the literature.

## The caveat that rides on the whole file

Every level below the subband is a union over all cell types and all splice
variants. No single cell realises all of it. Roughly a third of the exonic
bases in the output are exon in some variant and intron in others.

In one cell, on one strand, on one parental copy, in a short window, the
alternation is clean. That object is not what this file describes.

---

## The browser

`src/build_browser.py` turns a hierarchy XML into one self-contained HTML
page. Hebrew, right to left: the tree on the right with collapse arrows and
indentation, the description on the left, split into what this KIND of
object is and what THIS object is.

```bash
python3 src/build_browser.py --xml examples/chr7_hierarchy_handwritten.xml \
                             --out examples/chr7_browser.html
```

Open the result by double-clicking it. No server, no network, no
dependencies - and no Python needed to read one, which is why the built
pages are committed rather than left to be generated:

| file | what it is |
|---|---|
| `examples/chr7_browser.html` | chromosome 7 from the hand-written sample. Real landmarks, coordinates marked as estimates where they are estimates |
| `examples/DEMO_synthetic_browser_NOT_real_data.html` | the whole chromosome at full depth — down through introns to the blocks inside them, 27,844 nodes. **The coordinates in it are random.** It carries a red strip saying so |

The second is a 32 MB page, which sounds alarming and measures fine: 2.1 s to
the first row, 64 MB of heap, 133 ms to search all 27,844 nodes, and every
expand and keystroke under 10 ms. Rows are built only when their parent is
opened, so the size lands on the JSON parse and not on the render. It packs
to 1.3 MB in git.

`--subtree ID` builds a page from one node and everything under it, with the
ancestors above for context. It is not needed at this scale - band 7p22 comes
out at 4 MB and loads in 250 ms - but it is the lever to reach for when real
chromosome 7 turns out to be one or two orders of magnitude larger than this.

Regenerate both whenever the generator, the labels or the template change -
a stale committed page is worse than none. It reads either dialect — the hand-written sample and the
generator's output — and stops at exonic-region resolution, as the XML does.

Every row is an interval of bases. Tags that describe an interval rather
than being one - `<functional>`, `<element>`, `<contains>`,
`<constituent_segments>`, `<splice_sites>`, `<boundary_note>`, the
annotations - are shown in the left panel and never as rows. Which tag is
which is declared by the file itself, in `<vocabulary>`; the built-in lists
are only a fallback for files written before that block existed.

Hebrew text comes from three places: `src/labels_he.py` (type names and the
explanation of each type), the file's own `<vocabulary>`, and
`src/notes_he.py` (prose written into a particular file). Anything with no
Hebrew is shown as written, marked untranslated, and listed on stderr at
build time.

## Repository layout

```
CLAUDE.md                     goal, decisions, open items — read first
README.md                     this file: how to run the generator
docs/conversation-summary.md  how each decision was reached, and the
                              alternatives that were tried and rejected
docs/glossary.md              XML tag / English / Hebrew term mapping
src/build_chr7.py             the generator
src/build_browser.py          XML -> one self-contained Hebrew HTML page
src/browser_template.html     that page: markup, style, behaviour
src/labels_he.py              Hebrew name and explanation per node type
src/notes_he.py               Hebrew for prose written into a file
tests/make_synthetic_data.py  fake inputs, so the pipeline runs offline
tests/test_structure.py       structural assertions; every one of them
                              caught a real bug during development
examples/                     a hand-written sample of the target shape,
                              generated output from synthetic inputs, and
                              chr7_browser.html built from the sample
```

## Test without downloading anything

```bash
python3 tests/make_synthetic_data.py --out testdata/
python3 src/build_chr7.py \
    --gtf testdata/test.gtf.gz --cytoband testdata/cytoBand.txt.gz \
    --tads testdata/tads.bed --enhancers testdata/enh.bed \
    --anchors testdata/anc.bed --repeats testdata/rmsk.out \
    --conserved testdata/cons.bed --out /tmp/out.xml
python3 tests/test_structure.py /tmp/out.xml
```

The synthetic coordinates mean nothing. This exercises code paths, not
biology. Run the same structural test against real output — it should pass
there too.
