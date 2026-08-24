# CLAUDE.md

## The goal

An interactive DNA browser for people with little or no background in
biology. It should present the human genome the way a file browser presents
a disk: a hierarchy you can open and close, where you always know roughly
what you are looking at and roughly how big it is.

The constraint that makes this hard, and that must not be relaxed: the
hierarchy has to stay **anchored to the actual sequence**. Every node is a
real interval of real base pairs. No node is a category invented for
tidiness.

Working scope is chromosome 7, short arm first. The structure generalises.

## Why the file-browser analogy only half works

A disk works as a browser because of three properties the genome does not
have:

1. **Explicit metadata.** A filesystem stores name, type, size, folder. The
   genome sequence stores none of that; every annotation is inferred.
2. **Exclusive containment.** Every byte belongs to exactly one file, every
   file to exactly one folder. Genomic entities overlap constantly, in
   several different ways.
3. **Deliberate boundaries.** Someone chose where each file ends. Genomic
   boundaries accreted; many are fuzzy, and some are choices of threshold
   rather than facts.

The genome is closer to a disk whose file table was erased, written to for a
billion years by processes that did not coordinate, and about half of whose
content is dead copies of old backups.

So the design work was: find the parts of the analogy that survive, and be
explicit about the parts that do not.

## The three rules the whole design rests on

These were arrived at after several failed attempts at a single clean tree.
They are what make the hierarchy well defined.

1. **Union.** Wherever entities overlap, take the union and split into
   connected components. Nothing has to "win". This is what makes the
   partition exclusive without any arbitrary tie-break.
2. **First-base assignment.** A child that crosses a parent's boundary is
   assigned by the position of its first base. This is a convention, not a
   discovery, and it is applied consistently.
3. **Non-covering groupings hang off the tree.** A grouping that is real but
   only covers part of the genome (clusters, enhancer-target links,
   mobile-element density) becomes an annotation, not a level.

## The hierarchy

```
chromosome
  arm
    region                    numbering tier only, no content
      subband                 the address, at the 850-band resolution
          [tad]               fold domain; only if a TAD track is supplied
            [cluster]         partial level; only where a cluster exists
              transcribed_region | segment
                exon | intron | start_site
                exonic_region | non_exonic_region     (only when ambiguous)
                  [enhancer | anchor | conserved_unassigned]
                  [control_region]              more than one kind, overlapping
                  [no_function_region]          the rest
              untranscribed_region
                  [same relevance split]
```

**The band level was removed.** It was a name, not a level. Two measurements
decided it. First, seven of chromosome 7's eighteen bands hold exactly one
subband, so the pair was one interval written twice — a row that opens to
reveal a copy of itself. Second, the band we were deriving by truncating the
subband name at the dot is not the band of the standard: the real 400-band
table keeps two-level names near the centromere (`7p11.2`, `7q11.2`), so our
band tier matched neither the data nor the convention. The band name is kept
as an attribute of the subband, so nothing is lost but the row.

The standard's resolution levels — 400, 550, 850, 1200 bands — were checked
and nest perfectly: every boundary of a coarser level is a boundary of every
finer one. So a coarser tier can be reinstated from the table at any time,
correctly, if it is ever wanted. It should not be derived by truncating a
name.

The bracketed level under an intron and an untranscribed region is the
**relevance split**. Those two used to be leaves: the file said "18
enhancers, 5 anchors" and stopped, which is a count and not a place, so a
reader who wants to know *where* inside the intron had nowhere to go. Where
the tracks give coordinates the stretch is now tiled by blocks — each block
that has a job named and typed by what it is, each stretch with none a
`no_function_region`. Overlapping annotations are unioned, per rule 1; a
block that is exactly one kind is called that kind, and only a block holding
more than one kind is a `control_region`.

An annotation that runs past the end of the stretch is clipped to it and
says so. The first-base rule cannot help here: it assigns a child to one
container out of several, and letting a block overrun would break the tiling
of the intron by its own children.

Without the tracks there are no coordinates to split on, and the stretch
stays a leaf described by counts. `--flat-content` forces that everywhere.

Naming rule that runs through the output: **if a block is exactly one thing,
call it that thing.** A transcribed region holding one segment is a
`segment`. A block that is exactly one exon with nothing else in it is an
`exon`. The vaguer names appear only where the block genuinely is not a
single named entity — which turns out to be a small minority.

## What is already built

`src/build_chr7.py` — generates the full XML from GENCODE plus the UCSC
cytoband table, at exonic-region resolution. Runs in about two minutes, no
dependencies beyond the standard library, output roughly 15–30 MB. Tested on
synthetic data through both the minimal and full-track paths.

`src/build_browser.py` — turns any such XML into one self-contained HTML
page: Hebrew, right-to-left, tree on the right, description on the left. No
server, no network, no dependencies. `src/labels_he.py` holds the Hebrew
names and the explanation of every node type; `src/notes_he.py` holds the
Hebrew for prose written into a file; `src/browser_template.html` is the
page itself. Run it:

```bash
python3 src/build_browser.py --xml examples/chr7_hierarchy_handwritten.xml \
                             --out examples/chr7_browser.html
```

**The `<vocabulary>` block.** The XML now opens with a block that declares,
for every tag it uses, whether the tag is a *level* — an interval of bases,
a node in the tree — or a *description* — a property of the interval that
contains it. `<functional>`, `<element>`, `<contains>`,
`<constituent_segments>`, `<splice_sites>`, `<boundary_note>` and the
annotations are descriptions. They have no coordinates and they must never
be drawn as nodes: doing so breaks the one guarantee the tree gives, that
every row is a real stretch of bases and that siblings tile their parent
exactly once. The distinction was previously implicit and every reader had
to re-derive it; it is now stated in the file.

The same block carries each type's Hebrew name and explanation, and the
type-level notes. Those notes used to be repeated on every node of a kind,
which is the definition of a fact about the type rather than about the
object — stating them once cut the synthetic output by a third.
`--inline-type-notes` restores the old behaviour byte for byte.

## What is not built

The single-cell view — the distinction between the union and any actual
cell is described in the panel but not yet selectable. The enhancer-target
graph has no view at all; it is a graph, and the browser draws a tree.

## Known open items

- `boundary_note` used to render as an empty-looking line, because it was
  read as a node when it is a description of the subband. Fixed by the
  vocabulary block rather than by giving it coordinates: giving it a range
  would have made it look like an interval, which is exactly what it is not.
- Cluster detection uses a gene-name-prefix heuristic. It finds the textbook
  clusters and misses subtler ones. A miss produces no cluster node, which
  is the intended behaviour of a partial level, so nothing breaks.
- `overlap_shape` reports the shape of the meeting but not its depth. A
  shallow tail overlap of a few hundred bases and a deep one spanning
  several exons get the same label. Adding `overlap_bases` was discussed and
  not done.
- The enhancer-to-segment relation is a graph, not an interval containment,
  so no partition of the axis captures it. It is currently only noted in the
  annotations block, and the browser shows that note and nothing more.

- The relevance split multiplies the node count by roughly eight — on the
  synthetic demo, 3,400 nodes became 27,800, and the XML went from 1.5 MB to
  8.3 MB. Most of that is `conserved_unassigned`, which is the largest
  functional category and the one made of the most separate pieces. Real
  chromosome 7 will be worse. `--flat-content` and the browser's `--subtree`
  are the two ways out, and neither is a real answer.

- The browser embeds the whole file as JSON in the page. Measured on the
  synthetic demo at full depth — 27,844 nodes, a 32 MB page — it is 2.1 s to
  the first row, 64 MB of heap, 133 ms to search every node, and under 10 ms
  for any expand or keystroke. Rows are built only when their parent opens,
  so the cost is the parse and not the render, and it is paid once.

  This is comfortable and it is not headroom. Real chromosome 7 is one to two
  orders of magnitude larger, and a 300 MB page will not parse. Before that
  point the page has to load its data instead of carrying it — which on
  file:// means a bundled loader, not fetch, because the browser blocks
  cross-origin reads from a local file.

- `notes_he.py` covers every note in the sample file and every note the
  generator writes. Prose from any other source is shown in the language it
  was written in, marked as untranslated, and the build prints what it could
  not translate. It is never silently dropped and never guessed at.

## Working notes for whoever picks this up

**Do not fabricate coordinates.** If an annotation source is unreachable,
say so and stop. A file of 40,000 invented exon positions looks exactly like
the real thing and is worth nothing. This came up already; the answer was to
ship the generator instead of a fake file.

**Distinguish the union from any actual cell.** Everything below the subband
is a union over all cell types and all splice variants. No single cell
realises all of it. Roughly a third of exonic bases are exon in some variant
and intron in others. In one cell, on one strand, on one parental copy, in a
short time window, the alternation is clean — but that object is not what
the file describes. If the browser ever offers a "single cell" view, this is
the distinction it turns on.

**Built pages are committed.** Whoever reads this may have no Python. The
HTML in `examples/` is therefore part of the repository, not a build
artifact, and it has to be rebuilt and committed in the same change as any
edit to the generator, the labels, the notes or the template. A page that
disagrees with the code that made it is worse than no page.

**Sanity checks catch real bugs.** Several errors here were found by
checking that children tile their parent exactly once, and that a segment's
first exon touches its start point. Keep those checks.

See `docs/conversation-summary.md` for how each decision was reached and
which alternatives were rejected, and `docs/glossary.md` for the
English/Hebrew term mapping used throughout.
