# Conversation summary

A record of what was worked out, in the order it was worked out, including
the attempts that failed and why. The failures matter: several of them are
the reason the final design looks the way it does.

---

## Part 1 — The failed attempts at a single tree

The starting request was a tree description of a human chromosome:
chromosome → regions → subregions → and so on. Four attempts were made and
each broke in a different, informative way.

**Attempt 1: the textbook tree.** Chromosome → arms → bands → genes →
exons/introns. Broke because bands are not boundaries of anything. They were
drawn from a stained image decades before sequencing, and a band edge lands
wherever it lands.

**Attempt 2: functional first.** Chromosome → self-maintenance sequence
(centromere, telomeres, replication origins) / transcription units /
control sequence / unassigned. Broke because only the first category
occupies contiguous well-defined territory. The other three are interleaved
along the entire length.

**Attempt 3: positional walk.** Telomere, stretch, centromere, stretch,
telomere. Broke because "stretch" is not a part. Nothing is shared by
everything on one side of the centromere, and nothing distinguishes one
stretch from the other except which side it is on.

**Attempt 4: two parallel trees**, one positional and one functional.
Honest, but it conceded that no single hierarchy exists — which was the
thing being asked for.

**What the failures established:** position on the axis carries almost no
information. Neighbouring segments are unrelated in function. The exceptions
are few enough to list: clusters, and the entities that occupy fixed
territory (centromere, telomeres).

---

## Part 2 — The biology that constrains the design

Terms are defined operationally here; see `glossary.md` for the full
English/Hebrew mapping.

### Transcription and what it produces

Transcription copies a stretch of DNA into RNA. A **transcription unit** is
a contiguous stretch copied into one RNA, from a start point to a stop
point. The word "gene" was avoided throughout because it has no sharp
boundary.

Two fates for the RNA:

- **Translated.** The RNA is a template for building a protein. Chromosome 7
  carries roughly 940 such segments.
- **Not translated.** The RNA itself is the product; it folds and acts by
  its shape. Transfer RNA is the familiar case. Long untranslated RNAs are
  the large group here, and they typically regulate segments in their own
  neighbourhood. A comparable number of these exist on chromosome 7, though
  the count is soft because it is hard to say when such an RNA is a product
  and when it is transcriptional noise.

Both types have the same internal structure: exons and introns.

### Exons, introns, and why exons carry no mark

An **exon** is what remains in the finished RNA after cutting. That is the
whole definition, and it is negative — an exon is what was not removed. An
**intron** is transcribed and then immediately cut out and discarded.

Both are transcribed in full. The difference is what happens straight after,
not whether they were copied.

The four marks the cutting machinery reads all sit in the intron: a fixed
two-base pair at each end, a pyrimidine-rich stretch, and a lone branch-point
adenine near the far end. **The exon carries no mark at all.** It cannot: a
mark inside an exon would ride along into every finished RNA and, in a
translated segment, would dictate spurious amino acids at every join.

The marks are also weak. A two-base pair recurs by chance roughly every
sixteen bases, so a 150-base exon contains about nine copies of each,
present right now, while the exon is being cut normally. The cut is
therefore a **choice among dozens of candidates**, weighted by spacing,
surrounding sequence quality, and proteins binding nearby — not the reading
of a sign.

This has a consequence that runs through everything downstream: because the
boundary is a choice, the same segment yields different variants in
different tissues. The looseness is not a defect, it is the mechanism.

### Proportions

Numbers that recur and that any interface has to make visible:

| | share of chromosome 7 |
|---|---|
| translated | ~1.5% |
| exonic (union across all variants) | 2–4% |
| inside transcribed regions | ~40% |
| dead copies of mobile elements | ~50% |
| conserved across mammals | 8–10% |

A typical transcribed region is 100–200 kb of which under 2% is exon. The
rest is intron. And the contents of an intron look almost exactly like the
contents of the gaps between segments — same mobile-element density, same
scattered control sites.

**Therefore: the partition does not separate two kinds of material. It
separates two states of the same material.** This is probably the single
most important thing for the browser to convey.

### What sits in the non-transcribed stretches

Sorted by how much space each takes:

- **Dead mobile-element copies**, half of everything. Sequences that could
  once copy themselves and paste the copy elsewhere; they did so millions of
  times, and nearly all are now disabled. Two families dominate: a short one
  (~300 bases, ~1M copies) and a long one (up to ~6 kb, ~500k copies).
- **Control sequence.** Start sites (adjacent, a few hundred bases),
  enhancers (a few hundred bases, often tens or hundreds of kb away from the
  segment they serve, reached by the DNA looping), silencers, insulators.
- **Anchors.** Sites bound by the single loop-forming protein, defining fold
  domain edges.
- **CpG islands.** ~1 kb stretches rich in the one dinucleotide that carries
  the methyl mark. Two thirds of segments carry one at their start point.
  Unmethylated means accessible; methylated means shut, sometimes
  permanently. Rare elsewhere.
- **Conserved-but-unexplained.** Nearly unchanged across mammals with no
  identified job. The honest residue, and larger than the translated
  fraction by roughly fivefold.
- **Short tandem repeats.** Mostly functionless; a few hundred do have jobs,
  and the ones used for identity testing were chosen *because* they have
  none.
- **Pseudo-segments.** Broken copies of transcribed segments.

### Overlap — the thing that broke every early design

Overlap arises because DNA is double-stranded and because segments are not
exclusive. The shapes, all of which appear in the output:

| shape | description | survives cell/strand fixing? |
|---|---|---|
| head-to-head | two segments on opposite strands, start points close, running apart; share a CpG island and are often co-expressed | disappears on one strand |
| tail overlap | opposite strands running toward each other, ends meeting | disappears on one strand |
| full antisense | one segment covering another on the opposite strand; often *is* the mechanism — the two RNAs are complementary and can bind and silence | survives; deliberate |
| nested same strand | a whole segment inside another's intron | survives |
| partial same strand | one starts inside another and ends past it | nearly vanishes in one cell |

**Depth is independent of shape.** A tail overlap can be a few hundred bases
or fifty thousand. When deep, the two segments interleave along the whole
overlap and each one's exons chop the other's introns into fragments — so a
block can be exactly an intron of one segment and merely a piece of the
other's. This was verified against actual generated output.

Critically: **exons of the two segments do not align.** Boundaries are
chosen independently on each strand with no coordination, so exact
coincidence is a fluke. Partial overlap is the normal case when they touch
at all.

Within a single RNA, exons never overlap — the only absolute in the whole
subject.

### How far overlap can be reduced

Fixing the cell type, then the strand, then the parental copy, then a short
time window makes the alternation nearly clean:

- one cell removes tissue-specific co-expression and most variant ambiguity
- one strand removes head-to-head, tail, and antisense overlap entirely
- one parental copy removes the case of segment A active on one copy and its
  overlapping partner on the other
- a short window removes the case of two segments alternating in bursts

What survives all four: control sequence genuinely doing several jobs on the
same bases, fold domains not aligning to segment boundaries, and antisense
pairs where overlap is the point.

The conclusion: **there is a clean partition of one axis, not a hierarchy.**
What exists in a single cell is several flat partitions of the same line —
transcribed or not, folded this way or that, replicated early or late,
marked or not — none of which is a refinement of another.

---

## Part 3 — The design that survived

### The threshold

Several were tried. "Transcribed ever" collapses: sensitive measurement
finds low-level transcription almost everywhere, and adding rare cases does
not add small components, it dissolves the boundaries between large ones. A
single hundred-base bridge merges two million-base components. Taken to the
limit the whole arm becomes one component.

The threshold settled on: **everything known to have a function**, which is
deliberately not the same as everything whose function is known. Sequence
conserved across mammals with no identified job passes on conservation
alone. This has a further virtue: conservation is an automatic, uniform
test, whereas "function is known" tracks which segments researchers happened
to study.

Start sites are folded into the segment they serve. Enhancers are not — that
was tested and it destroys the partition. Filling the gap between an
enhancer and its target inflates every region by hundreds of kb, regions
begin touching en masse, and roughly 500 components collapse into fewer than
ten blobs covering 90% of the arm.

### The union rule

Take the union of all qualifying intervals and split into connected
components. Properties: no arbitrary tie-break, exclusive by construction,
and **monotone** — it only ever joins, never splits, so it cannot
manufacture small fragments. (An earlier claim that it could was wrong and
was retracted.)

Applied at two levels: to segment spans, giving transcribed regions; and to
exons, giving exonic regions.

### Levels above the transcribed region

**Region / band / subband** nest perfectly in each other and in nothing
else. Biologically arbitrary; kept because every address in the literature
uses them and because band brightness correlates with segment density.

One trap, caught in testing: band numbering runs from the centromere
outward, so on the short arm **numbers run opposite to coordinates** — 7p11
sits near 58 Mb and 7p22 at base 0. Region 1 is centromere-proximal and
comes last in coordinate order.

**Fold domains (TADs)** are the one grouping resting on a real relation: an
enhancer inside reaches only segments inside. Roughly 50–80 per short arm if
only the stable boundaries are taken. Coarse boundaries are near-identical
across cell types; inner ones are not, so only the coarse ones should be
used for a single map.

This is also the **only non-accidental alignment in the tree**: fold
boundaries tend to fall between transcribed regions rather than inside them,
because both derive from how open the packing is. Under 3% of regions get
cut.

**Clusters** (e.g. HOXA: 13 segments in ~120 kb, ordered along the
chromosome as they act along the body axis) are real — justified by shared
origin, sequence similarity, and shared control independently — but cover
only 5–10%. Hence a partial level.

### The naming rule

Late addition, and it changed the output substantially: if a block is
exactly one thing, name it that thing.

Measured on test output: `exonic_region` dropped from 268 to 37 once clean
single exons were named `exon`. `non_exonic_region` dropped from 278 to 111
once blocks matching a segment's own intron were named `intron`. 96% of
exons became leaves.

A pleasant side effect: the head-to-head shared promoter — the case that had
been awkward to name for several rounds — now falls out automatically as a
`start_site` with `shared="true"`, listing which segments use it, with no
special-case code.

---

## Part 4 — Bugs found, and how

Recorded because the checks that found them are worth keeping.

1. **Regions emitted in numeric rather than coordinate order**, so the first
   region on the short arm began at base 20.9M. Found by the user asking why.
   Also revealed that the hand-written sample had 7p15 under the wrong region.
2. **Band and subband ids missing the arm letter** (`722` instead of `7p22`).
   Found while fixing the above.
3. **Promoter pad swallowing the trailing block.** The start site came out
   19 kb instead of 1 kb. Fixed in the single-segment path, then found still
   present in the multi-segment path.
4. **A segment appearing to begin with an intron.** Impossible — the first
   exon touches the start point by definition. Traced to the synthetic data
   generator. Prompted adding a validation warning that fires when a
   segment's first or last exon does not reach its boundary.
5. **`shared_by` reporting the member count instead of actual sharing**, so
   start sites were marked shared when they were not.
6. **Untranscribed regions computed at subband level and emitted after all
   fold domains**, instead of interleaved inside each. Found by the user
   asking why domains contained only segments.
7. **Double coverage across subbands.** While fixing (6): a fold domain
   assigned to a subband by its first base can extend into the next subband,
   which then restarted from its own boundary — so the overrun stretch was
   written twice. Invisible to the eye, fatal to any coverage calculation.
   Fixed with a single cursor running the length of the arm.

The check that caught (7) and confirms the fix: children must tile their
parent exactly once, no gaps and no overlaps. It should be kept as a test.

---

## Part 5 — Where this leaves the browser

Existing genome browsers (UCSC, Ensembl, NCBI Genome Data Viewer) answer
"what is at this position" well and "how is this built" not at all. They
present stacked parallel tracks on a shared axis rather than a nested
structure. That is not a UI failing — it is the correct shape for an object
whose features overlap.

The gap this project aims at is the second question. Two ideas raised and
not yet built:

- **A budget view rather than a tree.** Not "what is this made of" but "for
  a random base, what are the odds it is X". That divides faithfully because
  it needs neither exclusivity nor boundaries.
- **Parallel cross-sections rather than levels.** Three or four complete
  descriptions of the same object, each answering a different question, none
  a subset of another.

On presentation: XML in an editor does not open collapsed by default in any
of the usual tools. An HTML rendering using `<details>` elements is closed
by default by specification, which is exactly the requested behaviour, and
is closer to the file-browser feel. One page per subband rather than one
page for everything, since a browser will not handle 100k elements on a
single page.
