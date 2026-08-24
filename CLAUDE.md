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
      band
        subband
          [tad]               fold domain; only if a TAD track is supplied
            [cluster]         partial level; only where a cluster exists
              transcribed_region | segment
                exon | intron | start_site
                exonic_region | non_exonic_region     (only when ambiguous)
              untranscribed_region
```

Naming rule that runs through the output: **if a block is exactly one thing,
call it that thing.** A transcribed region holding one segment is a
`segment`. A block that is exactly one exon with nothing else in it is an
`exon`. The vaguer names appear only where the block genuinely is not a
single named entity — which turns out to be a small minority.

## What is already built

`src/build_chr7.py` — generates the full XML from GENCODE plus the UCSC
cytoband table, at exonic-region resolution. Runs in about two minutes, no
dependencies beyond the standard library, output roughly 20–40 MB. Tested on
synthetic data through both the minimal and full-track paths.

## What is not built

The browser itself. Nothing on the front end exists yet.

## Known open items

- `boundary_note` is emitted without start/end attributes and renders as an
  empty-looking line. Cosmetic, but should be fixed.
- Cluster detection uses a gene-name-prefix heuristic. It finds the textbook
  clusters and misses subtler ones. A miss produces no cluster node, which
  is the intended behaviour of a partial level, so nothing breaks.
- `overlap_shape` reports the shape of the meeting but not its depth. A
  shallow tail overlap of a few hundred bases and a deep one spanning
  several exons get the same label. Adding `overlap_bases` was discussed and
  not done.
- The enhancer-to-segment relation is a graph, not an interval containment,
  so no partition of the axis captures it. It is currently only noted in the
  annotations block.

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

**Sanity checks catch real bugs.** Several errors here were found by
checking that children tile their parent exactly once, and that a segment's
first exon touches its start point. Keep those checks.

See `docs/conversation-summary.md` for how each decision was reached and
which alternatives were rejected, and `docs/glossary.md` for the
English/Hebrew term mapping used throughout.
