# Glossary

The Hebrew column is the terminology used throughout the conversation. Where
a common term was deliberately avoided, the reason is given.

## Tree levels

| XML tag | English | Hebrew |
|---|---|---|
| `chromosome` | chromosome | כרומוזום |
| `arm` | arm | זרוע |
| `region` | region (numbering tier) | אזור |
| `band` | band | פס — no longer a level; an attribute of the subband |
| `subband` | subband | תת-פס — the address, at 850-band resolution |
| `tad` | fold domain | מובלעת קיפול |
| `cluster` | cluster | אשכול |
| `transcribed_region` | transcribed region | אזור מועתק |
| `untranscribed_region` | untranscribed region | אזור לא מועתק |
| `segment` | transcription unit | מקטע מועתק |
| `exon` | exon | אקסון |
| `intron` | intron | אינטרון |
| `start_site` | start site | אתר התחלה |
| `exonic_region` | exonic region | אזור אקסוני |
| `non_exonic_region` | non-exonic region | אזור לא אקסוני |

## Fixed-territory entities

| XML tag | English | Hebrew |
|---|---|---|
| `telomere` | telomere | טלומר |
| `centromere` | centromere | צנטרומר |

## Overlap shapes

| value of `overlap_shape` | English | Hebrew |
|---|---|---|
| `head_to_head` | head to head | ראש אל ראש (סידור הטי) |
| `tail_overlap` | tail overlap | חפיפה בזנב |
| `full_antisense` | full antisense | חפיפה מלאה מנוגדת |
| `nested_same_strand` | nested, same strand | מקטע בתוך אינטרון, אותו גדיל |
| `partial_same_strand` | partial, same strand | חפיפה חלקית על אותו גדיל |
| `single` | single segment | מקטע יחיד |

## Relevance split

| XML tag | English | Hebrew |
|---|---|---|
| `functional` | has a function | בעל תפקיד |
| `no_known_function` | no known function | ללא תפקיד ידוע |

## Element types

| value of `type` | English | Hebrew |
|---|---|---|
| `enhancer` | enhancer | מגבר |
| `silencer` | silencer | משתיק |
| `anchor` | anchor | עוגן |
| `cpg_island` | CpG island | אי CpG |
| `conserved_unassigned` | conserved, job not identified | קטע שנשמר בין מינים ולא זוהה מה הוא עושה |
| `mobile_element_copy` | mobile element copy | עותק של קטע נייד |
| `short_tandem_repeat` | short tandem repeat | חזרה קצרה |
| `pseudo_segment` | pseudo-segment | גדם |
| `unassigned_sequence` | unassigned sequence | רצף שלא יוחס לו תפקיד |
| `splice_enhancer` | splice enhancer | סימון בתוך אקסון שמעלה את סיכוייו להישמר בחיתוך |

## Process terms, not tags

| English | Hebrew |
|---|---|
| transcription | שעתוק / העתקה לרנ"א |
| translation | תרגום |
| splicing | חיתוך |
| base | בסיס |
| codon | קודון |
| strand | גדיל |

## Terms deliberately avoided

**gene** — no sharp boundary. Two transcription units can overlap, one can
sit inside another's intron, one can be transcribed from the opposite strand
at the same position. `segment` is used instead, meaning one transcription
unit: start point to stop point, introns included.

**coding / non-coding** — used in the literature for two different things
(transcribed at all, versus translated into protein). Where the distinction
matters the output says `translated` explicitly.

**TAD** — kept as a tag name because that is what every data file calls it.
Called מובלעת קיפול in Hebrew throughout. Renaming the tag to `fold_domain`
was offered and not done.
