# -*- coding: utf-8 -*-
"""
Hebrew for the prose written into the sample file.

Two different things end up as prose in a hierarchy XML:

  TYPE-LEVEL notes, identical on every node of a kind. Since the vocabulary
  refactor these are stated once in <vocabulary> and the browser takes the
  Hebrew for them from labels_he.py. Nothing here.

  OBJECT-LEVEL notes, said about one particular stretch: "Intron 1. Alone it
  is roughly two thirds of the whole region." These are written by whoever
  made the file, in whatever language they wrote it. The hand-written sample
  is in English, so the browser needs a translation to stay Hebrew.

This table holds those translations, keyed by the exact source text with
whitespace collapsed. Anything not in the table is shown as it stands in the
file, marked as untranslated - never silently dropped and never guessed at.
"""

NOTES_HE = {

# --- 7p22.3 : telomere, MAD1L1 -------------------------------------------
"Tandem repeat of a six-base unit, folded into a structure that hides the "
"chromosome end so the cell does not read it as a break. Also the expendable "
"material that absorbs the shortening at every round of replication.":
    "חזרה על יחידה בת שישה בסיסים, מקופלת למבנה שמסתיר את קצה הכרומוזום כדי "
    "שהתא לא יקרא אותו כשבר. הוא גם החומר המתכלה שסופג את ההתקצרות בכל סבב "
    "שכפול.",

"Spindle checkpoint component. Very long for its coding content.":
    "רכיב במנגנון הבקרה על חלוקת התא. ארוך מאוד ביחס לכמות המידע המתורגם שבו.",

"Overlaps the start site and the first exon. Unmethylated in most tissues, "
"which is why the region is open.":
    "חופף לאתר ההתחלה ולאקסון הראשון. ברוב הרקמות אינו ממותל, ומשום כך האזור "
    "פתוח.",

"Merged in per the threshold rule.":
    "מקופל פנימה לפי כלל הסף.",

"Intron 1 of MAD1L1.":
    "אינטרון 1 של MAD1L1.",

"Bound by the single loop-forming protein. Transcription displaces it briefly "
"and it rebinds behind the machinery.":
    "נקשר אליו החלבון היחיד שיוצר את הלולאות. ההעתקה מסיטה אותו לרגע והוא "
    "נקשר מחדש מאחורי המכונה.",

"Tissue-restricted.":
    "פעיל ברקמות מסוימות בלבד.",

"Both truncated.":
    "שניהם קטועים.",

"Six to eight bases inside the exon that mark it as a wanted candidate for "
"retention. Same bases also dictate amino acids - a change can leave the "
"protein identical and still break the splicing.":
    "שישה עד שמונה בסיסים בתוך האקסון שמסמנים אותו כמועמד רצוי להישמר. אותם "
    "בסיסים עצמם גם מכתיבים חומצות אמינו — שינוי בהם יכול להשאיר את החלבון "
    "זהה לחלוטין ובכל זאת לשבור את החיתוך.",

"Alternating EX / NE continue to the end of the segment. 25 further exonic "
"regions, 25 further non-exonic regions.":
    "הסירוגין בין אזור אקסוני לאזור לא אקסוני נמשך עד סוף המקטע: עוד 25 "
    "אזורים אקסוניים ועוד 25 לא אקסוניים.",

"One serves a segment 300 kb away; the other two serve neighbours inside "
"this TAD.":
    "אחד מהם משרת מקטע במרחק 300 אלף בסיסים; שני האחרים משרתים שכנים בתוך "
    "מובלעת הקיפול הזאת.",

"Nearly unchanged across mammals, no identified job. Passes the threshold on "
"conservation alone. This is the honest residue.":
    "כמעט לא השתנה בין יונקים, ולא זוהה מה תפקידו. עובר את הסף על סמך השימור "
    "בלבד. זו השארית הכנה של התיאור.",

"Repeat count varies widely between people; used for identity testing. No "
"function - included because we use it.":
    "מספר החזרות משתנה מאוד בין אנשים, ולכן משתמשים בו לבדיקות זיהוי. אין לו "
    "תפקיד — הוא נכלל כאן משום שאנחנו משתמשים בו.",

"Broken copy of a transcribed segment.":
    "עותק שבור של מקטע מועתק.",

"Roughly 10-20 percent of the interval is functional by the threshold. The "
"rest is mobile-element debris. A random 10 kb window here looks almost "
"identical to a random 10 kb window inside an intron above - the division "
"separates two states of the same material, not two kinds of material.":
    "בערך 10 עד 20 אחוז מהקטע הם בעלי תפקיד לפי הסף. כל השאר הוא הריסות של "
    "קטעים ניידים. חלון אקראי של עשרת אלפים בסיסים כאן נראה כמעט זהה לחלון "
    "כזה בתוך אינטרון שלמעלה — החלוקה מפרידה בין שני מצבים של אותו חומר, לא "
    "בין שני סוגי חומר.",

"This TAD contains 2 further transcribed regions and the intervals between "
"them.":
    "מובלעת הקיפול הזאת מכילה עוד שני אזורים מועתקים ואת המרווחים שביניהם.",

"7p22.3 contains roughly 3 further TADs.":
    "בתת-הפס 7p22.3 יש עוד כשלוש מובלעות קיפול.",

"Same shape.":
    "אותה צורה בדיוק.",

"Gene-dense. Contains RAC1, CARD11, DAGLB among others.":
    "צפוף במקטעים מועתקים. מכיל בין השאר את RAC1, CARD11 ו-DAGLB.",

"Contains TWIST1, which governs skull suture closure.":
    "מכיל את TWIST1, שאחראי לסגירת התפרים בגולגולת.",

# --- 7p15.2 : the HOXA cluster -------------------------------------------
"Listed here for coordinate continuity; the correct parent by the numbering "
"scheme is region 1 below.":
    "מופיע כאן כדי לשמור על רצף הקואורדינטות; לפי שיטת המספור ההורה הנכון שלו "
    "הוא אזור 1 שלמטה.",

"The cluster below sits inside a single TAD and this is not a coincidence: "
"shared control requires that the members be together and walled off from "
"neighbours. Nesting is cleaner here than anywhere else in the tree.":
    "האשכול שלמטה יושב כולו בתוך מובלעת קיפול אחת, וזה אינו צירוף מקרים: בקרה "
    "משותפת מחייבת שהחברים יהיו יחד ומופרדים מהשכנים. ההכלה כאן נקייה יותר "
    "מבכל מקום אחר בעץ.",

"All members descend by repeated duplication of one ancestral segment, so "
"they are relatives.":
    "כל החברים צאצאים של שכפולים חוזרים של מקטע אבות אחד, ולכן הם קרובי משפחה.",

"Measurably similar to each other, independent of the historical claim.":
    "דומים זה לזה במידה שניתן למדוד, ללא תלות בטענה ההיסטורית.",

"The cluster opens and closes as one block, and enhancers inside it serve "
"several members.":
    "האשכול נפתח ונסגר כבלוק אחד, ומגברים שבתוכו משרתים כמה חברים בו-זמנית.",

"Their order along the chromosome matches the order in which they act along "
"the body axis. One of the few cases where position on the axis means "
"something.":
    "סדר החברים לאורך הכרומוזום תואם את סדר פעולתם לאורך ציר הגוף. זה אחד "
    "המקרים הבודדים שבהם המיקום על הציר נושא משמעות.",

"Unusually few mobile elements. Clusters under tight control tend to be swept "
"clean of insertions.":
    "מעט מאוד קטעים ניידים, בניגוד לרגיל. אשכולות שנתונים לבקרה הדוקה נוטים "
    "להתנקות מהחדרות.",

"RNA is the product. Same internal structure as any translated segment - "
"exons, introns, splicing - only nothing is translated.":
    "הרנ\"א עצמו הוא התוצר. המבנה הפנימי זהה לכל מקטע מתורגם — אקסונים, "
    "אינטרונים, חיתוך — רק ששום דבר אינו מתורגם.",

"Sits head-to-head with a neighbouring segment on the opposite strand and "
"shares its CpG island. This is why the two are expressed together.":
    "יושב ראש אל ראש מול מקטע שכן על הגדיל הנגדי וחולק איתו את אי ה-CpG. זו "
    "הסיבה שהשניים מבוטאים יחד.",

"11 further protein-coding members plus HOTTIP and further untranslated RNA "
"segments, alternating with short untranscribed intervals.":
    "עוד 11 חברים שמקודדים חלבון, וכן HOTTIP ומקטעי רנ\"א לא מתורגם נוספים, "
    "לסירוגין עם מרווחים קצרים שאינם מועתקים.",

# --- GLI3, EGFR -----------------------------------------------------------
"One of the largest in the arm. Patterns limbs and brain.":
    "מהגדולים בזרוע. קובע את התבנית של הגפיים והמוח.",

"Under two percent of the region is exonic. This is typical, not exceptional: "
"a transcribed region is mostly intron with small exons scattered through it.":
    "פחות משני אחוזים מהאזור הם אקסוניים. זה הרגיל ולא החריג: אזור מועתק הוא "
    "ברובו אינטרון, ובתוכו אקסונים קטנים פזורים.",

"Long enough to be a candidate for crossing a subband boundary. Where that "
"happens the first-base rule applies.":
    "ארוך מספיק כדי להיות מועמד לחצות גבול של תת-פס. במקום שבו זה קורה חל כלל "
    "הבסיס הראשון.",

"Contains IKZF1.":
    "מכיל את IKZF1.",

"Growth-factor receptor. Amplified in copy number in brain tumours, hence a "
"drug target.":
    "קולטן לגורם גדילה. מספר העותקים שלו מוגבר בגידולי מוח, ולכן הוא מטרה "
    "לתרופות.",

"Intron 1. Alone it is roughly two thirds of the whole region.":
    "אינטרון 1. לבדו הוא כשני שלישים מכל האזור.",

"27 further exonic regions and their intervals.":
    "עוד 27 אזורים אקסוניים והמרווחים שביניהם.",

# --- centromere, 7q -------------------------------------------------------
"A 171-base unit repeated end to end for nearly three million bases. The "
"sequence itself carries almost no information; what decides the function is "
"a protein mark sitting on top of it, inherited from cell to daughter cell "
"without being written in the sequence.":
    "יחידה בת 171 בסיסים החוזרת קצה אל קצה לאורך כמעט שלושה מיליון בסיסים. "
    "הרצף עצמו כמעט אינו נושא מידע; מה שקובע את התפקיד הוא סימן חלבוני שיושב "
    "מעליו ועובר מתא לתא-בת בלי שיהיה כתוב ברצף.",

"Defines where one arm ends and the other begins. Not inside either arm, so "
"not in the tree above.":
    "מגדיר היכן נגמרת זרוע אחת ומתחילה השנייה. אינו נמצא בתוך אף אחת מהן, "
    "ולכן אינו בעץ שלמעלה.",

"Same shape. Contains CFTR at 7q31.2, the Williams-Beuren interval at "
"7q11.23, the parent-dependent domain at 7q32.2, BRAF at 7q34, and SHH with "
"its distant ZRS enhancer at 7q36.3.":
    "אותה צורה בדיוק. מכילה את CFTR ב-7q31.2, את מקטע וויליאמס-בורן ב-7q11.23, "
    "את האזור התלוי-הורה ב-7q32.2, את BRAF ב-7q34, ואת SHH עם המגבר המרוחק "
    "שלו ZRS ב-7q36.3.",

# --- the annotations that hang off the tree -------------------------------
"For every exonic and non-exonic region, the list of which exons and introns "
"of which segments and which splice variants composed it. This is the bulk of "
"the information, and it is the relation between the partition and the "
"original segments. Most rows are trivial - one part, one item - and only the "
"overlaps produce interesting rows.":
    "לכל אזור אקסוני ולא אקסוני, רשימת האקסונים והאינטרונים של אילו מקטעים "
    "ואילו גרסאות חיתוך הרכיבו אותו. זהו עיקר המידע, וזהו היחס בין החלוקה לבין "
    "המקטעים המקוריים. רוב השורות טריוויאליות — חלק אחד, פריט אחד — ורק "
    "החפיפות מייצרות שורות מעניינות.",

"An enhancer's link to the segment it serves is not a link of proximity on "
"the axis, so no partition of the line captures it. It belongs to a different "
"map, a graph: nodes are enhancers and segments, edges are \"this serves "
"that\". An enhancer may sit inside an intron of one segment and drive a "
"segment a million bases away.":
    "הקשר בין מגבר למקטע שהוא משרת אינו קשר של קרבה על הציר, ולכן שום חלוקה "
    "של הקו אינה לוכדת אותו. הוא שייך למפה אחרת, לגרף: הצמתים הם מגברים "
    "ומקטעים, והקשתות הן \"זה משרת את זה\". מגבר יכול לשבת בתוך אינטרון של "
    "מקטע אחד ולהניע מקטע במרחק מיליון בסיסים.",

"Not a node and not an entry in the functional list, but a property marked on "
"each part: what fraction of it is mobile-element copies and from which "
"family. Without this the description would never say what ninety percent of "
"the bases are made of. Note also that a fraction of anchors and enhancers "
"ARE recruited mobile-element copies - they are classified by present state, "
"not by origin.":
    "לא צומת ולא פריט ברשימת בעלי התפקיד, אלא תכונה שמסומנת על כל חלק: איזה "
    "שיעור ממנו הוא עותקים של קטעים ניידים ומאיזו משפחה. בלי זה התיאור לעולם "
    "לא היה אומר ממה עשויים תשעים אחוז מהבסיסים. שימו לב גם שחלק מהעוגנים "
    "והמגברים הם עצמם עותקים של קטעים ניידים שגויסו לתפקיד — הם מסווגים לפי "
    "מצבם הנוכחי ולא לפי מוצאם.",

"Deliberately excluded as a level: replication is a process, not information, "
"its origins have no defining sequence and no sharp position. What can be "
"marked on a part is timing - early or late - which is a property of the "
"whole interval rather than an item in it.":
    "הוצא מהעץ במכוון: השכפול הוא תהליך ולא מידע, ולנקודות הפתיחה שלו אין רצף "
    "מגדיר ואין מיקום חד. מה שכן ניתן לסמן על חלק הוא התזמון — מוקדם או מאוחר "
    "— וזו תכונה של כל הקטע ולא פריט בתוכו.",

"Region, band and subband nest perfectly in each other and in nothing else. A "
"TAD may cross a subband; a transcribed region may cross a band. Both are a "
"few percent and are resolved by the first-base rule. TAD against transcribed "
"region is the one alignment in this tree that is not accidental - both "
"derive from how open the packing is - and fewer than three percent of "
"regions get cut.":
    "אזור, פס ותת-פס מוכלים זה בזה בצורה מושלמת, ובשום דבר אחר. מובלעת קיפול "
    "עלולה לחצות תת-פס; אזור מועתק עלול לחצות פס. שניהם אחוזים בודדים ושניהם "
    "נפתרים בכלל הבסיס הראשון. ההתאמה בין מובלעת קיפול לאזור מועתק היא "
    "ההתאמה היחידה בעץ הזה שאינה מקרית — שתיהן נובעות ממידת הפתיחות של האריזה "
    "— ופחות משלושה אחוזים מהאזורים נחתכים.",

# --- prose written by build_chr7.py about a particular object -------------
"Not an intron of any one member. The members' exons do not line up, so one "
"member's exon cuts another member's intron into pieces, and a piece of an "
"intron is not an intron.":
    "אינו אינטרון של אף אחד מהחברים. האקסונים של החברים אינם מיושרים זה מול "
    "זה, ולכן אקסון של חבר אחד חותך את האינטרון של חבר אחר לחתיכות — וחתיכה "
    "של אינטרון אינה אינטרון.",

"A transcribed region assigned here by its first base runs past the boundary, "
"so the domain as written extends further than the input declared. That is "
"the first-base rule showing through; it happens to a few percent of regions.":
    "אזור מועתק שהוקצה לכאן לפי הבסיס הראשון שלו חורג מעבר לגבול, ולכן "
    "המובלעת כפי שנכתבה משתרעת רחוק יותר ממה שהוצהר בקלט. זה כלל הבסיס הראשון "
    "שמבצבץ; זה קורה לאחוזים בודדים מהאזורים.",

"An enhancer's link to the segment it serves is not proximity, so no "
"partition of the line captures it. It belongs to a graph: nodes are "
"enhancers and segments, edges are 'this serves that'.":
    "הקשר בין מגבר למקטע שהוא משרת אינו קשר של קרבה, ולכן שום חלוקה של הקו "
    "אינה לוכדת אותו. הוא שייך לגרף: הצמתים הם מגברים ומקטעים, והקשתות הן "
    "\"זה משרת את זה\".",

"Excluded as a level on purpose: a process, not information, with no defining "
"sequence and no sharp position. What can be marked on a part is timing.":
    "הוצא מהעץ במכוון: זהו תהליך ולא מידע, אין לו רצף מגדיר ואין לו מיקום חד. "
    "מה שכן ניתן לסמן על חלק הוא התזמון.",

"Every level below the subband is a union over all cell types and all splice "
"variants. No single cell realises all of it. In one cell, on one strand, on "
"one parental copy, in a short window, the alternation is clean.":
    "כל רובד שמתחת לתת-פס הוא איחוד על פני כל סוגי התאים וכל גרסאות החיתוך. "
    "אף תא בודד אינו מממש את כולו. בתא אחד, על גדיל אחד, על עותק הורי אחד, "
    "בחלון זמן קצר — הסירוגין נקי.",
}
