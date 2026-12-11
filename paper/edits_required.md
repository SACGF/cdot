# Edits required

What is left for you after the feedback pass of 2026-12-09. Your dictated comments are in
`feedback.md`. The mechanical cuts are already made (listed at the end). Quotes below are
from the built text after those cuts.

How to use this file: Part A is decisions, mostly yes or no. Part B is sentences that need
your words, in paper order. Type under "Your text:" and I will put it into the section,
fill in the facts and citations, and update the claims checks. Leave an item blank to skip
it.

Word budget: the main text is 3,202 words against a limit of 5,000, so there is room
everywhere except the abstract, where Motivation and Results are 153 words against a
recommended 150.

## Where we are (2026-12-10)

Going through the paper one sentence at a time, in paper order, abstract last. What he typed
for each is in `rewrite/outline.md` under the paragraph's entry.

Done: the Introduction (B3 to B7, and the REST sentence), Methods (B8 to B11, B14, and the
"novel" claim in Version substitution) and Results (B12, B13, B15, Table 1, and the items of
his printed edit except "so test conversion only" in the Shariant sentence, which is in
`todo.md`).

Done on 2026-12-10 in Results: "ClinVar regularly release new VCV XMLs"; the variant
summary's "preferred name"; "36,010 unique HGVS strings, with 3,731 distinct transcripts";
"ran at a median of 737 HGVS/s"; in Version substitution, "Substituting ... with no check",
the new sentence "The version substitution safety check (Methods) caught all that moved.",
"~11M" as the exact count (a fact, 11,368,691) and the last sentence split in 2 ("... that
passed the check, 749 failed to resolve. The rest ..."). The check has a name, "version
substitution safety check", in Methods, Results, the supplement and the Figure 1 caption.

Done on 2026-12-11: Discussion, paragraph 1, last sentence ("benchmarking"), and hyphens
over the whole main text (listed in `rewrite/outline.md` under D1).

Also done that day: the comma in "validators which report, rather than fix errors" is removed.

The name is "HGVS string cleaning" (his decision, 2026-12-11, to apply mechanically where
the terms differ). Applied: "cdot's HGVS repair" and "Our cleaning tool" (Discussion,
paragraph 2) and "the HGVS cleaning and fixes" (Introduction). "cleaning function",
"cleaning library" and "cleaning pre-processor" stay, they name the code.

Discussion, paragraph 2 is done: "cdot's HGVS cleaning can be used as a lightweight
Python library" (as he typed it, "string" left out on purpose).

The note-form parenthesis is retyped: "(RefSeq transcripts can differ from the genome)".

The limitations paragraph's first sentence is retyped: "the potentially unsafe substitutions
of transcript versions, and genome sequence in place of missing transcript sequence".

B16 is in (3 sentences before "Future work includes", as typed and reordered, see the
outline under D4). A leading sentence was added ("It is best to do this when you have
something to check against.") and the last one retyped: "We can then check if the coding
position or reference base has changed, flagging potential substitution problems for manual
review."

The patch scaffold clause is not added (his decision, 2026-12-11: it is RefSeq's and
Ensembl's limitation, not cdot's).

The sentences on cdot outside HGVS and for AI agents are in the last Discussion paragraph
(as typed, the trial is recorded in the outline; the prompt is "Using cdotlib.org, please
provide the coordinates of GATA2 in GRCh38?", run after SACGF/cdot_rest#41 was deployed).
The Discussion is done.

Next: the 2 Results leftovers ("so test conversion only", and "in August 2026" / "using
their public APIs" in the tool comparison sentence), then the abstract.

Then, in this order:

2. Abstract: B1, B2, the cold REST ratio (709x is not a stable number), and the 150 words.
   The numbers in B1 and B2 below are also old: 5.8x UTA, not 7.5x. The Introduction now
   says UTA's Ensembl transcripts "are stored in UTA without versions", which B1 can reuse.
3. What is not his prose, in `todo.md`: the supplement's `version_refused` wording and its
   repeats, the Table 3 caption, the 2 loosened claim checks, whether drift concentration
   comes back, citations for HTSeq and Snakemake, the author list and placeholders.

Open from today: `validate_safe_versions.py` writes 2 new facts and has not been run (their
rows in `empirical_results/` were added by hand, as sums); Methods says "the substituted
transcript versions" (plural) where the check compares the requested version with the
substitute; nothing counts how many of the variant summary's names are at the current
transcript version, which B13's sentence states (a count for the final run); "Mutalyzer ...
also report errors ... their ... they" keeps the plural; "41% could not be fixed" goes
slightly past Lefter 2021, which says an error was identified; Methods no longer says a
gene-only string needs a genome build; the search data is said to be private twice in
Methods, Evaluation.

## Part A. Decisions

### A1. Title

Now: "cdot: resolving as many HGVS strings as possible". It was "cdot: fast, versioned
RefSeq and Ensembl transcript data for HGVS resolution". The new one drops "transcript",
"RefSeq" and "Ensembl" from the title. The abstract still has them. The phrase now appears
in the title and once in the abstract, and nowhere else.

- [x] Keep the new title
- [ ] Something else:

### A2. Does the UTA count include its Ensembl alignments?

UTA holds 164,601 Ensembl alignments: unversioned, GRCh37 only, method `genebuild`. They
cannot resolve a versioned Ensembl HGVS. The paper currently counts 301,271 UTA alignments
(RefSeq, `splign`) and says 7.5x.

- [x] Stay RefSeq-only (301,271 and 7.5x), and the text says UTA's Ensembl transcripts are
  unversioned and not counted. This matches your view that they are unusable for HGVS.
- [ ] Count them (about 465,872 and 4.8x).

My recommendation is the first, provided the text says it. A reviewer who knows UTA will
look for the sentence. Either way B1, B6 and B12 need rewording.

### A3. Citations

Applied rule: cite at first mention, and again in Methods where the tool is actually run.
7 repeats cut (Shariant in Methods and Results, UTA in Results, and LOVD, VariantValidator,
Mutalyzer and MaveDB in the Discussion). The submission guide has no rule on this.

- [ ] Fine as applied
- [x] Strictly first mention only (also cuts VariantValidator and Mutalyzer in Methods
  Evaluation, and the second use of the UTA and SeqRepo paper in Methods)

Also moved to the first mention on 2026-12-10: ClinVar and LOVD (now cited in the last
paragraph of the Introduction, were in Results and Methods) and MANE (now in Methods, JSON
format, was in String cleaning).

### A4. One word for the search data

The paper uses 4: "search box" (Introduction), "search collection" (Methods), "search
boxes" and "corpus" (Results), "corpus" and "production searches" (Discussion).

- [x] Pick one, and I will apply it everywhere: "corpus". Applied: Methods "production
  search corpus" and Introduction "private search corpus". "search box" and "search boxes"
  stay, they name the thing people type into.

### A5. Table 3, share of all searches

You want a column showing how common each error is among all 32,671 searches. The counts in
the table are only of the 1,832 rescued queries, so dividing them by 32,671 understates it:
a fix that fired on a string that still failed, or on one that parsed anyway, is not
counted.

- [x] Recount over the whole corpus in `cdot_private` (aggregate counts only), then add the
  column. I do this. Recommended.
- [ ] Just divide the existing counts by 32,671 (punctuation 2.1%, whitespace 2.0%, wrapper
  0.9%, and so on).

### A6. Where the liftover comparison goes

Your point: substitution is much safer when there is something to compare against, as when
lifting over between builds in Shariant. Nothing in `cdot/` does this comparison, so it is
how you use cdot, not a cdot feature.

- [x] Discussion, limitations paragraph (see B16). Recommended.
- [ ] Methods, Version substitution section

### A7. How the Discussion ends

The last paragraph is cut. It read: "cdot arose from solving our own problem of resolving
as many HGVS strings as possible, including valid strings from legacy data using historical
transcripts, and invalid strings from user searches. We have built an open source project
at https://github.com/SACGF/cdot released under the MIT licence so that the community can
build upon our efforts."

The Discussion now ends on: "Future work includes retrieving transcript sequences, flagging
mismatches to the genome and raising errors on affected bases."

- [ ] Leave it ending on future work
- [x] Move the adoption paragraph (the one starting "HGVS libraries require sources of
  transcript alignments") to the end, so it closes on "cdot handles this complexity and
  makes the data available as quick, compact and easy to parse JSON for others to use." I
  can do this, it is a reorder.
- [ ] You write a closing sentence (B17)

### A8. Outside the paper

The full UTA dump has 64 RefSeq alignments on GRCh37 that are `blat` only and missing from
cdot's RefSeq GRCh37 file.

- [x] Raise an issue to look at them: https://github.com/SACGF/cdot_private/issues/3
- [ ] Ignore

## Part B. Sentences that need your words

### B1. Abstract, Motivation: the UTA sentence

Sits between "A large proportion of historical clinical data is recorded against legacy
transcripts." and "Users searching for variants often entered invalid HGVS strings."

Now reads:

> Existing transcript resources such as the Universal Transcript Archive (UTA) were
> incomplete, and lacking Ensembl transcripts.

What is wrong:

- Tense. The sentence before it is present tense and UTA is still incomplete.
- "lacking Ensembl transcripts" is not true as written. UTA has Ensembl transcripts, but
  unversioned, on GRCh37 only, none on GRCh38 or T2T.
- "were incomplete, and lacking" is not parallel.

The third Motivation paragraph ("Users searching ... often entered ... We could tell ...
and wanted to redirect") is also past tense. Decide whether it stays as the story of what
happened, or moves to present with the rest.

Your text:

### B2. Abstract, Results: the work involved

You want the reader to see how much went into the 2.3M alignments before the number.

Now reads:

> We provide 2.3M transcript/genome alignments (7.5x UTA).

Facts you can use: cdot ingests 76 annotation releases, 35 RefSeq GFF3 and 41 Ensembl GTF,
across 3 genome builds. There is no size fact. If you want gigabytes I will measure it and
add a fact, but I would keep that for Methods.

The abstract is 3 words over, and this adds more. Cuts you could make to pay for it:
"an open source project" (Availability gives the licence), and "Data can be loaded from a
JSON file or via a REST API." (Availability says both).

Your text:

### B16. Discussion, limitations: checking a substitution against a second representation

Sits in the limitations paragraph, which now reads:

> Limitations include the potentially unsafe operations of version substitution and genome
> sequence in place of missing transcript sequence (RefSeq transcript can differ from
> genome). Version substitution is off by default, and we warn when a RefSeq transcript is
> known to differ from the genome (users can set this to error, and fall back to other
> sources with `ChainedSeqFetcher`). Future work includes retrieving transcript sequences,
> flagging mismatches to the genome and raising errors on affected bases.

Your point, from the dictation: in Shariant, substitution is used where there is something
to compare against. When lifting a variant from GRCh37 to GRCh38, the c. HGVS that came in
is compared with the one generated on the other build (c. position, reference and alt). If
they agree, the substitution did no harm. There is no measurement behind this, so it can be
described but not given a number.

Your text:

### B17. Discussion: a closing sentence (only if you chose it in A7)

Your text:

## Part C. What I do once you have decided

- Apply your text from Part B, fill in facts and citations, update the claims checks and
  `rewrite/outline.md`.
- [x] A2: reword `PROVENANCE.md` to match. Done: the `coverage.csv` entry says `uta_count`
  is RefSeq (`splign`) and why the 164,601 Ensembl alignments are left out.
  `compute_coverage.py` is unchanged.
- [x] A5: add the Table 3 column and reword its caption (the caption is AI text). Done:
  "% of all searches" is the share of all 32,671 queries in which the fix fired, whether
  or not the query then parsed (punctuation 2.3%, whitespace 2.3%, wrapper 1.2%,
  reconstruction 1.0%, and a fix of some kind in 7%). The rescued counts reproduced
  exactly. The counts and the caveat about the 81 non-HGVS rows are in `PROVENANCE.md`.
  Not done: `cdot_private/analyze_cleaning.py` does not print this count, so re-measuring
  it means adding a per-category counter there.
- [x] B5: add a PyHGVS entry to `references.bib`. Done, key `PyHGVS`, cited at the first
  mention in the Introduction.
- [x] B13: confirm ClinVar's term. Done, "preferred name".

## Already done on 2026-12-09

On branch `paper-feedback-112`, not committed. `vibepaper lint` and `vibepaper check` pass.

- Title changed (A1).
- Abstract: "typically report".
- Introduction:
  - cut "The exon coordinates from the transcript genome alignments can be used to convert
    them to genomic coordinates."
  - "These versions of the transcript" is now "These transcript versions".
  - "multiple commercial systems, custom built software solutions, and also spreadsheets"
    is now "multiple commercial systems and spreadsheets".
  - cut "cdot appears to do many things but they are all in service of the central goal of
    correctly resolving as many HGVS strings as possible."
  - moved the broken-strings and Mutalyzer paragraph to after the search box paragraph.
  - "per second, as well as the number resolved" is now "per second and the number
    resolved".
- Methods:
  - "such as gaps" is now "such as alignment gaps".
  - cut the sentence about the `gap` field in the JSON format section.
  - "search bar collection" is now "search collection".
  - "converted this to aggregate counts" is now "provided aggregate counts".
- Results:
  - Table 2 caption spells out interquartile range.
  - cut the "over a year using remote UTA" sentence. The fact behind it is listed as
    unused on purpose in `paper.toml`.
- Discussion:
  - "cdot recovers" is now "cdot helps recover".
  - cut the final paragraph (text kept in A7).
- 7 repeated citations cut (A3).
- Supplement and `PROVENANCE.md`: "UTA stores no Ensembl alignments" and "UTA holds no ENST
  at all" corrected to say its Ensembl transcripts are unversioned and on GRCh37.

Not changed: `generate_transcript_data/uta.template` and the UTA dump the data build uses.
The full dump is in `/data/cdot_data/uta/UTA_20241220_all_methods.csv`, and what it showed
is at the end of `feedback.md`.
