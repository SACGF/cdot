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

### B3. Introduction, paragraph 1: why c. is preferred

Now reads:

> The c. form (`NM_000492.4:c.1521_1523del`) is typically preferred in clinical genetics
> because medical scientists find it easier to reason about.

What it should say instead of "easier to reason about": what the c. position tells you. For
example, it counts from the start codon, so it gives the codon and amino acid, an intronic
offset (`c.123+1`) gives the distance from the splice site, and it is the same on every
genome build.

Still open from `todo.md`: nothing says the example is CFTR or which part is the version.

Your text:

### B4. Introduction, paragraph 1: what a transcript version changes

Now reads:

> It is often necessary to convert this to genomic coordinates. To do this, we require the
> reference transcript to be at a specific version. These transcript versions are aligned
> to the genome by RefSeq and Ensembl.

You want this to say what changes between versions and how the same c. can resolve to a
different g. It replaces "To do this, we require the reference transcript to be at a
specific version." The sentence after it is already tidied.

Facts you can use:

- A new version can change the UTR lengths, the coding sequence, or where the transcript is
  aligned.
- Of 19,784 consecutive RefSeq version pairs, 4% move a genomic coordinate. Of 12,377
  Ensembl pairs, 2%.
- When it moves, it is usually the whole coding region (3.8% of RefSeq pairs) and rarely
  part of it (0.7%).
- These numbers are in Results (Transcript version substitution), so the Introduction can
  say it in words and leave the numbers there.

Your text:

### B5. Introduction, paragraph 2: PyHGVS

Now reads:

> The 2 main Python HGVS libraries are biocommons HGVS [@Wang2018] and PyHGVS.

and, at the end of the paragraph:

> PyHGVS provides its own simple data structures.

You want a little more on PyHGVS, saying gently that it is no longer maintained.

Facts: it was written at Counsyl. The last commit to `counsyl/hgvs` is 19 March 2020
(checked 2026-12-09, no branch is newer). The repository is not archived. It now has a
citation, `[@PyHGVS]`, which I will put at the first mention.
"The 2 main" sits awkwardly beside "no longer maintained", so one of them may need to give.

Your text:

### B6. Introduction, paragraph 4: UTA and Ensembl

Now reads:

> Performing its own alignments means that the process is lengthy and complex, Ensembl
> (widely used in Europe) is not supported, and many historical RefSeq transcripts are
> missing. The total number of transcript alignments is 301,271.

"Ensembl ... is not supported" needs tightening. True statements: UTA's Ensembl transcripts
have no version, are aligned to GRCh37 only, and need a non-default alignment method
(`genebuild`). It has none on GRCh38 or T2T. An HGVS written against a versioned Ensembl
transcript cannot be resolved. If A2 is "RefSeq-only", this is also where the 301,271 is
said to exclude them.

Your text:

### B7. Introduction, paragraphs 6 and 7: search box and broken strings

These two are now next to each other, after the Shariant paragraph and before "Valid HGVS
strings can fail to resolve". They overlap, which `todo.md` already noted.

> We also found people entering HGVS strings in the search box, looking for existing
> classifications. People were searching using HGVS strings with many subtle and different
> problems, and we tried to resolve these to what the users actually intended.
>
> One of the surprising things we've seen is that HGVS strings are often broken in a way
> that suggests that humans have either just typed them out by hand or copy-pasted them
> incorrectly. Mutalyzer looked at 26 million descriptions submitted over 5 years and found
> only half were correct, 41% had errors, and it could only fix 7% [@Lefter2021].

Options: tell me which sentence to cut, or which to join, and I will do it. The Mutalyzer
sentence is the only outside evidence, so I would keep that one.

Your instruction or text:

### B8. Methods, Data sources: what overwrites what

Now reads:

> The historical versions are loaded with UTA first and then chronologically, so the
> official releases will override any custom alignments performed by UTA, and older
> versions will be overwritten by newer ones which contain new information such as
> alignment gaps.

"older versions will be overwritten by newer ones" reads as version 3 being replaced by
version 4, which is the opposite of what cdot does. What it means: when the same transcript
version is in several releases, the record from the newest release is kept. You also wanted
to mention updated information or corrections. MANE tags are an example, they are only in
recent releases.

Your text:

### B9. Methods, String cleaning: data provider and genome build

Now reads:

> Passing a data provider to `fix_hgvs()` can also fix some transcript errors, such as a
> dropped accession prefix (`000059.4:c.68del` → `NM_000059.4:c.68del`). It only does this
> when exactly one candidate is possible. Passing a genome build also resolves a gene-only
> string, such as `BRCA2:c.68_69del`, by looking up the MANE transcript
> [@Morales2022; @Wright2023].

You are right that this is one idea told as two. What the code does:

- No data provider: string cleaning only.
- With a data provider: fixes that need transcript data (the dropped prefix, and version
  substitution in the next section).
- A gene-only string needs the data provider and a genome build. With a provider and no
  build it is left alone with a warning.
- "the MANE transcript" is a priority order: MANE Select, MANE Plus Clinical, RefSeq
  Select, Ensembl canonical.

Your text:

### B10. Methods, Version substitution: say what the check is, and name it

Now reads:

> Checks are made to ensure the substituted transcript version has an identical CDS
> structure: the CDS length plus the length of coding exons.

So the check is described. Two problems:

- "the CDS length plus the length of coding exons" is hard to parse. It means the CDS
  length and the length of each coding exon.
- It has no name. Results calls it "the check" twice, and you did not recognise it. If
  Methods names it once (for example "the structure check"), Results can use the name.

Your text:

### B11. Methods, Evaluation: where 998 comes from

Now reads:

> and the 998 clean public ClinVar strings with synthetically injected errors, 3,419 cases
> in total.

Facts: the strings are every unique c. HGVS that parses in the 2 ClinVar sets committed to
the repository, 500 RefSeq pairs and 500 Ensembl pairs. That gives 998. Errors from 18 fix
categories are injected to make the 3,419 cases.

Optional, same paragraph: it says the search data is private twice ("and private data",
then "are private because they contain clinical information").

Your text:

### B12. Results, Transcript coverage: what "In latest release" shows

You are keeping the column. It needs a sentence, in the paragraph or the Table 1 caption
(the caption is your text too).

Now reads:

> This gain comes from ingesting every archived RefSeq release, and also from bringing in
> Ensembl transcripts which UTA lacks. Of the 542,381 RefSeq GRCh38 transcript versions,
> just over a third are in the latest release (Table 1).

Caption: "Table 1. cdot transcript versions by source/build, and number in latest release."

What the column shows: the share you would have if you only loaded the newest annotation
file. The rest exist only in older releases. The table:

| Source | Build | In latest release | Releases ingested |
|---|---|---|---|
| RefSeq | GRCh37 | 45% | 8 |
| RefSeq | GRCh38 | 34% | 21 |
| RefSeq | T2T | 96% | 6 |
| Ensembl | GRCh37 | 100% | 3 |
| Ensembl | GRCh38 | 74% | 36 |
| Ensembl | T2T | 99% | 2 |

Why they differ: Ensembl GRCh37 is 3 releases (82, 85, 87) of a frozen gene set, so
nothing has been dropped. T2T is new on both. Ensembl GRCh38 is not low churn: a quarter
of its versions are only in older releases.

Also in this paragraph: "Ensembl transcripts which UTA lacks" needs the same tightening as
B1 and B6.

Your text:

### B13. Results, ClinVar: the variant summary's HGVS

Now reads:

> This is not available in the ClinVar variant summary file which uses current transcript
> versions.

You want it to say this is ClinVar's own choice of representation. The c. HGVS comes from
the variant summary's "Name" column. ClinVar's README for the tab-delimited files (last
updated January 13, 2026) describes that column as "ClinVar's preferred name for the record
with this AlleleID", so the term is "preferred name". The README does not say how the
transcript for it is chosen, so the paper should not say that either.

Your text:

### B14. Methods, Evaluation: the timings are cold-cache

"We estimate the same run would take over a year using remote UTA" is cut. You were right:
it was 4,583,798 pairs divided by 0.13 per second (408 days), and 0.13 is the rate when
every transcript has to be fetched. In a real run each transcript is fetched once.

What is left to fix: Methods does not say how the cache was handled.

Now reads:

> Benchmarks were taken after an untimed run, with SeqRepo file descriptor cache enabled.

What actually happens: the HGVS library's own cache of data provider answers is cleared
before every timed pass, so each pass measures the provider. The 0.13 HGVS/s for public
UTA, and the 299x in the abstract, are rates for transcripts not seen before. That is a
fair comparison (cdot REST is measured the same way) but the text should say so.

Your text:

### B15. Results, Version substitution: does the check catch the pairs that moved?

Your question was whether it can, since we saw them move. It can, because the two things
were measured separately:

1. The pairs experiment does not use the check. It takes consecutive versions and asks how
   often a coordinate moves if you substitute blindly. That is the 4% and 2%.
2. The check was then scored against those pairs. The structure part alone flags 88.3% of
   the RefSeq pairs that move and 99.5% of the Ensembl ones. The rest are what the
   alignment gap and genomic placement comparisons are for. That part has not been scored
   on these pairs.
3. On ClinVar the whole check was used as the gate: of 8,421,152 substitutions it passed,
   749 failed to resolve and none of the others changed coordinate.

Now reads:

> Checking 19,784 consecutive RefSeq transcript version pair substitutions, 4% moved
> genomic coordinates. In 12,377 Ensembl pairs, 2% moved. Details are in Supplementary
> Results and Supplementary Figure S1. Transcript structures were compared across genome
> builds: 99.5% of RefSeq and 99.7% of Ensembl transcript versions were identical across
> GRCh37, GRCh38 and T2T, so the check (Methods) is robust even when the requested
> transcript version was never aligned to the desired build. The check flagged 25.9% of the
> ~11M potential ClinVar transcript version substitutions. Of the 8,421,152 that could be
> attempted, 749 failed to resolve, the rest produced identical genomic coordinates after
> substitution.

What is missing is step 2: a sentence between "2% moved" and "Transcript structures were
compared" saying the check flags the pairs that move. The 88.3% and 99.5% are only in the
supplement. It would also help to say the first numbers are without the check.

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
- [x] B5: add a PyHGVS entry to `references.bib`. Done, key `PyHGVS`. Not cited until B5
  is applied.
- [x] B13: confirm ClinVar's term. Done, "preferred name" (see B13).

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
