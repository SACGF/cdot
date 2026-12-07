# Review of past versions: ideas that were cut

Done 2026-12-07 (runbook, "After the humanizing pass", step 2). Every version of
`abstract.md`, `introduction.md`, `methods.md`, `results.md`, `discussion.md`, `figures.md`,
the early `notes.md` and `implementation.md`, and the 2023 notebook was read (about 260 file
versions, March 2023 to December 2026), and each distinct idea, claim or number was looked for
in the current files. The supplement was not mined as a source. "Gone" means in neither the
main text nor the supplement. Anything that comes back is given to the author as a brief and
written in his words.

The author decides. Mark each item: **back** (and where), **supplement**, or **leave**.

**Decided 2026-12-07:** shortlist items 1, 2, 4, 5, 7, 8 and 13 (the 15 years, into I3) come
back, one brief at a time. The rest of the shortlist is undecided. Done the same day: 1 (R3),
2 (R1), 4 (Methods, "novel", with a novelty check added to `todo.md`), 5 (R4), 7 (D3, new
first two sentences), 8 (D3, "the closest being LOVD HGVS checker"), 13 (I3, "These records were up to 15 years
old"; the other three points of item 13 were not asked for). All seven are done.

**Decided 2026-12-07, second round:** back, as briefs in this order: 3, 6, 12, 13b (c. HGVS
often the only coordinates, I3) and 14. Then the main-text points from section 2, also as
briefs: PyHGVS is supported (Methods), a pointer to the era split (R2), what cleaning cannot
fix (R4), a pointer to the throughput conditions (Table 2 caption). Supplement, written by
Claude (the supplement is AI text): 15 ("Canonical transcript selection (detail)"), 16
("Benchmarking (detail)"), 17 ("String cleaning (detail)"), and for 9 the stale "(Discussion)"
pointer under Table S5 now cites `[@VariantValidator400]`. All four are in. Briefs done: 3
(I2, "Ensembl (widely used in Europe) is not supported"), 6 (R2, in the Shariant parenthesis), 12 (D2, "(including MaveDB)"), 13b (I3, "frequently c. HGVS was the only form available"), 14 (I1a, the CFTR
F508del string in brackets after "The c. form"). Section 2 points done: PyHGVS (Methods, "We also
provide transcripts to PyHGVS"), the era split (R2, a pointer only), what cleaning cannot
fix (R4, a pointer to Table S6), the throughput conditions (Methods M6, not the Table 2
caption: "This sounds more like methods"). All of the second round is done. Leave: 9 (main
text), 10, 11, 13c, 13d, 18, and the section 2 items not named above.

## 1. Shortlist: gone, and worth a decision

1. **JSON load time.** A GRCh38 RefSeq file loads in about 5 s (`benchmark.grch38_load_time_s`,
   still measured, cited nowhere). The supplement says load is excluded from the throughput
   timing and no file says what it is. In Methods and Results until 2026-11-26. Home: R3 or
   the Table 2 caption.
2. **T2T is a first for the Python HGVS libraries.** A headline claim for most of the paper's
   life (narrowed from "first HGVS resource" in June 2026 after the notes flagged an unchecked
   comparison). Left the Introduction in the August trim, Results in the November rewrite and
   the abstract on 2026-12-07 for length. The text now gives T2T counts and no claim. Earlier
   versions added that T2T alignments are absent from UTA, and that Ensembl VEP can write HGVS
   on T2T but is a standalone tool. Home: R1.
3. **Why Ensembl matters.** Two points, both gone: only 44% of putative loss-of-function
   variants agreed between RefSeq and Ensembl annotation in ANNOVAR [McCarthy 2014] (to August
   2026), and Ensembl is "widely used in research genomics and the predominant annotation
   source in Europe" (to November 2026). The paper says UTA lacks Ensembl and never says why a
   reader should care. Home: Introduction.
4. **Version substitution is a client feature.** biocommons/hgvs has no adjacent-version
   substitution with any data provider, so a UTA-backed pipeline gains nothing even though UTA
   stores several versions. This is what makes R5 a result about cdot. In Results June to
   November 2026. Home: R5 or Methods M4.
5. **VariantGrid as the source of the search corpus.** Queries came from VariantGrid-based
   clinical and research platforms [@VariantGrid], kept if they matched a broad HGVS regex.
   VariantGrid is named nowhere now and the citation is unused. Home: R4 or Methods M6.
6. **Shariant version multiplicity.** N of the M distinct transcripts in the Shariant corpus
   are cited at more than one version (`historical.n_multi_version` 1,654 of `n_unique_tx`
   3,731, private). A direct measure of churn in lab data. In Results June to November 2026.
   Home: R2, or the Introduction with item 13.
7. **Other tools answer a different question.** VariantValidator and Mutalyzer validate a
   description against the reference sequence, so an unparseable string is an error to report,
   not text to repair. It explains their low R4 numbers without calling them worse tools. In
   the Discussion August to November 2026. Home: D3 or R4.
8. **LOVD is the closest comparator.** It runs offline and needs no reference sequence.
   Current D3 says all three "involve installing tools or data, or making web requests", which
   fits LOVD only as "installing tools". Home: D3.
9. **VariantValidator 4.0.0 embeds the LOVD checker.** Since June 2026 it returns LOVD's
   ranked suggestions with its error, without applying them [@VariantValidator400]. The
   supplement keeps a count and a "(Discussion)" pointer to text that no longer exists.
   Home: D3, or fix the pointer.
10. **cdot does not validate HGVS.** It supplies transcript data and cleaning; validation
    belongs to VariantValidator or Mutalyzer. Listed as a limitation or scope statement from
    March to November 2026. Home: D3 or D4.
11. **Data currency.** A transcript version published after the last ingested release is not
    covered until the data is regenerated. A limitation from June to November 2026, dropped
    from D4 by the author. Methods M1 says how an update is made. Home: D4.
12. **MaveDB uses cdot.** The adoption census named the MaveDB variant-effect database
    [@Rubin2025] as a user of the Python data providers (November 2026). The Introduction now
    cites MaveDB only for adopting the biocommons interface. Home: D2.
13. **Lost from the abstract on 2026-12-07 for the word limit** (uncut text in `outline.md`):
    Shariant data up to 15 years old (`historical.oldest_classification_years`; I3 says "many
    years" twice); c. HGVS often the only coordinates available; UTA holds less than half of
    the RefSeq transcript versions cdot holds; the public UTA server blocked by our firewall
    (the Introduction says firewalls in general).
14. **An example HGVS string.** `NM_000492.3` or `NM_000492.3(CFTR):c.1521_1523delCTT`. The
    Introduction explains c. strings and versions without showing one (to November 2026).
15. **Gene-only lookup outside GRCh38.** MANE Select exists only for GRCh38; Ensembl canonical
    tags cover GRCh37 and GRCh38; the lookup order was MANE Select, MANE Plus Clinical, RefSeq
    Select, Ensembl canonical, then longest. Methods says a gene-only string is resolved "by
    looking up the MANE transcript" and does not say what happens on GRCh37 or T2T. Also gone:
    the caveat that the clinically preferred transcript can differ from MANE Select (the
    supplement keeps one line).
16. **How VariantValidator and Mutalyzer were scored.** VV requests routed by accession family
    and counted when the validated description matched the target; Mutalyzer counted on either
    `corrected_description` or `normalized_description`. Methods versions from August 2026
    point to the supplement for this, and the supplement does not have it. Home: supplement.
17. **Callers can restrict cleaning to a subset of operations.** An allowlist for conservative
    use; selection never reorders the pipeline (June to August 2026). Home: M3 or supplement.
18. **What bounds throughput.** With the transcript data in memory, local JSON and prefetched
    REST are both bounded by the shared engine and sequence layer and agree within 1 to 2%.
    Main says "similar speeds". Home: R3, one clause.

## 2. Supplement only, where the main text may need a pointer or a sentence

- **PyHGVS is supported.** The Introduction names PyHGVS as one of the two main libraries and
  the main text never says cdot supports it. ("Access and client libraries (detail)")
- **Ensembl resolution result.** UTA resolves 0% of the Ensembl ClinVar pairs against cdot's
  rate, and RefSeq is at parity on current versions. Main only counts Ensembl transcripts.
  The 818-pair sentence was a deliberate cut. ("Current-version ClinVar check")
- **Era split of the submitted strings.** cdot vs UTA for 2008-2015, 2016-2020, 2021-2026:
  the strongest evidence that the gap is historical depth. ("Transcript versions cited in
  ClinVar submissions")
- **Submitter attribution of what cdot lacks.** A few submitters, one large lab, mostly
  lab-made alignments: why the remaining gap is not an ingest gap. (same section)
- **What cleaning cannot fix.** Over half of the residual is incomplete or reference-less,
  about a quarter fixable, the rest valid HGVS the grammar rejects. R4 no longer says there is
  a ceiling. ("Residual errors", Table S6)
- **How well the structure check predicts drift.** Share of drifting pairs it flags and share
  of structure-unchanged pairs preserved. Once called "the pivotal result"; main R5 keeps
  only the cross-build identity. ("Version-substitution safety gate detail")
- **The validation failure that led to the blocklist.** Two accepted substitutions moved a
  coordinate, both on one transcript re-aligned to a different locus; the count is now 0. The
  supplement describes the remedy, not that validation found it.
- **Throughput conditions.** Load, prefetch and warm-up are untimed, and SeqRepo's
  file-descriptor cache must be on or every backend is capped under 200 HGVS/s. Needed to
  read Table 2. ("Throughput measurement detail")
- **How a "fix" was scored for the other tools.** Exact string match to the target, LOVD
  top-1. Main gives the percentages only. ("LOVD head-to-head scoring detail")
- **The unit of the submitted-string corpus.** First transcript expression per SCV, collapsed
  to unique (AlleleID, string). Main says "unique pairs". ("Submitted-string corpus
  construction")
- **NCBI's historical transcript-alignment file (RS_2024_08).** A distinct source behind the
  coverage count; R1 credits only "every archived RefSeq release". ("Data sources and
  generation (detail)")
- **Why genome sequence in place of RefSeq sequence is tolerable.** Variants are usually
  called against a genome-mapped alignment. D4 states the risk without this. ("RefSeq
  transcript sequence and `FastaSeqFetcher`")
- **Limitations kept only in the supplement:** valid HGVS the biocommons grammar does not
  parse; the full-ClinVar check is dominated by a few large labs on current versions; Ensembl
  accuracy rests on a small test set (Table S4 caveat, Table S6, Table S8).

## 3. Gone, minor (listed for completeness)

Motivation and background: ACMG/AMP guidelines assume reliable HGVS conversion; ClinVar holds
more than 3 million variants from more than 2,800 organisations; 65% ANNOVAR/VEP and about 85%
ANNOVAR/SnpEff agreement; why T2T matters (about 200 Mbp absent from GRCh38, pangenome);
"cdot is to transcript coordinates what SeqRepo is to sequences" and the 1300x comparison;
"Complete Dict Of Transcripts" (removed on purpose, June 2026); Hart 2015 citation;
hgvs-weaver as an interface implementer; PyHGVS and UCSC RefGene; "importers" as a second
entry point for bad strings; Shariant being continually updated; MANE covering more than 97%
of protein-coding genes; "first" claims for canonical selection and for the TARK provider.

Methods detail: cleaning order and its reasons; the valid `NM_...(GENE):c.` form left alone;
`WARNING` severity and opt-in raising; I/D inversion in the gap conversion with the example
string; REST returning all builds in one response; `ChainedSeqFetcher` order reversible;
parser class names; "from the earliest archived annotation releases"; which release counts as
current for version age; why drift is measured only on multi-version accessions; why the era
split was made (a flat draw is recency-biased).

Results detail: full-scale REST run (about 83 min after warming 21,277 transcripts in 6 s,
dropped because the two runs had different cache conditions); hot vs cold cache repeats
within 1%; prefetch under a second; why prefetch works; why UTA is slower per lookup; UTA
"does hold several versions"; SCV count before collapsing; unique-string count of the
cleaning residual; unweighted injection and LOVD rates; a rule of thumb that 5' coding
variants are safer to substitute; "cdot stores the alignment, not the sequence".

Discussion: ClinGen Allele Registry [@Pawliczek2018]; architecture of VariantValidator and
Mutalyzer; what each repairs; why LOVD misses free-text damage; TransVar; Ensembl REST and
TARK asides; VariantValidator could use cdot as a backend; shared transcript data layer
(15 to 56% annotation disagreement); automated regeneration; VEP-compatible releases;
pangenome readiness; thin clients and AI agents; JSON as a general gene reference and
pyreference (see the runbook's "To add" note on general annotation and agents); adoption
count as a lower bound; ferro-hgvs detail; the two-corpora contrast; the closing design
principle (old D6).

Figures never made or removed: coverage bar chart; ClinVar resolution chart with a GRCh37
split; speed bar chart; MANE workflow; biotype breakdown; cumulative NM_ versions by RefSeq
release year (Table 1's "in latest release" column is the stand-in); genes in T2T absent from
GRCh37/38; histogram of preserved fraction per version change; PyHGVS path in Figure 1.

Planned and never delivered: a feature table against VariantValidator, VEP, TARK and
TransVar; ClinVar resolution by build; MANE coverage with a BRCA2 example; JSON file sizes.

## 4. Retracted on purpose: do not restore

- **Alignment gaps as a cdot result** (Münz 2015, 32% BRCA2; PyHGVS gap support; VEP not
  applying gaps, "R1b"). Removed on feedback: applying gaps is the downstream library's job.
- **Version-removal ablation.** Superseded by the ClinVar substitution validation.
- **Aggregate cdot vs UTA rate on a mixed sample.** Withdrawn as not like for like.
- **"Roughly 30x faster than local UTA"** and **"four orders of magnitude above public UTA".**
  Replaced by controlled, like-for-like measurements (about 4x, and remote vs remote).
- **"REST effectively matched local at full scale".** Different cache conditions.
- **"T2T contributes N transcripts with no GRCh37/38 equivalent."** Wrong: many exist on
  GRCh37/38 and are counted as additional alignments. Current R1 "Adding T2T brings in N"
  could be read the old way.
- **"A structure match guarantees every coding position maps to the same coordinate."** Became
  "necessary but not sufficient" once the gap, UTR and re-placement cases were found.
- **"UTA has no adjacent versions to fall back to."** UTA stores several versions (see
  shortlist 4 for the correct form).
- **"Mutalyzer errors are attributable to missing transcript data"** and "133 million
  descriptions". Corrected to about 26 million unique descriptions.
- **"Ensembl REST serves only the latest version of each transcript."** Softened in November
  2026; check before using.
- **"Validate versus repair" as cdot's difference.** D3 now says the other tools repair too.
- **CDS phase and ribosomal frameshifts not modelled** (issue #76). No longer true: #76 is
  closed and the data models ribosomal slippage.

## 5. Errors found in the current text along the way

**Fixed 2026-12-07**, all but two. The stale pointers and the "Supplementary Methods"
self-references now name the subsection. "Version substitution (detail)" and the Figure 1
box and legend describe `fix_hgvs(version_fallback=...)` and `resolve_transcript_version()`,
as the code does (a checked substitution is applied with a warning, not left to the caller).
The Ensembl sentence says which releases are GRCh37 (82, 85, 87, which was right) and which
GRCh38 (81 to 116). Table S6 says 0.2.37 is the client and 0.2.36 the data. The injection
control no longer calls itself a guarantee the main text depends on. Each duplicated passage
is kept in one place with a pointer from the other. `[@Pawliczek2018]` and `[@VepHgvsGaps]`
were removed from `references.bib`; `[@VariantGrid]` and `[@VariantValidator400]` are cited
again. Not fixed: the "..." rows of Tables S1 and S2 (need per-release counts from the
pipeline), and a new finding, that the RefSeq release counts in Supplementary Methods include
the UTA and historical-file entries (both on `todo.md`).

- Table S5 note ends "(Discussion)" for VariantValidator embedding LOVD suggestions; the
  Discussion no longer mentions it.
- Table S4 caveat cites "the R2 per-source split"; it is now in Supplementary Results,
  "Current-version ClinVar check".
- Table S6 says the non-HGVS queries "are excluded (Results)"; also now Supplementary Results.
- Table S5 says "under the scoring rule in Methods"; main Methods no longer states one.
- "Version substitution (detail)" and "Benchmarking (detail)" cite "Supplementary Methods"
  from inside Supplementary Methods.
- Main Methods describes substitution as `fix_hgvs(version_fallback=...)`; the supplement and
  the Figure 1 legend describe a separate helper, `get_best_transcript_version()`, "never
  applied automatically".
- Table S2 lists GRCh37 Ensembl releases "82, 85, 87" while the text says 81 to 116. Tables S1
  and S2 still have "..." rows (already on `todo.md`).
- The supplement's code example and Table S3 use data 0.2.36 while Table S6 says cdot 0.2.37.
- The injection control calls zero regressions the guarantee "on which the production result
  depends"; main R4 no longer mentions that control.
- Duplicated passages inside Supplementary Methods: `FastaSeqFetcher` and RefSeq, accession
  prefix repair, the substitution check, the submitted-string corpus, LOVD scoring, and
  throughput each appear twice (already noted in the runbook as needing tidying).
- `[@VariantGrid]`, `[@Pawliczek2018]`, `[@VariantValidator400]` and `[@VepHgvsGaps]` are in
  `references.bib` and cited nowhere.
