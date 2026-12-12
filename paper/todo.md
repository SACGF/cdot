# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## For the author

- Abstract: Motivation and Results were 156 words before the edits of 2026-12-12, which
  added about 5. The author guidelines recommend a maximum of 150
  (`bioinformatics_submission_guide.md`). Trim after the item 1 and item 3 edits.
- Score the main text on Pangram again. It scored 100% human on 2026-12-09, and every
  section has gained sentences he typed since.
- Read the reworked supplement.
- He does not mind "x" ("7.3x", "830x") and "vs" and will let the journal's editor change
  them.
- Author list. Given by him on 2026-12-12, in this order, and checked against the Shariant
  paper (Tudini 2022, author list from Europe PMC):
  David M Lawrence, Emma Tudini, James Andrews, Thomas Litster, Chung Hoow Kok,
  Hamish S Scott, Amanda B Spurdle.
  - Spurdle is "Amanda B Spurdle" in the Shariant paper (he typed it without the B).
  - Litster and Kok are not authors of the Shariant paper, so their names are as he gave
    them and are not checked.
  - Tudini and Spurdle: QIMR. The Shariant paper has "Population Health, QIMR Berghofer
    Medical Research Institute, Brisbane, QLD 4006, Australia".
  - Adelaide affiliations as he gave them: (1) Centre for Cancer Biology, Adelaide
    University and SA Pathology, Adelaide 5000, Australia; (2) Data and Bioinformatics
    Innovation, Department of Genetics and Molecular Pathology, SA Pathology, Adelaide
    5000, Australia; (3) Department of Genetics and Molecular Pathology, Centre for Cancer
    Biology, SA Pathology, Adelaide 5000, Australia. Scott is 1 and 3. Lawrence, Andrews, Litster and Kok are read as
    having all of 1, 2 and 3 (his paste listed the 3 under "Dave, James, Thomas, Chung
    are"); confirm with him. The Shariant paper writes "Adelaide, SA 5000, Australia".
  - Corresponding author: David M Lawrence (2026-12-12), email filled in `abstract.md`.
    He asked whether that is fine for a less senior author; it is common for the author
    who did the work, and worth confirming with Scott and Spurdle. Nobody outside the
    group is on his list. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
  - The paper has no author block yet; add one to the build when the list is final.

## Review of 2026-12-11

He answered all 10 items on 2026-12-12. The text edits that needed no new number were
applied that day (what he typed is in `rewrite/outline.md`, "Review edits of 2026-12-12").
The runs and new facts are SACGF/cdot_private#4, on the agent VM. What is left:

Waiting on cdot 0.2.42 (#318, `fix_hgvs()` renamed `clean_hgvs_with_transcripts()`, on
`main` since 2026-12-12 as c98dc59; the release to PyPI is his to make, and #318 his to
close):

- The paper cites 0.2.42, Zenodo archives 0.2.42, and the long passes of cdot_private#4
  run on it.
- `paper/scripts/benchmark_resolution.py`, `resolve_clinvar_pass.py` and
  `aggregate_clinvar_submitted.py`, the Snakefile docstring and `PROVENANCE.md` still say
  `fix_hgvs`. Change them once the scripts run on 0.2.42 (on 0.2.41 the new name does not
  exist).
- Figure 1B (the SVG) still shows `clean_hgvs()`. The caption says
  `clean_hgvs_with_transcripts()`. The drawing is his to change, or to tell an agent to.
- Methods needs a few words from him saying the synthetic set went through `clean_hgvs()`
  with no transcript data. Confirm which function the production corpus run used
  (Table 3's last row needs a provider).

His sentences, to bring to him one at a time with the numbers. The numbers exist now,
measured on cdot 0.2.41 on 2026-12-12; the final re-measure on 0.2.42 may move a last
digit, so the sentences use facts and can be typed before it:

1. ClinVar submitted-string comparison. Both passes re-run with
   `ChainedSeqFetcher(SeqRepo, FastaSeqFetcher)`, so "The HGVS engine and sequence source
   were held consistent" covers this test and no FASTA vs SeqRepo sentence is needed.
   Still to write, placement agreed: in Methods (Evaluation) that the test is of
   transcript versions with no cleaning or substitution on either side; in Results a
   clause that UTA is the latest release (December 2024) against October 2026 ClinVar; in
   the supplement (AI text) where the unmatched pairs come from, why UTA is lower on
   2021-2026 (not UTA's age: pairs first submitted in 2024 and 2025 that cite older
   versions, see item 8 for the corrected cause), and that the "residual 0.7%" and Table S8
   are what is left after cleaning and substitution rescued 1,471 more. The supplement
   already says both passes read sequence from SeqRepo, then the genome FASTA.
2. Coverage: applied. He typed the sentence with UTA at 391,352 and 1.9x. The VM found
   that 391,352 includes 89,126 T2T alignments, so the sentence now uses the facts for the
   same builds on both sides: 744,570 vs 302,226, 2.5x. He has been told; he may want to
   reword, since he chose 1.9x as the conservative number.
3. Throughput. The prefetch row is timed end to end with the `prefetch()` call in it (his
   reason: prefetch is a bulk pass done in a loop, the JSON load is a one-off, so the JSON
   row stays). "Using batch prefetching, cdot REST ran at similar speeds to local JSON"
   will need retyping. Methods needs his sentence on where the client and servers were
   (client and cdotlib.org origin both in the ARDC Nectar Research Cloud, Adelaide,
   cdotlib.org behind Cloudflare), with the measured round-trip times and round trips per
   conversion. Re-check "2 orders of magnitude" in the abstract. Results gets the file
   size and loaded memory beside the load time. Measured on 2026-12-12 from the agent VM
   (Nectar, Adelaide zone), to give him with the sentences:
   - Table 2: public UTA 0.08 HGVS/s (was 0.11, the public server was slower that day),
     local UTA 185, REST 106, REST with prefetch 592, local JSON 739. REST is 1,341x public
     UTA and prefetch 7,472x, so "2 orders of magnitude" holds.
   - cdotlib.org: 8.7 ms per request on an open connection, 0.77 requests per HGVS (one
     per distinct transcript), 0.002 with prefetch (1 request per 500). Requests do leave
     Nectar: they go to Cloudflare's Adelaide edge (1.8 ms away) and back to the origin.
   - Public UTA: an AWS us-west-2 address, 172 ms per round trip, 3.24 queries per HGVS
     (local UTA 3.06). That is 0.56 s of about 12.6 s per HGVS, so distance is not what
     makes public UTA slow; the server's time per query is. The REST row is the reverse,
     about 70% round trip.
   - File and memory: `cdot-0.2.40.refseq.GRCh38.json.gz` is 77.1 MB on disk and
     `JSONDataProvider` holds 2.55 GB once it is loaded (load 6.1 s).
4. Version substitution. Results: how many moved pairs the check caught (n and %) and how
   many unmoved pairs it refused. Move "we believe we are the first to quantify" from
   Methods to the Discussion with a sentence on what was found. Mention the analysis in
   the last paragraph of the Introduction.
5. VVTA: 2 sentences from him in the Introduction, after the UTA drawbacks paragraph and
   before "cdot was split out of", with the alignment count and why it is not benchmarked.
   The VM also reports whether VVTA can be a biocommons provider, for discussion (see the
   decisions below). The count is `vvta_alignments.total_count`, 670,239: 327,263 RefSeq
   and 342,976 Ensembl, GRCh37 and GRCh38, no T2T. How VVTA is built (a UTA database
   VariantValidator kept loading: RefSeq by alignment, Ensembl parsed from the annotation)
   is in SACGF/cdot_private#1; it is read from the database, VariantValidator publishes no
   build description.
8. Figure 2 is in `figures.md` (grouped bars by first-submission year, from
   `clinvar_submitted_by_year.csv`), with an AI caption for him to read. The Results
   pointer "see Supplementary Results for submissions by date range" changes to Figure 2
   with his say on the wording. The explanation of the UTA dip changed when it was checked
   on the new tables: about 77% of the pairs UTA misses in 2024 and 2025 cite a version UTA
   holds but aligns to GRCh37 only, and about 22% a version it does not hold. "Old versions
   it never had" (item 1 above, for the supplement) is true of the 22% only. One laboratory
   accounts for 53% of the submissions citing those versions (cdot_private#4). The
   supplement's by-date-range text and its claim ("UTA by era", `supplementary.claims.toml`)
   were written with the old explanation: make them agree with the caption, and decide
   whether the supplement keeps a by-era table now that the figure shows it.
9. Discussion limitations: his sentences for human only (other species as a future
   direction) and that the private corpora cannot be reproduced.

To tell him or ask him:

- Decisions from the agent VM's runs (SACGF/cdot_private#4, 2026-12-12):
  - Prefetch sentence. With the `prefetch()` call timed, the row is 592 HGVS/s against 739
    for local JSON, 20% lower, so "Using batch prefetching, cdot REST ran at similar speeds
    to local JSON" no longer holds and its claim fails. He retypes it; the new
    `benchmark.csv`, the Table 2 row label and the supplement's "what is timed" paragraph
    go in with it (see Numbers).
  - VVTA. It works through stock biocommons HGVS with no code (`uta.connect()` on the
    restored `vvta_2025_02`), and on the committed 500 submitted pairs it matched 98.8%
    against UTA's 79.2%, close to cdot. A reader who knows VVTA will ask why it is not in
    the comparison. Decide: benchmark it (the submitted pass runs on it by changing
    `UTA_DB_URL`, 2 to 3 hours with 8 workers, plus a Table 2 row), or keep it out and have
    the 2 Introduction sentences say why. It has 670,239 alignments, no T2T, and ran about
    4.5x slower than UTA locally. cdot's total is 3.4x VVTA's, and on RefSeq GRCh37 +
    GRCh38 it is 744,570 vs 327,263, 2.3x. VVTA holds versioned Ensembl (342,976), which
    UTA does not, so what the Introduction says against UTA (missing historical RefSeq, no
    versioned Ensembl) is not true of VVTA and his sentences should not imply it. With
    VariantValidator's own SeqRepo the probe was 99.6%. If it is benchmarked, it is a
    third column in Results (submitted pairs), a third series in Figure 2, a Table 2 row,
    and a Methods clause; the probe is 500 pairs and is not a result to cite.
  - "2 orders of magnitude" in the abstract. REST is now 1,341x public UTA, 3 orders. The
    public UTA rate was 0.11 HGVS/s on 2026-11-03 and 0.08 on 2026-12-12, so the ratio
    moves by a third with the day the public server is measured. Decide: keep "2 orders"
    (true on both days), and whether Methods or the Table 2 caption gives the date of the
    public UTA measurement. The Introduction quotes the rate as a fact, so it will read
    0.08 once the new `benchmark.csv` is committed.
  - Version-removal ablation. The VM's read is to cut the rule: as built it cannot fail
    (see Numbers), and `validate_safe_versions.py` already measures substitution on real
    versions. Decide: cut, or have it rebuilt on pairs that cite old versions.
  - Moved counts for review item 4. "4.5% moved" (887 of 19,787 RefSeq pairs, 253 of
    12,377 Ensembl) is counted on the single-build GRCh38 files, and the check's counts
    (863 moved and all refused, 6 of 18,359 unmoved refused; Ensembl 215, and 102 of
    10,146) on the all-builds files. Put in one Results sentence they have 2 denominators.
    Decide: leave as is, or take both from one file.
- "We measure only whether the HGVS could be parsed..." is present tense in a past-tense
  paragraph. Left as typed.
- Introduction: "collecting as many historical transcript versions as possible" still
  says "historical" for transcript versions. It was missed when the words were agreed
  ("non-current" where counted, "legacy" in the motivation).
- Introduction "We found 10 public GitHub repositories via a search": not checked whether
  the 10 (`n_interface_implementers`) or the 59 (`n_interface_projects`) is the count that
  follows from "being adopted by a number of other tools".
- The `lovd_comparison` facts file keeps its name (a rename was asked for and withdrawn).
- The genome-mismatch sentences he typed for Methods were checked against the code: the
  record comes from the RefSeq GFF3 (notes and `exception` values; Ensembl has none), and
  the warning is Python's default once per message, so once per transcript. Both hold.
- Affiliations: confirm that Lawrence, Andrews, Litster and Kok each have 1, 2 and 3, and
  whether the addresses take "SA" ("Adelaide, SA 5000, Australia").

## Supplement

- Not checked against sources: "the live database gave the same rates" (UTA), the
  vvta_2025_02 and VariantValidator 4.0.0 statements, the Table S6 model names and dates,
  "tens of gigabytes" for the VCV XML, the pair sets holding a higher share of Ensembl than
  ClinVar.
- `validate_safe_versions.py`, which gives the potential substitution numbers in Results, is
  not described in the supplement.
- Fill the `...` rows of Tables S1 and S2.

## Numbers

The numbers are from a complete run on 2026-12-10: cdot 0.2.41, data 0.2.40 and ClinVar
2026-10. Its pass tables are in
`/data/clinvar/2026-10/remeasure-2026-12-09/cdot-0.2.41_data-0.2.40/` and the release files
it read are in `/data/cdot/data_v0.2.40/`. The published merged files hold the same JSON in
different gzip bytes, so compare by the uncompressed checksum (`SHA256SUMS.uncompressed`).
The config for the next run, on the released package (`/data/cdot/venv-cdot-0.2.41`), is
`/data/clinvar/2026-10/remeasure-data-0.2.40-client-0.2.41.yaml`, and the re-measure is
`snakemake -s paper/Snakefile remeasure` (`README.md`).

- Nothing counts how many of the variant summary's names are at the current transcript
  version, which Results states ("preferred name" sentence).
- The per-entry numbers in `PROVENANCE.md` still describe the measurement before the
  2026-12-07 tables. Update them from the 2026-12-10 run.
- Table 2 was measured again on 2026-12-12 (every row, cdotlib.org on data 0.2.40, the
  `prefetch()` call timed in its row, round trips recorded), but the new `benchmark.csv` is
  not committed: prefetch end to end is 592 HGVS/s against 739 for local JSON, so the
  claim behind "ran at similar speeds to local JSON" fails and breaks the build. The file
  is `/data/clinvar/2026-10/remeasure-2026-12-09/benchmark-2026-12-12.csv` on the agent VM.
  It goes in with the retyped sentence, the Table 2 row label and the supplement's "what is
  timed" paragraph. The numbers are in SACGF/cdot_private#4. That file was written before
  the file size and loaded memory facts were added to the script (77.1 MB and 2.55 GB,
  measured by hand with the same function), so `benchmark.csv` needs one more run of the
  `benchmark` rule, alone on the machine, before it is committed. The supplement's
  throughput paragraph then also says which file is loaded and how memory was measured
  (resident set size after the load minus before, in a process of its own). When the
  author's sentences cite the new facts, remove their patterns from `[lint] unused_ok` in
  `paper.toml` (lint lists the patterns that match nothing).
- The final re-measure, on cdot 0.2.42 once it is on PyPI: make
  `/data/cdot/venv-cdot-0.2.42` and a config with `expect_cdot: 0.2.42` from
  `remeasure-data-0.2.40-client-0.2.41.yaml`, rename `fix_hgvs` in the scripts (above), and
  run `remeasure` from a new worktree. The UTA submitted pass does not depend on cdot, so
  its table of 2026-12-12 can stay (`--rerun-triggers mtime`). The pass tables of before
  the sequence-source change are kept as `submitted_pass_uta.seqrepo-only.csv` and
  `submitted_pass_cdot.fasta-only.csv` and can be deleted after that run. The drivers of
  2026-12-12 are `/data/clinvar/2026-10/run-benchmark-2026-12-12.sh` and
  `run-remeasure-2026-12-12-cdot_private-4.sh`, worktree
  `/data/cdot/paper-remeasure-worktree-2026-12-12`.
- UTA's 391,352 includes 89,126 T2T alignments. Its GRCh37 + GRCh38 count is 302,226, so
  the RefSeq-only sentence of review item 2 is 744,570 vs 302,226, 2.5x
  (`coverage.refseq_grch37_grch38_count`, `uta_grch37_grch38_count`,
  `refseq_grch37_grch38_fold`), not 391,352 and 1.9x.
- Both submitted passes were run again on 2026-12-12 with sequence from SeqRepo, then the
  genome FASTA (review item 1). UTA did not change by a row, cdot matched 15 more pairs,
  and the rates stay 99.2% and 81.9%.
- `versions.csv` holds the versions the 2 ClinVar passes ran with. The benchmark, cleaning
  and version stability scripts do not record theirs.
- The version-removal ablation of `get_best_transcript_version()` is not reported. He
  does not think it is needed (2026-12-12). It is added to the pipeline
  (`benchmark_resolution.py`'s degraded mode, counts as facts kept under `unused_ok`,
  task 8 of cdot_private#4). After the next full run, show him the output and he decides
  whether it goes in the supplement or is cut from the pipeline. First result
  (`version_removal.csv`, 476 pairs): the safety check refuses all 476, because it has no
  structure for a version that does not exist, and with substitution forced all 476 match.
  The pairs cite the current version, so the nearest version is the one that was removed,
  and the test cannot fail.
- The RefSeqGene file of `data_v0.2.40` was not compared with 0.2.39.

## Follow-ups outside the paper

- `NM_001100631.1` (PRAMEF22) is a second example for BRL-BCM/Allele-Registry#9: ClinVar
  and the Allele Registry place its variants on the paralogue PRAMEF18. It could be added
  to that issue.
- Whether a transcript aligned over 40% of its length (`NM_001100631.1` on GRCh38, last exon
  only) should resolve at all is a data question, and has no issue yet.

## Before submission

- From the Bioinformatics author guidelines (read 2026-12-12). They give no format for
  author names or affiliations. They do require: an ORCID iD for the submitting author;
  CRediT contributor roles for every author, supplied at submission; a conflict of
  interest declaration for all authors; a data availability statement; funding with grant
  numbers; and disclosure of AI use in the cover letter and in Methods or
  Acknowledgements, "documented with sufficient details in the supplementary materials"
  where it produced text, figures or other content (the supplement, the figure and table
  captions and the analysis code here). A web server must be HTTPS, have its URL in the
  manuscript and be supported for at least 3 years after publication. None of these
  statements is in the paper yet. To write, each needing facts from him:
  - Title page: the author block with affiliations, the corresponding author, ORCID iDs
    (his is on the Shariant paper's record; the others to collect).
  - Author contributions as CRediT roles, one line per author.
  - Funding (funders and grant numbers), Conflict of interest, Acknowledgements (the NCBI
    RefSeq, Ensembl and biocommons teams).
  - Data availability. The draft in `bioinformatics_submission_guide.md` covers the data
    files; add the code, the ClinVar inputs, and that the search and Shariant corpora are
    private with aggregate counts in the repository.
  - AI use: what was used for what (the supplement, the captions other than Table 1, the
    analysis code and the pipeline were written with Claude; the main text is his), in
    Methods or Acknowledgements, with the detail in the supplement and a line in the
    cover letter.
  - The cover letter (checklist in `bioinformatics_submission_guide.md`), with suggested
    reviewers.
  - Co-authors: send them the draft, get agreement to submit and to him as corresponding
    author (Scott and Spurdle first).
- Length: Original Paper, 7 pages, about 5,000 words. The main text is about 3,500 words
  with 2 figures and 3 tables before the sentences still to come. Count again
  (`vibepaper wordcount`) after them.
- `vibepaper` 0.13.0 needs Python 3.11 or later (`tomllib`), and the repo `.venv` on his
  laptop is 3.10, so lint and check do not run there. They were run from a 3.11 venv on
  2026-12-12. Either move `.venv` to 3.11+ or say so in `README.md`.

- Archive `data_v0.2.40` and the `v0.2.42` code on Zenodo, and fill the `[Zenodo DOI]`
  placeholder in `abstract.md`.
- Order of the last steps: release 0.2.42, final re-measure on it (see Numbers), his
  remaining sentences and the held `benchmark.csv` in, abstract trimmed to 150 words,
  Pangram, co-authors read it, Zenodo, submit.
- Delete `rewrite/outline.md` once the paper is submitted (and the line in `AGENTS.md` that
  points to it).
- `slides/make_deck.py` still says "Parse with HTSeq"; the build has not used HTSeq since
  #289 (2026-12-02).
- The Snakemake reference (`Molder2021` in `references.bib`) was written from memory on
  2026-12-11. Check it against the paper.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
