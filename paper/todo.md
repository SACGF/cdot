# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## For the author

- Abstract: Motivation and Results are 156 words. The author guidelines recommend a maximum
  of 150 (`bioinformatics_submission_guide.md`). Deferred on 2026-12-11: trim after the
  abstract edits of review items 1 and 10, which change the count.
- Score the main text on Pangram again. It scored 100% human on 2026-12-09, and every
  section has gained sentences he typed since.
- Read the reworked supplement.
- He does not mind "x" ("7.3x", "830x") and "vs" and will let the journal's editor change
  them.
- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams. Deferred on
  2026-12-11. Still to answer: which Shariant people and their order, whether to invite a
  biocommons/hgvs maintainer and a clinical collaborator, and the corresponding author.

## Review of 2026-12-11

Scope agreed with the author after a read-through. He applies these in his own words.
Going through them one at a time with him: item 1 has been presented and is waiting for
his answers, items 2 to 10 have not been presented.

Answers so far (2026-12-12). He answers every item first, and the edits and runs are done
after the last one.

- Item 1: placement agreed as suggested. The sequence source is made the same on both
  sides instead of explained: both submitted passes run with
  `ChainedSeqFetcher(SeqRepo, FastaSeqFetcher)` (needs a script change so the UTA provider
  takes the chain, a check that it does not repeat the 85% `no_data` artifact noted in
  `benchmark_resolution.py`, then both passes and the aggregate facts re-run). The Methods
  point about FASTA vs SeqRepo is dropped, and "held consistent" then covers this test.

- Item 2: the RefSeq-only comparison is GRCh37 + GRCh38 without T2T: 744,570 vs UTA's
  391,352, 1.9x. As typed on 2026-12-12, replacing the first sentence of Results,
  Transcript coverage and adding the second (numbers to become facts): "cdot has
  2,258,107 total alignments compared to 391,352 in the 2024 UTA release, 5.8 times as
  many. Only counting RefSeq GRCh37 and GRCh38, cdot provides 744,570 compared to UTA with
  391,352, 1.9x as many." Record it in `rewrite/outline.md` when applied. Check what
  UTA's 391,352 counts (if it holds Ensembl or other-build alignments, tell him, since
  the second sentence uses it as a RefSeq GRCh37 + GRCh38 number). To do: a fact for the cdot RefSeq GRCh37 + GRCh38 total and its
  ratio in the coverage script, and confirm from the UTA dump that it has no T2T
  alignments.

- Item 3, prefetch row: the `prefetch()` call is timed as part of the row (end-to-end),
  replacing the 723 HGVS/s that left it out ("it was a mistake to separate them", it only
  tested HGVS maximum throughput). To do: benchmark script change, REST rows re-run on
  data 0.2.40, the 6,611x ratio and `rest_prefetch_vs_local_diff_pct` recomputed, Table 2
  row label, the supplement's "what is timed" paragraph. His sentence "Using batch
  prefetching, cdot REST ran at similar speeds to local JSON" will need retyping once the
  new number is known.

- Item 3, JSON row: stays as is, load time reported separately. His reason: prefetch is a
  bulk pass done in a loop, again and again, in more efficient batches, and the JSON load
  is always a one-off.

- Item 3, client location (facts from him, 2026-12-12): the benchmark client and the
  cdotlib.org server were both in the ARDC Nectar Research Cloud in Adelaide, Australia.
  cdotlib.org is behind Cloudflare, so he is not sure whether requests leave Nectar and
  come back. Decided: disclose and measure. Methods says where the client and both
  servers were (his sentence). The benchmark records the round-trip time to cdotlib.org
  and to public UTA and the number of round trips per conversion for each, as facts.
  Run this on the agent VM during the full run, not on his laptop. No second client
  location. Re-check "2 orders of magnitude" in the abstract against the new numbers.
  Prefetch pays distance once per batch, which the paper could say.

- Item 4: no choice open. Compute the refused-but-unmoved fact in the run, then bring him
  the sentences to type (Results n and %, the Discussion move, the Introduction mention).
- Item 5, VVTA: his 2 sentences go in the Introduction, after the UTA drawbacks paragraph
  and before "cdot was split out of". The number is a `count()` of alignments in VVTA:
  the agent VM downloads and restores the dump and counts. He thinks hooking VVTA up to
  biocommons is not trivial and it is not offered as that, but it is worth a look and a
  discussion. The agent VM's work (the re-runs, the round-trip measurements, the VVTA
  restore and count, the new facts) is SACGF/cdot_private#4, raised 2026-12-12. Add to it
  when a later answer needs a run.
- Item 5, TARK: already done, Methods has "which reads from Ensembl's official transcript
  archive, TARK".

1. ClinVar submitted-string comparison (abstract, Results). The facts now score cdot on the
   string as submitted, the same as UTA (99.2% vs 81.9%, was 99.3% after `fix_hgvs()`).
   Still to write:
   - say the test is of transcript versions, with no cleaning or substitution on either side;
   - cdot used the genome FASTA for sequence and UTA used SeqRepo;
   - where the unmatched pairs come from (mostly versions aligned only to a patch or alt
     scaffold);
   - UTA is the latest release (December 2024) against October 2026 ClinVar, and say why it
     is lower on 2021-2026 than on 2016-2020. Cause checked on 2026-12-11 from the pass
     tables: it is not UTA's age. No UTA miss in any year is a version newer than UTA's
     newest for that transcript, every miss is an older version UTA never had. The drop is
     in pairs first submitted in 2024 (77.0% of 1,140,887) and 2025 (81.3% of 1,209,370),
     against 86.4%, 94.0% and 94.7% for 2021 to 2023 and 87.3% for 2026. The 2024-2025
     misses are old versions of common clinical genes (eg `NM_000251.1`, `NM_000548.3`)
     over 5,517 transcript versions. Which submitters they come from was not checked;
   - the supplement's "residual 0.7% after cleaning and version substitution" and Table S8
     now sit beside an as-submitted 99.2%, so 99.2 + 0.7 does not make 100. Say that the
     residual is what is left after `fix_hgvs()` rescued 1,468 more. The supplement is AI
     text, so an agent can make this edit once he says to.
   - Suggested placement, not yet agreed: the first 2 points in Methods (Evaluation), the
     unmatched pairs and the by-year explanation in the supplement with a pointer, the UTA
     release date as a clause in Results.
2. Coverage. 5.8x stays. Add one sentence with the RefSeq-only comparison (about 933k vs
   391k, 2.4x). Needs a fact for the cdot RefSeq total.
3. Throughput.
   - "2 orders of magnitude" stays in the abstract.
   - The Introduction keeps 0.11 HGVS/s and loses the "(Table 2)" reference.
   - Say in the main text that the prefetch row leaves out the prefetch call (or give its
     time), which only the supplement says now.
   - Say where the client was relative to cdotlib.org and the public UTA.
4. Version substitution. Not in the abstract (a minor feature).
   - Results: how many moved pairs the check caught (n and %), and how many pairs that did
     not move it refused (n and %). The second needs a new fact from
     `compute_version_stability.py`.
   - Move "we believe we are the first to quantify" from Methods to the Discussion, with a
     sentence on what was found.
   - Mention the analysis in the last paragraph of the Introduction.
5. VVTA and TARK. 2 sentences on VVTA (Introduction or Discussion): a rough alignment
   count from the local `vvta_2025_02`, and why it is not benchmarked (a Postgres dump to
   install like UTA, no public database, the VariantValidator web API is rate limited).
   One clause introducing TARK where `EnsemblTarkDataProvider` is listed.
6. Methods, Evaluation. Split the paragraph to follow the 4 Results subsections. Describe
   the variant summary set. Give the Shariant corpus its size where it is introduced. Say
   the search corpus is private once. "ClinVar GRCh38 version 2026-10" reads oddly.
7. Cleaning.
   - One sentence: the private corpus has no source of truth, so parsing is the measure.
   - Give cdot's score on the synthetic set beside the other tools (100%, by construction).
   - Reword "In the unfair comparison to benchmark other tools".
   - `fix_hgvs()` or `clean_hgvs()`: the text, Table 3 (its last row needs a provider) and
     the Figure 1 caption should agree.
   - The Introduction says the strings were "often" invalid; 91.7% parsed as entered.
8. Figure 2: cdot vs UTA by submission year, with 2008-2015 as one bucket (the single
   early years are small) and n under each bar. Needs a per-year count from the existing
   pass tables (`aggregate_clinvar_submitted.py`) and a figure script.
9. Discussion.
   - Reorder the last paragraph (adoption, general use, llms.txt, GTF parsing).
   - Cut or shorten the Claude prompt anecdote (one prompt).
   - "It is best to do this when you have something to check against": which "this".
   - The warning when a RefSeq transcript differs from the genome is first mentioned here.
     Introduce it in Methods.
   - Limitations to add: human only, the private corpora cannot be reproduced, file size
     and memory of the local JSON.
10. Consistency.
    - Table 1's column is "Transcript versions", the text says the counts are alignments,
      and the total row is "Total alignments".
    - One name for T2T / T2T-CHM13v2.0, and one for legacy / historical / non-current /
      superseded.
    - Abstract: "35 RefSeq GFF3, 41 Ensembl GTFs" needs an "and" and leaves out UTA as a
      source. Motivation changes to the past tense about "users" with no context.
    - Introduction: "We found 10" (10 what). "Converting between different genome builds"
      is listed as a problem cdot solves, and the Discussion says Shariant does the liftover.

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
  timed" paragraph. The numbers are in SACGF/cdot_private#4.
- UTA's 391,352 includes 89,126 T2T alignments. Its GRCh37 + GRCh38 count is 302,226, so
  the RefSeq-only sentence of review item 2 is 744,570 vs 302,226, 2.5x
  (`coverage.refseq_grch37_grch38_count`, `uta_grch37_grch38_count`,
  `refseq_grch37_grch38_fold`), not 391,352 and 1.9x.
- Both submitted passes were run again on 2026-12-12 with sequence from SeqRepo, then the
  genome FASTA (review item 1). UTA did not change by a row, cdot matched 15 more pairs,
  and the rates stay 99.2% and 81.9%.
- `versions.csv` holds the versions the 2 ClinVar passes ran with. The benchmark, cleaning
  and version stability scripts do not record theirs.
- The version-removal ablation of `get_best_transcript_version()` is not reported; if it
  should be, run `benchmark_resolution.py`'s degraded mode and add the counts as a fact.
- The RefSeqGene file of `data_v0.2.40` was not compared with 0.2.39.

## Follow-ups outside the paper

- `NM_001100631.1` (PRAMEF22) is a second example for BRL-BCM/Allele-Registry#9: ClinVar
  and the Allele Registry place its variants on the paralogue PRAMEF18. It could be added
  to that issue.
- Whether a transcript aligned over 40% of its length (`NM_001100631.1` on GRCh38, last exon
  only) should resolve at all is a data question, and has no issue yet.

## Before submission

- Archive `data_v0.2.40` and the `v0.2.41` code on Zenodo, and fill the `[Zenodo DOI]` and
  `[email]` placeholders in `abstract.md`.
- Delete `rewrite/outline.md` once the paper is submitted (and the line in `AGENTS.md` that
  points to it).
- `slides/make_deck.py` still says "Parse with HTSeq"; the build has not used HTSeq since
  #289 (2026-12-02).
- The Snakemake reference (`Molder2021` in `references.bib`) was written from memory on
  2026-12-11. Check it against the paper.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
