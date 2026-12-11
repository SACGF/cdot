# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## For the author

- Abstract: Motivation and Results are 156 words. The author guidelines recommend a maximum
  of 150 (`bioinformatics_submission_guide.md`).
- Score the main text on Pangram again. It scored 100% human on 2026-12-09, and every
  section has gained sentences he typed since.
- Read the reworked supplement.
- He does not mind "x" ("7.3x", "830x") and "vs" and will let the journal's editor change
  them.
- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.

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

- `validate_safe_versions.py` writes 2 facts whose rows in `empirical_results/` were added
  by hand, as sums, and it has not been run.
- Nothing counts how many of the variant summary's names are at the current transcript
  version, which Results states ("preferred name" sentence).
- The per-entry numbers in `PROVENANCE.md` still describe the measurement before the
  2026-12-07 tables. Update them from the 2026-12-10 run.
- The REST rows of Table 2 were measured on 2026-12-10 against data 0.2.39, and the local
  JSON row on 0.2.40. cdotlib.org has served 0.2.40 since 2026-12-11.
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
