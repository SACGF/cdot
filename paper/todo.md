# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## Review

- [ ] **Read the rewritten R5 sentence** ("only X% of RefSeq accessions ever drift ...").
  It now also cites the Ensembl share and the share of drifting pairs held by the top 5%
  of accessions (`version_stability.ensembl_accessions_drift_pct`,
  `*_top5_drift_share_pct`), the facts "a short, identifiable list" rests on (PR #245).

## Re-measure on client 0.2.38 / data 0.2.37

The paper's numbers are from client 0.2.35/0.2.36 and data 0.2.36. Once both are released,
re-run on the PyPI client and the published data, then read `vibepaper diff`.

- Transcript counts (`coverage.csv`) will move. Data 0.2.37 adds RefSeq RS_2026_11 (GRCh38 and
  T2T), the 24 mitochondrial tRNA/rRNA fake transcripts (#145) and RefSeq transcripts that are
  only on alt loci or patches (#251). Check the per-source counts against the release notes'
  `url_counts`.
- The client now resolves on `alt_alignments` (#251): chrY PAR copies and RefSeq alignments on
  `NT_`/`NW_` contigs. Look for ClinVar pairs that were `no_data` or wrong-contig failures and
  now resolve, and whether the resolution rates or failure classes change.

## Before submission

- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
- Fill the placeholders: `[Zenodo DOI]` and `[email]` in `abstract.md`, and the `...` rows of
  Tables S1 and S2 in `supplementary.md`.
- The version-removal ablation of `get_best_transcript_version()` is not reported; if it
  should be, run `benchmark_resolution.py`'s degraded mode and add the counts as a fact.
- HTSeq, Snakemake and PyHGVS have no citation; UTA, RefSeq and Ensembl are cited.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
