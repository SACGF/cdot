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

- Look at the safe version substitutions that did not resolve under the substitute version
  (749 of 8,411,749 on data 0.2.36, `version_safety_validation.n_unresolved_under_w`). They
  were only counted in that run. `validate_safe_versions.py` now writes them to
  `output/version_safety_unresolved.csv` with the failure bucket. After the re-run, work out
  why they fail, and whether R5 should say so.
- Transcript counts (`coverage.csv`) will move. Data 0.2.37 adds RefSeq RS_2026_11 (GRCh38 and
  T2T), the 24 mitochondrial tRNA/rRNA fake transcripts (#145) and RefSeq transcripts that are
  only on alt loci or patches (#251). Check the per-source counts against the release notes'
  `url_counts`.
- The client now resolves on `alt_alignments` (#251): chrY PAR copies and RefSeq alignments on
  `NT_`/`NW_` contigs. Look for ClinVar pairs that were `no_data` or wrong-contig failures and
  now resolve, and whether the resolution rates or failure classes change.

## Before submission

- **Check the novelty claims.** Methods says `fix_hgvs()` "offers the novel ability to
  substitute another version", and R1 says T2T was "previously unavailable to Python HGVS
  libraries". Search for other tools that substitute a transcript version when the requested
  one is missing (VariantValidator, Mutalyzer, LOVD, hgvs-rs, ferro-hgvs, Ensembl VEP,
  TransVar) and for T2T transcript data usable from biocommons HGVS or PyHGVS. If one is
  found, scope or drop the claim.

- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
- Fill the placeholders: `[Zenodo DOI]` and `[email]` in `abstract.md`, and the `...` rows of
  Tables S1 and S2 in `supplementary.md`.
- The `sources.refseq_*_releases` counts in Supplementary Methods look too high.
  `compute_sources.py` counts every entry under a build in `cdot_transcripts.yaml`, which for
  RefSeq includes the UTA entry (GRCh37 and GRCh38) and, for GRCh38, the historical
  alignment file that the same sentence then adds with "plus". The frozen facts are 9, 22
  and 5; without those entries they would be 8, 20 and 5 for data 0.2.36. The yaml now also
  has RS_2026_11, which the text ("through RS_2025_08") does not, so fix the script and the
  sentence together with the re-run on newer data. Found 2026-12-07, not changed.
- The version-removal ablation of `get_best_transcript_version()` is not reported; if it
  should be, run `benchmark_resolution.py`'s degraded mode and add the counts as a fact.
- HTSeq, Snakemake and PyHGVS have no citation; UTA, RefSeq and Ensembl are cited.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
