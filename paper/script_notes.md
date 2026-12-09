# Re-running the paper's numbers: what the pipeline does and what is missing

Notes for an agent hooking the re-measure into `paper/Snakefile`. Written 2026-12-09 on a
machine that has neither the data (`/data/clinvar`, UTA, SeqRepo) nor the re-run script, by
reading the Snakefile, `paper/scripts/` and `empirical_results/PROVENANCE.md`. Nothing here
was run against data. Where something could not be checked it says so.

## Summary

`snakemake -s paper/Snakefile full` does not regenerate the paper's numbers.

- It has rules for 8 of the 23 facts CSVs. The other 15 are "frozen": the `frozen_fact` rule
  copies the committed file. The frozen ones hold most of the headline numbers.
- A rule whose input is missing copies the committed CSV and prints a line. The run then
  finishes and writes the old numbers back, so a mistyped path is not an error.
- The frozen numbers are produced by scripts in `paper/scripts/`, run by hand in the order
  `PROVENANCE.md` gives. For 3 CSVs there is no script that writes the file at all.
- The script that chains the hand steps for the current re-measure
  (`/data/clinvar/2026-10/handover-tools/rerun/lane40.sh`) is not in the repository, and I
  have not seen it.
- Nothing checks or records which cdot client and data release a number came from. The
  provenance sidecars the text reads its versions from are edited by hand.

## What `full` recomputes today

`COMPUTED_FACTS` in the Snakefile. `full` renders, then copies only these back to
`paper/empirical_results/`.

| Facts CSV | Script | Needs | If the input is missing |
|---|---|---|---|
| `coverage.csv` | `compute_coverage.py` | the 6 release JSON.gz files and the 2 UTA alignment dumps | copies the committed CSV |
| `benchmark.csv` | `compute_benchmark.py` | RefSeq GRCh38 JSON.gz, `uta_uri`, `HGVS_SEQREPO_DIR`, network (cdotlib.org, public UTA) | copies the committed CSV |
| `version_stability.csv`, `positional_drift.csv` | `compute_version_stability.py` | RefSeq and Ensembl GRCh38 JSON.gz, `refseq_allbuilds`, `ensembl_allbuilds` | copies the committed CSVs; without the all-builds files it runs but leaves out the cross-build numbers |
| `cleaning.csv` | `inject_and_clean.py` | nothing (committed test data) | always runs |
| `sources.csv` | `compute_sources.py` | nothing (`cdot_transcripts.yaml`) | always runs |
| `lovd_comparison.csv` | `lovd_head_to_head.py` | `lovd_checker=/path/to/HGVS.php`, PHP | copies the committed CSV |
| `vv_mutalyzer_comparison.csv` | `vv_mutalyzer_head_to_head.py` | `vv_mutalyzer=true`, network, about an hour (cached in `output/rest_cache/`) | copies the committed CSV |

Not covered by any rule: `make_positional_figure.py`, which draws
`figures/figure_s1_positional_drift.svg` from `positional_drift.csv`.

## What nothing recomputes

`FROZEN_FACTS` in the Snakefile, plus the table CSVs. Commands and measurement conditions
for each are in `PROVENANCE.md`.

| Facts CSV | What the paper takes from it | Script chain | Gap |
|---|---|---|---|
| `clinvar_vcf.csv` | ClinVar resolved 99.5%, matched 99.95% | `build_clinvar_pairs.py` (variant_summary + VCF to a pairs TSV), then `resolve_clinvar_pass.py --json ... --fasta ...` (per-variant table, about 2 h) | No script writes `clinvar_vcf.csv` from the pass table. It is counted by hand. |
| `clinvar_vcf_residual.csv` | Table S4 causes of the incorrect rows | `categorize_vcf_residual.py` on the pairs TSV, the pass table and the JSON | Scripted; `--out` is required. |
| `clinvar_residual_positions.csv` | where residual errors sit along the CDS | `bin_residual_positions.py` on the pass table | Scripted. |
| `clinvar_source_breakdown.csv` | supports Table S4 (not rendered) | `summarize_clinvar_pass.py` on the pass table | Scripted. |
| `clinvar_submitted.csv` | 3.2M pairs, 74.7% not current, cdot 99.3% vs UTA 81.9%, the per-era split | `build_clinvar_submitted_pairs.py --xml` (VCV XML + VCF), `resolve_clinvar_pass.py --with-fixes` for cdot (about 1.5 h), `resolve_clinvar_pass.py --uta` (about 3.5 h), `compute_submitted_version_age.py` (writes `clinvar_submitted_version_age.csv`), `submitter_attribution.py` | No script joins the 2 pass tables and the version-age facts into `clinvar_submitted.csv`. `PROVENANCE.md` describes the join in words. |
| `clinvar_submitted_residual.csv` | Table S8 | derived from the cdot pass rows that are not correct | No script. |
| `submitter_attribution.csv` | Supplementary Results | `submitter_attribution.py --xml` | Scripted. |
| `version_safety_validation.csv` | 8.4M substitutions tested, 749 unresolved, 0 moved | `validate_safe_versions.py` on the VCF pass table (about 3.5 h); also writes `output/version_safety_unresolved.csv` | Scripted. |
| `benchmark_fullscale.csv` | 121 minutes for all of ClinVar, the "over a year" estimate | `measure_fullscale.py --runs 3` (about 8 h, alone on the machine), then `--derive-only` after `benchmark.csv` changes | Scripted. |
| `genomic_mismatch.csv` | older g.HGVS string comparison, supplement only | `categorize_genomic_mismatches.py` | Scripted. |
| `clinvar.csv` | per-source RefSeq and Ensembl rates in the supplement | `benchmark_resolution.py` on the 2 committed TSVs in `tests/test_data/clinvar_hgvs/`; the headline rows are constants from an older sample that is not committed | Counted by hand. |
| `historical.csv` | Shariant 99.6% vs 93.7% | `benchmark_historical.py` on the private corpus, writes JSON | Private. The CSV is filled in by hand from the JSON. |
| `cleaning_corpus.csv`, `cleaning_fix_categories.csv`, `residual_taxonomy.csv` | 91.7% to 97.3%, Table 3, Table S6 | `cdot_private/analyze_cleaning.py`; Table S6 is an LLM classification | Private. Transcribed by hand. No corpus string may enter this repo. |
| `injection_benchmark.csv` | Table S5 | per-category rows from `inject_and_clean.py` and the 3 head-to-heads | Transcribed by hand. |
| `adoption.csv`, `literature.csv` | adoption counts, figures from papers | none | By hand, and not part of a re-measure. |

The 4 `*.provenance.json` sidecars (`clinvar_vcf`, `clinvar_vcf_residual`,
`clinvar_submitted`, `clinvar_submitted_residual`) are what `{{ clinvar_vcf._prov.tools.cdot }}`
and the ClinVar, data and UTA versions in the text read. No script calls
`vibepaper.provenance.write_provenance()`; they are rewritten by hand.

## Problems to fix when hooking it up

1. **The silent fallback.** `coverage`, `benchmark`, `version_stability`, `lovd_comparison`
   and `vv_mutalyzer_comparison` copy the committed CSV when their input is missing. For a
   re-measure that should be an error. A `strict=true` config key that makes each of these
   rules fail in place of copying would keep the quick path working for everyone else.

2. **`data_dir` does not match the release file names.** `FILES` looks for
   `cdot.refseq.grch38.json.gz` (and `cdot.ensembl.t2t.json.gz`, etc) under `data_dir`. A
   data release ships `cdot-0.2.39.refseq.GRCh38.json.gz`,
   `cdot-0.2.39.ensembl.T2T-CHM13v2.0.json.gz` and so on (`docs/release_files.md`). With
   `data_dir` pointing at a downloaded release, `HAVE_DATA` is false and problem 1 applies.
   Each file can be passed by its own key (`--config cdot.refseq.grch38.json.gz=/path`), but
   it would be simpler to take a `data_version` key and build the release names from it. The
   all-builds files and the UTA dumps (`Homo_sapiens_GRCh3?_UTA_20241220.csv`) need the same.

3. **The client version is not checked.** A script run as
   `.venv/bin/python paper/scripts/x.py` has `paper/scripts` first on `sys.path`, not the
   repository root, so `import cdot` is whatever is installed in the venv. On
   `dlawrence-Precision-3680` that was cdot 0.2.26 from site-packages on 2026-12-09, while
   the checkout was 0.2.40. The paper's numbers are meant to come from the PyPI release. Have
   each script that resolves or cleans record `cdot.__version__` and the data file's version
   with `write_provenance()`, and give the Snakefile an `expect_cdot` key that fails the run
   on a mismatch.

4. **The lane script is outside the repository.** Bring
   `/data/clinvar/2026-10/handover-tools/rerun/lane40.sh` in (as rules, or as a script under
   `paper/scripts/` that the rules call), with its machine-specific paths turned into config
   keys. Whether it already does the joins that have no script (`clinvar_vcf.csv`,
   `clinvar_submitted.csv`, `clinvar_submitted_residual.csv`) could not be checked from
   here. If it does, those belong in `paper/scripts/` as scripts that write with
   `FACTS.write()`.

5. **`full` only writes back `COMPUTED_FACTS`.** A facts CSV that gains a rule has to move
   from `FROZEN_FACTS` to `COMPUTED_FACTS`, or its new values stay in `output/facts/` and
   never reach `paper/empirical_results/`. `README.md` lists both groups and needs the same
   change.

6. **Conditions the benchmark runs depend on.** From `PROVENANCE.md`: `UTA_DB_URL` must be
   unset for `compute_benchmark.py` and `measure_fullscale.py` (`uta.connect()` with no URL
   reads it, which turns the remote UTA row local); `HGVS_SEQREPO_DIR` and
   `SEQREPO_FD_CACHE_MAXSIZE=128` must be set; the timing runs need the machine to
   themselves. The public UTA rows take about 20 minutes and do not depend on cdot, so
   `--skip-uta-remote` keeps them from the committed file. `--derive-only` recomputes the
   ratios after rows are merged. A rule should set these, not leave them to the shell.

7. **Versions typed into the text.** These do not come from facts and will not follow a
   re-run: "through RS_2025_08" in Supplementary Methods, "Table S3: JSON schema fields (data
   release 0.2.36)", the example file name `cdot-0.2.36.refseq.GRCh38.json.gz`, and "client
   0.2.37 ... the data release used elsewhere is 0.2.36" under Table S6 (all in
   `supplementary.md`). `compute_sources.py` also over-counts the RefSeq releases (see
   `todo.md`).

8. **Private inputs stay frozen.** `historical.csv` and the cleaning corpus files can only
   be refreshed on a machine with the private data. Keep them out of the default re-measure
   target, or behind an explicit config key, so the public part can be reproduced by a
   referee.

## A shape that would work

- A `remeasure` target beside `full` that depends on every facts CSV with a script, with
  `strict=true` implied.
- Config keys for the inputs: `data_dir` and `data_version`, `clinvar_xml`, `clinvar_vcf`,
  `clinvar_variant_summary`, `fasta` (the NCBI GRCh38 FASTA with `NC_` contig names),
  `uta_uri`, `seqrepo_dir`, `lovd_checker`, `expect_cdot`, and a work directory for the pairs
  TSVs and pass tables, which are large and not committed.
- Rules in dependency order: pairs TSVs, the cdot and UTA pass tables, then the CSVs derived
  from them (`clinvar_vcf*`, `clinvar_submitted*`, `clinvar_residual_positions`,
  `clinvar_source_breakdown`, `version_safety_validation`), then the timing runs last and
  one at a time.
- New scripts for the 3 joins that have none, and provenance written by the scripts.
- Afterwards, as now: read
  `vibepaper diff --config paper/paper.toml --facts-dir paper/empirical_results --against main`,
  fix any claim the new numbers break (the main text is the author's words, see `AGENTS.md`),
  and update `PROVENANCE.md`.

The repository rule "never run code against full datasets" still holds while developing the
rules: test them on the committed pairs in `tests/test_data/clinvar_hgvs/`, and leave the
full run for the re-measure itself.
