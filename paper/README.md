# cdot Paper — Working Directory

Target journal: **Bioinformatics (Oxford)** — DECIDED 2026-06-17
Article type: **Original Paper** (full article; not an Application Note).
Structure: Abstract · Introduction · Methods · Results · Discussion · Figures.

## Files

| File | Purpose |
|------|---------|
| `bioinformatics_submission_guide.md` | Journal requirements |
| `abstract.md` | Abstract (Summary / Availability / Contact) |
| `introduction.md` | Background and problem statement (~400 words) |
| `methods.md` | Methods: data generation, JSON format, `clean_hgvs()`, access/clients, canonical selection |
| `results.md` | Results: coverage + ClinVar resolution, cleaning recovery + taxonomy, version fallback, speed, gap/T2T |
| `discussion.md` | Positioning, limitations, future (~300 words) |
| `figures.md` | Figure descriptions (target: 2 main figures) |
| `references.md` | Formatted reference list |
| `supplementary.md` | Supplementary tables and figures |
| `<section>.claims.toml` | The section's checks: `[[claim]]` asserts and `[[ok]]` non-claims, each quoting its wording (see Building the paper) |

## Building the paper

Two build modes. Both render the Markdown sections to `output/cdot_<date>.docx`
(+ `.md`, + a supplementary doc) with [vibepaper](https://pypi.org/project/vibepaper/);
install the tooling with `pip install -e '.[paper]'` (adds `vibepaper`, `snakemake`,
and `weasyprint` for the optional PDF output).

Numbers in the text are not hard-coded. They are `{{ fact }}` templates filled from
facts CSVs (`field,value,type`, one row per fact). The render always reads facts from the
**facts dir** (`output/facts/`, set by `facts_dir` in `paper.toml`). The two modes
differ only in how that dir gets populated:

- the **quick** build copies the committed results from `paper/empirical_results/` into it;
- **remeasure** computes them there from the data, then refreshes `paper/empirical_results/`.

`paper/empirical_results/` is the checked-in snapshot of measured results.
`paper/empirical_results/PROVENANCE.md` records what each committed number was measured on.

### Quick build (default) — seconds, no data needed

Copies `paper/empirical_results/*.csv` → `output/facts/`, then renders. No production
JSON, no private corpus, no network, no UTA.

```bash
# from the repo root, with the venv set up; default target is the quick build
snakemake -s paper/Snakefile --cores 1
# equivalent by hand:
cp paper/empirical_results/*.csv paper/empirical_results/*.provenance.json output/facts/ && \
    .venv/bin/vibepaper build --config paper/paper.toml
```

Use this for editing prose, checking layout, or any rebuild where the numbers
haven't changed.

The templates use vibepaper 0.14.0 (the `paper` extra pins it). The sections are plain Markdown
plus `{{ fact }}` references with word filters and typed facts (`{{ x_pct | pct(1) }}`).
The checks on the wording live beside each section in a **claims sidecar**
(`results.md` → `results.claims.toml`): a `[[claim]]` quotes the wording it checks and
holds the assert behind it, an `[[ok]]` quotes a non-claim (a hedge, a method term, a
cited number) with its reason, and a `[[check]]` is an invariant tied to no wording.
Judgement words use the `[claims]` tolerances in `paper.toml` (`x is essentially_flat(y)`).
A failed assert stops the build and is reported with its fact values, the sidecar line and
the sentence its quote matched. `vibepaper claims show` prints each section with its checks
under the sentences they match.

`vibepaper lint --config paper/paper.toml --numbers --unused` lists wording beside a fact
that nothing checks, numbers typed by hand, facts the paper never cites, a sidecar quote
whose wording has changed, and a section over the `[limits]` word limit;
`vibepaper check --config paper/paper.toml` runs the asserts without a render (CI runs
both), `vibepaper wordcount --config paper/paper.toml` prints the word counts, and
`vibepaper diff --config paper/paper.toml` (after a build) names the facts that changed
since the last build.

### PDF output

By default the build produces `.docx` (+ `.md`) only. To also render
`output/cdot_<date>.pdf`, use the dedicated `pdf` rule (a quick build plus
vibepaper's `--pdf`):

```bash
snakemake -s paper/Snakefile pdf --cores 1
```

Either form adds `--pdf`, which needs the **weasyprint** toolchain (pulled in by
`pip install -e '.[paper]'`). Probe whether it's usable first with:

```bash
.venv/bin/vibepaper build --config paper/paper.toml --is-pdf-available
```

`remeasure` renders a PDF too with `--config pdf=true`.

### Re-measuring the numbers

```bash
snakemake -s paper/Snakefile remeasure --cores 1 --configfile remeasure.yaml
```

computes every facts CSV that has a rule into `output/facts/`, redraws Figure S1, renders
the paper and, if the render succeeds, copies the new facts to `paper/empirical_results/`.
Then read `vibepaper diff --config paper/paper.toml --facts-dir paper/empirical_results
--against main`, fix any claim the new numbers break (see `AGENTS.md`) and update
`PROVENANCE.md`. If a claim fails the render, the snapshot is left alone and the new facts
are in `output/facts/`.

A rule needs its inputs. A config key that is not set, or a path that does not exist, is a
missing input and stops the run; nothing falls back to the committed numbers. One facts
file can be computed on its own
(`snakemake -s paper/Snakefile --cores 1 --configfile remeasure.yaml output/facts/coverage.csv`).

The whole run takes about 12 hours with ClinVar 2026-10. Each rule that loads a whole cdot
JSON, a UTA or the ClinVar XML has its peak memory as `resources: mem_mb` in the Snakefile, and
`paper/profiles/default/config.yaml` gives Snakemake a budget of 11 GB (a 15 GB machine), so
with more than one core it never runs two of them at once. On another machine pass
`--resources mem_mb=N`. Use `--cores 1` on a machine with nothing else running: the 2 timing rules (`benchmark`,
`benchmark_clinvar_pairs`) run after everything else and need it idle. Snakemake stops at
the first failed rule and a second run carries on from there. Do not use `--keep-going`.

The public UTA server is not ours, is sometimes down, and its speed differs between days. Its
row of Table 2 is the median and IQR of the runs in `empirical_results/benchmark_uta_remote_runs.csv`,
so `remeasure` does not call it. To add a run, make the `benchmark_uta_remote` target (about 20
minutes) and add its values as a row.

The config file (not committed, its paths are the machine's):

```yaml
python: /path/to/venv/bin/python   # venv with the cdot release from PyPI, hgvs and vibepaper
expect_cdot: 0.2.41                # stop if that venv has another cdot version
data_dir: /path/to/data_v0.2.40    # the data release's files, named as released: the 6 merged
                                   # files, the 2 all-builds files and the newest single release
                                   # file of each consortium and build
data_version: 0.2.40
uta_uri: postgresql://user@host:5432/uta/uta_20241220   # a local UTA
vvta_uri: postgresql://user@host:5432/vvta/vvta_2025_02  # a local VVTA (VariantValidator's UTA)
uta_dump_dir: /path/to/uta         # Homo_sapiens_GRCh38_UTA_20241220.csv
seqrepo_dir: /path/to/seqrepo/latest
fasta: /path/to/GCF_000001405.39_GRCh38.p13_genomic.fna.gz   # NCBI GRCh38, NC_ contig names
clinvar_release: 2026-10           # label written to the provenance sidecars
clinvar_xml: /path/to/ClinVarVCVRelease_2026-10.xml.gz
clinvar_vcf: /path/to/clinvar_20261025.GRCh38.vcf.gz
clinvar_variant_summary: /path/to/variant_summary.txt.gz
work_dir: /path/to/work            # pairs TSVs and pass tables, about 1.5 GB
# optional: without the key the committed measurement is copied
lovd_checker: /path/to/lovd-hgvs-checker/HGVS.php   # LOVD checker v1.2.2, needs PHP >= 7.4
private_dir: /path/to/cdot_private                  # the private Shariant and search corpora
vv_mutalyzer: true                 # the public VariantValidator and Mutalyzer services
workers: 4                         # processes per ClinVar pass (default 1), see below
```

`python` is the interpreter the measuring scripts run with. The numbers come from a cdot
release installed from PyPI, so `remeasure` stops if that interpreter imports cdot from this
checkout. The scripts also need `vibepaper` in that venv (`facts_io.py` imports it);
Snakemake and the render use the development `.venv`.

`workers` is how many processes each of the 4 ClinVar passes (`vcf_pass`,
`version_safety_validation`, `submitted_pass_cdot`, `submitted_pass_uta`) resolves with.
The tables are the same for any number. The workers share the memory of one loaded
provider, and each then adds to it as it runs: with 8, on 8 cores, `vcf_pass` took 16
minutes and about 8 GB, and `version_safety_validation` 26 minutes and about 12 GB; over
the 3.3 million submitted pairs of ClinVar 2026-12, `submitted_pass_cdot` ran a 15 GB machine
out of memory, so use 4 there. Snakemake caps a rule's `mem_mb` at the budget, so it does not
stop a pass with too many workers. The 2
timing rules always resolve in 1 process, and the times in the table below are for 1.

Under `work_dir`, the pairs TSVs, the submitter transcript versions TSV and the UTA pass table depend
only on the ClinVar and UTA releases and sit at the top. Everything that depends on cdot is
in `cdot-<client>_data-<data release>/`, so a pass table is never reused for another version.
The pass tables that are there are reused: to resolve again with the same versions, delete
that directory.

| Facts CSV | Rule | Script (`paper/scripts/`) | Time |
|---|---|---|---|
| `coverage.csv` | `coverage` | `compute_coverage.py` over the 6 release files, the newest single release file of each, and `uta_alignments.csv` | 1 min |
| `sources.csv` | `sources` | `compute_sources.py` over `cdot_transcripts.yaml` | seconds |
| `versions.csv` | `versions` | `compute_versions.py` over the provenance sidecars of the ClinVar passes | seconds |
| `version_stability.csv`, `positional_drift.csv` | `version_stability` | `compute_version_stability.py` | 4 min |
| `cleaning.csv` | `cleaning` | `inject_and_clean.py` over the committed sample | seconds |
| (injection sample, committed) | `injection_sample` (with `vv_mutalyzer`), only when named | `swap_injection_originals.py` over the pairs TSV | minutes |
| `lovd_comparison.csv` | `lovd_comparison` (with `lovd_checker`) | `lovd_head_to_head.py` | seconds |
| `vv_mutalyzer_comparison.csv` | `vv_mutalyzer_comparison` (with `vv_mutalyzer`) | `vv_mutalyzer_head_to_head.py`, responses cached in `output/rest_cache/` | minutes from the cache, about 1 h without |
| `injection_benchmark.csv` (Table S3) | `injection_benchmark` (with `lovd_checker` and `vv_mutalyzer`) | `make_injection_table.py` over the JSON of both head-to-heads | seconds |
| `clinvar.csv` | `clinvar_per_source_pass`, `clinvar` | `benchmark_resolution.py` over the committed pairs, `compute_clinvar_per_source.py` | 1 min |
| `historical.csv` | `historical` (with `private_dir`) | `benchmark_historical.py` | 6 min |
| `search_residual.csv` | `search_residual` (with `private_dir`) | `classify_search_residual.py` over the private search corpus | seconds |
| (pairs TSVs) | `clinvar_pairs`, `clinvar_submitted_pairs` | `build_clinvar_pairs.py`, `build_clinvar_submitted_pairs.py --xml` | 5 min, 20 min |
| (VCF pass table) | `vcf_pass` | `resolve_clinvar_pass.py` | 1 h 50 |
| `clinvar_vcf.csv`, `clinvar_source_breakdown.csv` | `clinvar_vcf` | `summarize_clinvar_pass.py` | seconds |
| `clinvar_vcf_residual.csv` (and `_examples.csv`) | `clinvar_vcf_residual` | `categorize_vcf_residual.py` | seconds |
| `clinvar_residual_positions.csv` | `clinvar_residual_positions` | `bin_residual_positions.py` | seconds |
| `version_safety_validation.csv` | `version_safety_validation` | `validate_safe_versions.py` | 3 h 40 |
| (submitted pass tables) | `submitted_pass_cdot`, `submitted_pass_uta`, `submitted_pass_vvta` | `resolve_clinvar_pass.py --with-fixes`, `--uta` (UTA and VVTA) | 1 h 30, 3 h 30, not yet timed |
| (submitter transcript versions TSV) | `submitter_transcript_versions` | `submitter_attribution.py --xml` | 21 min |
| `submitter_attribution.csv` | `submitter_attribution` | `submitter_attribution.py --transcript-versions` | seconds |
| `clinvar_submitted.csv`, `clinvar_submitted_residual.csv`, `clinvar_submitted_by_year.csv` | `submitted_version_age`, `clinvar_submitted` | `compute_submitted_version_age.py`, `aggregate_clinvar_submitted.py` | 2 min |
| `benchmark.csv` | `benchmark` | `compute_benchmark.py` | 1 min, plus 20 for the public UTA rows |
| `benchmark_clinvar_pairs.csv` | `benchmark_clinvar_pairs`, `benchmark_clinvar_pairs_facts` | `benchmark_clinvar_pairs.py` | 3 h 50 |

The 4 `*.provenance.json` sidecars (the cdot, data, ClinVar, UTA and VVTA versions the text
cites) are written by the same rules: each pass records the versions it ran with beside its
table, and the scripts that compute facts from the table pass them on.

Not computed by any rule, and copied from `paper/empirical_results/` by both builds:

- `literature.csv`, `adoption.csv`: from published papers and a census by hand.
- `genomic_mismatch.csv`: an older analysis kept as supporting work.
- `uta_alignments.csv`: every versioned transcript alignment the UTA release holds, per genome build, counted
  from the database by `count_uta_alignments.py`. A UTA release does not change, so run it
  again only for a new one.
- `vvta_alignments.csv`: the same count, by the same script, for VVTA (VariantValidator's
  fork of UTA) release `vvta_2025_02`.
- `cleaning_corpus.csv` and the table CSVs `cleaning_fix_categories.csv` and
  `residual_taxonomy.csv`: the private cleaning corpus (see below).

To change one of these, edit the CSV and its entry in `PROVENANCE.md`.

### Public and private facts

- **Public data (reproducible)** lives in the facts CSVs above and is recomputed from
  public data: the cdot data release, ClinVar and UTA.
- **Private data (production validation, not reproducible):** the cleaning rescue rate
  (92.1% → 97.4%), the per-fix rescue distribution (Results Table 3), and the residual
  error taxonomy come from the private `cdot_private` corpus. They are frozen facts
  (`cleaning_corpus.csv`) and table CSVs (`cleaning_fix_categories.csv`,
  `residual_taxonomy.csv`), not regenerable here. No corpus string ever enters this repo.
  When the corpus is re-analysed (`cdot_private/analyze_cleaning.py`), transcribe the new
  aggregate numbers into those CSVs by hand. These are flagged `[private data]` in `notes/evaluation_details.md`.
  The Table S2 classes are given by `classify_search_residual.py` where a rule decides, and
  by hand in the worksheet it writes into `cdot_private` (`residual_to_classify.csv`) for
  the rest. How many queries each covers is `search_residual.csv`.

To refresh one committed CSV without a whole re-measure (eg after editing its script),
compute that file into `output/facts/` and copy it into `paper/empirical_results/`.

## Key resources

- `AGENTS.md`: conventions for agents and the pre-submission checklist
- `literature/literature_review.md` — literature synthesis with all references
- `notes/evaluation_details.md`: how the results were measured, and secondary results, linked from the supplement
- `notes/`: analysis write-ups cited from `empirical_results/PROVENANCE.md`
