# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## The author's feedback pass

His comments from reading the paper on 2026-12-09 are in `feedback.md`. What is left for
him to decide or write is in `edits_required.md`.

## The author's printed edit

The main text is in the author's words (see `AGENTS.md`) and scored 100% human on Pangram
on 2026-12-09. These were pointed out to him during the formality pass and left as he typed
them, for his edit on paper:

- Abstract: Motivation and Results are 153 words after the cuts of 2026-12-09. The author
  guidelines recommend a maximum of 150 (`bioinformatics_submission_guide.md`).
- Results: in the Shariant sentence "so test conversion only".
- Discussion: "allowing the quantification of error types, and benchmark our cleaning
  function" is not parallel; "HGVS repair" beside "cleaning tool"; the comma in "validators
  which report, rather than fix errors"; the note-form parenthesis in the limitations
  paragraph.

He does not mind "x" ("7.3x", "830x") and "vs" and will let the journal's editor change
them.

## Open decisions for the author

- **Add to the Discussion (asked for 2026-12-03, not written):** cdot as a general source of
  gene and transcript annotation and coordinates outside HGVS, and as a resource LLM agents
  can use. Nothing in the main text says either. The second Discussion paragraph (deployment
  and adoption) is the likely place, written by him from a brief. What backs it: cdotlib.org
  serves `llms.txt` (linked from the home page), an OpenAPI spec and an agent skill
  (SACGF/cdot_rest#15, #16). There is no MCP server. In one trial on 2026-12-03 an agent
  starting from the home page found where GATA2 is on GRCh38 with curl alone. That is one
  lookup, not a measurement, so the text can say the API is documented for agents but not
  how well they do with it. Before the paper points agents at the server, check that
  `/gene/<symbol>` returns every genome build (it only had the build of the last file
  loaded) and that a region query on an unknown contig does not return a 500. A claim about
  use outside HGVS would also want an adopter that uses the JSON for gene or transcript
  lookups.
- Optional clause for the limitations paragraph: transcripts aligned to patch scaffolds
  depend on which genome patch release the user's FASTA has (#295, and a comment on #283).
  Nothing is measured, so no number.
- Scaffold-to-chromosome version bumps count as drift (decided 2026-12-09). On data 0.2.39
  that leaves `refseq_top5_drift_share_pct` at 78.3 (was 92.7) and the RefSeq share that
  moved in Results at 4.5% of pairs (was 4.0%).
- Drift being concentrated in a few accessions (`version_stability.*_accessions_drift_pct`,
  `*_top5_drift_share_pct`) is no longer in Results. Decide whether that point comes back.
- The Table 3 caption could say the provider-verified prefix fix (1 rescue) needs the
  transcript data, which the text leaves out.
- The supplement, the figure caption and the table captions other than Table 1 are AI text.
  Supplementary Methods repeats itself (`FastaSeqFetcher` and RefSeq, accession prefix
  repair, the substitution check, the submitted-string corpus, LOVD scoring and throughput
  each appear twice).

## Re-measure

The numbers are from a complete run on 2026-12-09: client 0.2.40 from PyPI, the
`data_v0.2.40` draft and ClinVar 2026-10 (28 steps, 15 h 30, no failures, every claim check
passed). The re-measure is `snakemake -s paper/Snakefile remeasure` (`README.md`). Its pass
tables are in `/data/clinvar/2026-10/remeasure-2026-12-09/cdot-0.2.40_data-0.2.40/`, its
config is `/data/clinvar/2026-10/remeasure-data-0.2.40.yaml`, and the release files it
read are in `/data/cdot/data_v0.2.40/` with a `SHA256SUMS`. The draft was rebuilt on
2026-12-10 from the same per-source files, to ship the newest 2 annotation releases of each
build (#312). Its 8 merged files hold the same JSON as the ones the run read
(`SHA256SUMS.uncompressed`), in different gzip bytes (`SHA256SUMS.draft-2026-12-10`), so
compare a published file with the run's by its uncompressed checksum. If the draft is
rebuilt again without reusing those per-source files, the JSON can differ, and the numbers
would be from files nobody can download.

The next complete run (decided 2026-12-10) does not wait for releases: it uses the
`data_v0.2.40` draft files and a local `pip install` of current `main`, which has #306,
#314 and #316. Its numbers are from unreleased code until a client release has those.

What the run showed that needs a decision or a look:

- **The cold REST throughput is not a stable number, and the abstract quotes its ratio.**
  `benchmark.cdot_rest_tps` (one request per transcript against cdotlib.org) was 96 HGVS/s
  (IQR 82 to 102) in this run, 39 (39 to 39) on 2026-12-07 and 16 in August. The public UTA
  row was 0.13 both times, so `cdot_rest_vs_uta_remote_ratio` went from 299 to 709, and the
  abstract now says "709x faster than the public UTA" where it said 299x. Nothing in cdot
  or the data explains it: it depends on the network and the server that night. Find out
  what changed on the server between the 2 runs (a deploy of cdot_rest, caching, load), and
  decide what the abstract should quote: a number that holds across runs (an order of
  magnitude, or the prefetched 5,417x, which moved 2%), or a measurement repeated over
  several days.
- **Table 1 "In latest release" for RefSeq is low by 12 (GRCh37, 90,541) and 24 (GRCh38,
  186,729), and the count is to be fixed for the final run (decided 2026-12-10).**
  `compute_coverage.py` counts a transcript as in the latest release when the `url` of its
  primary alignment is the latest release. Since #303 a transcript that the latest release
  has only on a patch or alt locus keeps the chromosome alignment of an earlier release as
  its primary one, so it has the earlier `url` and is not counted. The percentages (45%,
  34%) do not move. The merged file cannot give the right count: `alt_alignments` entries
  have no `url`, and they are dropped when the CDS differs. The right count is membership of
  the latest release's own cdot JSON. The data release ships that file for GRCh38
  (`Homo_sapiens_GRCh38_RefSeq_RS_2026_11.gff`) but not for GRCh37, whose latest source is
  `Homo_sapiens_GRCh37_RS_2024_09` (the shipped GRCh37 files are `105.20201022` and
  `105.20220307`). Done on 2026-12-10, for the final run:
  - `compute_coverage.py` takes `--<file>-latest` and the `coverage` rule passes the newest
    release's file for all 6 merged files (tested on synthetic files only).
  - A data release now ships the newest 2 annotation releases of each consortium and build,
    listed from the yaml by `generate_transcript_data/release_assets.py` (the workflow and
    `github_release_upload.sh` both call it). Against the 0.2.39 list that adds 7 files
    (among them `Homo_sapiens_GRCh37_RS_2024_09`) and drops 5 (Ensembl GRCh38 112 to 114,
    RefSeq GRCh38 110, RefSeq GRCh37 105.20201022). The workflow edit has not been run.
  - Still to do: rebuild the `data_v0.2.40` draft so it has the new files (#312, its
    `CHANGELOG-data.md` entry is under `[unreleased]`), and put the 6 newest single release
    files in the re-measure's `data_dir` beside the merged ones.
- 2 submitted pairs on `NM_001012709.1` (KRTAP5-4) went from a wrong coordinate to no data.
  Its chromosome alignment, now the primary one, has a 180 base insertion (`I180`), and
  `FastaSeqFetcher` cannot supply bases the genome does not have (`GenomeMismatchError`).
  On data 0.2.39 the same 2 pairs resolved through the patch alignment to an insertion of
  about 180 bases. Neither answer matches ClinVar. Nothing to change in the paper; a
  seqfetcher chained with SeqRepo would resolve them.
- Everything else that moved between data 0.2.39 and 0.2.40 is #303, checked row by row
  against the 0.2.39 pass tables: 171 VCF pairs and 305 submitted pairs went from no data
  to a match (`NM_207414.2`, and 1 pair on `NM_003742.3`), 1 pair on each went from no data
  to an error, and 5,269 version substitutions the safety check refused are now accepted
  (still 0 coordinate changes, and the same 749 that do not resolve). No percentage in the
  main text moved at the precision shown.

- `version_stability.csv` was measured on 2026-12-09 with a local build of `main` labelled
  cdot 0.2.41 (venv `/data/cdot/venv-cdot-0.2.41-local`, config
  `/data/clinvar/2026-10/remeasure-0.2.41-local.yaml`), because
  `compute_version_stability.py` calls the steps of the check added in #306 and no release
  has them. Every other number is from client 0.2.40. The complete run before submission
  needs a client release with #306.
- The data release the numbers are from is a draft. Methods names it ("data release
  0.2.40"), so publish it before submission.
- The per-entry numbers in `PROVENANCE.md` still describe the measurement before the
  2026-12-07 tables. Update them from this run.
- The run took 15 h 30, half of it `benchmark_clinvar_pairs`, the throughput timing over
  every ClinVar pair. #307 (config key `workers`), #309 and #308 make it shorter.
- `benchmark_clinvar_pairs` times 2 passes (#308) and writes how far they differ as
  `benchmark_clinvar_pairs.runs_diff_pct` (0.09% on the 2026-12-09 run). Results gives the
  time ("in 116 minutes") and does not say that yet: the sentence is the author's to add.
  The fact is under `unused_ok` in `paper.toml` until the text cites it.
- The supplement says the `version_refused` class of the submitted-pairs residual cites "a
  version absent from the data" (Supplementary Results, and the matching row of the residual
  table). On data 0.2.39 about 17,800 of its 18,171 pairs cited a version that is in the data
  but aligned only to a patch or alt locus, so there is no chromosome coordinate to compare.
  UTA has no data for these either. The class is 17,867 pairs on data 0.2.40 (#303 took 304
  out of it); the split has not been counted again. Reword both places.
- 2 claim checks were loosened on 2026-12-09 so the new numbers render. Decide whether the
  wording still holds at the new values: "drift is concentrated" in the supplement (the top
  5% of accessions must hold over 50% of drifting pairs, was over 90%) and "similar speeds"
  in Results (prefetched REST within 5% of local JSON, was 2%; it measured 2.3% twice, and
  0.99% in the 2026-12-09 run, so 2% may be too tight a bound for a number that moves with
  the network).
- `versions.csv` holds the versions the 2 ClinVar passes ran with. The benchmark, cleaning
  and version stability scripts do not record theirs. One run uses one client and one data
  release, so the Methods sentence is right for a complete run. Results still reads the
  ClinVar version from `clinvar_vcf._prov`.
- The 749 safe version substitutions that do not resolve under the substitute version
  (`version_safety_validation.n_unresolved_under_w`, listed in
  `version_safety_unresolved.csv` in the run directory) were looked at on 2026-12-10. 745
  are a client bug, #314: for a transcript version with unaligned bases cdot reports a short
  transcript length, so a later `c.` position is "out of bounds". All 745 resolve to the
  cited version's coordinate once the length is right. They are on 30 substitute versions,
  all from the RS_2024_08 historical alignments. The other 4 are 3 UTR positions where the
  genome base differs from the cited reference base and 1 `GenomeMismatchError`.
  #314 is fixed on `main` (not released). The 749 were resolved again on 2026-12-10 with a
  local build of `main`: 745 give the cited version's coordinate, the 4 still fail.
- Results no longer says "749 failed to resolve": the sentence now reads "The 8,426,763
  that passed the check produced identical genomic coordinates after substitution." The
  committed fact is still 749 (client 0.2.40), so the text is ahead of the numbers until
  the complete run with a client release that has #314. That run has to confirm it: look
  at `n_unresolved_under_w` (now under `unused_ok` in `paper.toml`). The same bug can fail
  a directly resolved pair on those versions, so the ClinVar pass counts may move a little
  too.
- The 4 that still failed were a hole in the safety check, #316, fixed on `main` (not
  released): UTR positions (`NM_004397.4` `c.*1952` and `c.*1049`, `NM_015340.2` `c.-109`,
  `NM_000191.1` `c.-13`) where the substitute version has an alignment gap or unaligned
  bases in the UTR, so the position lands 1 base (6 for `NM_000191.1`) away. The check now
  refuses them. Re-check of the 749 on 2026-12-10 with a local build of `main` (#314 and
  #316): 745 are accepted and give the cited version's coordinate, 4 are refused, none is
  accepted and unresolved. So the Results sentence holds for these 749. The complete run
  on the client release has to confirm it over all of ClinVar: `n_unresolved_under_w`
  should be 0, and #316 will refuse other UTR substitutions too, so the accepted and
  flagged counts in that sentence will move.

- **Refusals must not go up unexplained.** The check can also be wrong the other way, by
  refusing a substitution that would have been fine. Baseline, the 2026-12-09 run (client
  0.2.40, data 0.2.40 draft): 2,941,928 of 11,368,691 potential substitutions refused
  (25.9%, `n_unsafe_substitutions`, `unsafe_substitutions_pct`), 8,426,763 accepted. After
  the complete run on the client release, compare with these. #314 does not change the
  check. #316 adds refusals, for a cited UTR position where the 2 versions differ in
  alignment gaps or unaligned bases in that UTR, so a rise is expected, and it should be
  all of that kind (the reasons "5'UTR alignment gap differs" and "3'UTR alignment gap
  differs"). `validate_safe_versions.py` writes the refusals counted by kind of reason
  (`version_safety_refusals.csv` in the run directory). Refusals of an exon that spans the
  CDS and a UTR are the ones most likely to be unnecessary (one gap string for the whole
  exon).
  After the complete run: the refusals for the 2 UTR alignment gap reasons are the
  expected rise, and the total minus those should be close to the baseline 2,941,928. The
  data and ClinVar are the same, so any other difference is a code change to explain (#314
  lets a few more pairs resolve under the cited version, which adds a few variants to the
  validation and so a few substitutions to every count).

## Data release 0.2.40

- The `data_v0.2.40` draft on GitHub is built and unpublished. Its RefSeq and Ensembl
  per-build files were diffed against 0.2.39: only the #303 transcripts changed, plus HGNC
  IDs from a newer HGNC file. The gene records, the all-builds files and the RefSeqGene file
  were not compared. The paper re-measure of 2026-12-09 ran on it without errors, and the
  6 per-build totals and latest-release counts in `coverage.csv` equal the `url_counts` in
  its release notes.
- When it is published, change the example filenames and download URLs in `docs/` from
  0.2.39 to 0.2.40. The single release table in `docs/release_files.md` already names
  0.2.40 files, as its list is new in that release.

## Before submission

- **The novelty claims were checked on 2026-12-10 and both need rewording by the author.**
  - Methods: `fix_hgvs()` "offers the novel ability to substitute another version".
    Substituting is not new. TransVar ignores the version unless `--strictversion` is given,
    PyHGVS `parse_hgvs_name(lazy=True)` discards it, ferro-hgvs fell back to the highest
    version in cdot until 0.7.0 (fulcrumgenomics/ferro-hgvs#714, #785, removed as unsafe),
    Ensembl VEP strips the version from `ENS*` references, and Shariant's documentation says
    the latest version is used with a warning. None compares the two versions before
    substituting. VariantValidator and Mutalyzer report an error and list the other versions.
    What is new is the check, so the claim has to move to it. Not confirmed: ClinGen Allele
    Registry, NCBI Variation Services, Franklin, Alamut.
  - R1: T2T "previously unavailable to Python HGVS libraries" was wrong (UTA has 89,126
    RefSeq alignments on T2T) and is cut: "T2T brings in 427,035 additional alignments."

- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
- **The cleaning sample is an even 1,000 (asked for 2026-12-10), and the VariantValidator
  and Mutalyzer comparison still has to be run on it.**
  `tests/test_data/clinvar_hgvs/clinvar_hgvs_500.tsv` had 2 rows twice. On 2026-12-10 the 2
  duplicates were replaced with 2 other ClinVar pairs made the same way (random records of
  the ClinVar 2026-10 VCF through VEP 116 `--pick --refseq`, the notes at the end of
  `tests/benchmark_hgvs.py`), and `inject_and_clean.py --regenerate` rebuilt
  `clean_injection_sample.txt` (1,000 strings, 500 RefSeq and 500 Ensembl). The pool is
  reshuffled per category, so most of the injected cases changed. The re-measure started
  that day reads the new file (`cleaning`, `lovd_comparison`, `clinvar`, `benchmark`). Left:
  - Run `vv_mutalyzer_comparison` (config key `vv_mutalyzer: true`, about 1 h, public
    services). Its committed facts are for the old 998 strings, and the cached responses in
    `output/rest_cache/` no longer match. It measures the services as they are on that day,
    so "using their public APIs in August 2026" in Results has to change with it.
  - Transcribe the per-category rows of `injection_benchmark.csv` (Table S5) again from the
    output of `inject_and_clean.py` and the 3 head-to-heads.
- Fill the placeholders: `[Zenodo DOI]` and `[email]` in `abstract.md`, and the `...` rows of
  Tables S1 and S2 in `supplementary.md`.
- The version-removal ablation of `get_best_transcript_version()` is not reported; if it
  should be, run `benchmark_resolution.py`'s degraded mode and add the counts as a fact.
- HTSeq and Snakemake have no citation; UTA, RefSeq, Ensembl and PyHGVS are cited.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
