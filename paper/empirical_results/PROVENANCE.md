# Stored results: provenance

This directory is the checked-in snapshot of measured results for the paper. Each
facts CSV is vertical (`field,value,type`, one row per fact) and is read by the render via
`output/facts/` (see `paper/README.md` for the two build modes). The `type` column
(`percent`, `count`, ...) comes from the field name (`paper/scripts/facts_io.py`); when
editing a frozen file by hand, add a new fact with the type its name implies.

Most of these files are computed by a rule in `paper/Snakefile`
(`snakemake -s paper/Snakefile remeasure`, see `paper/README.md` for the rules, scripts and
config). The rest are **frozen**: counted by hand, transcribed from published papers, or
measured on a private corpus, and only copied into the facts dir. This file records what
the committed numbers were measured on (date, cdot client and data release, ClinVar and UTA
releases) and, for a frozen file, how it was produced. Update the entry when a number is
re-measured.

A CSV whose tool versions the paper cites has a `<name>.provenance.json` sidecar, which the
templates read as `{{ <name>._prov.tools.cdot }}`. The scripts write it: a resolution pass
records the versions it ran with beside its per-variant table, and the scripts that compute
facts from the table pass them on (`write_pass_provenance` in `paper/scripts/facts_io.py`).

The commands below are the ones the rules run, shown with the file names of the measurement.

**Current snapshot (2026-12-23).** Every computed facts CSV (`COMPUTED_FACTS` in
`paper/Snakefile`), `historical.csv`, the re-scored part of `web_services.csv` and the
`*.provenance.json` sidecars come from a `remeasure` run with cdot 0.3.0 from PyPI, the
published data_v0.2.42, ClinVar 2026-12, `uta_20241220` and `vvta_2025_02` (the sidecars and
`versions.csv` hold the versions), with `web_services: true` and `workers: 4`. The UTA and VVTA
passes and the web services' answers are those of 2026-12-15: their inputs did not change. The
public UTA row of Table 2 is pooled from 7 runs (see `benchmark.csv` below). Figure S1
is drawn from these facts. The sections below give how each file is produced; where they give
an older date or release, the numbers have since been replaced by this run.

0.3.0 changes the version substitution check (#357) and no conversion or cleaning code: its VCF and submitted
passes are byte for byte those of 0.2.43, and only timings differ from the 2026-12-22 run. The frozen
`cleaning_corpus.csv` was counted with 0.2.43. `clean_hgvs()` of 0.3.0 gives the same output for every string of
that corpus (checked 2026-12-23).

---

## literature.csv (frozen)

Static constants transcribed from published papers, not measured here.

* `mutalyzer_correct_pct` / `mutalyzer_error_pct` / `mutalyzer_autocorrect_pct`:
  Lefter 2021 (Mutalyzer), the breakdown of the ~26 million unique descriptions
  from five years of production logs (per unique description, not per submission).
  The error figure is 15.8% syntactic plus 25.4% semantic failures of the Name
  Checker.
* `clinvar_variants`, `lof_agreement_pct`, `brca2_accuracy_pct`,
  `uta_remote_tps`, `mane_coverage_pct`, `seqrepo_speedup_fold`: see the citations
  in `paper/references.bib` and `paper/literature/literature_review.md`.
* `shariant_n_labs`: the number of Australian clinical laboratories listed on the Shariant
  website (https://shariant.org.au/, `ShariantSite` in `references.bib`), read by the
  author on 2026-12-03. The page builds its content in the browser, so a plain fetch does
  not show the count.

## clinvar.csv

R2 cdot-vs-UTA ClinVar resolution facts, with a RefSeq-vs-Ensembl breakdown. Two
things are recorded here, deliberately from two samples:

1. Headline rates over the seeded 2,818-variant ClinVar sample (cdot 99.0% vs UTA
   70.3%). Frozen constants from the original cdot+UTA run; the seeded sample is not
   committed (built from a ClinVar download), so these stay frozen.
2. Per-source split, measured on the *committed* `tests/test_data/clinvar_hgvs/*.tsv`
   (500 RefSeq NM_ + 818 Ensembl ENST) so a referee can reproduce it. It shows WHERE
   the gap is: RefSeq is at parity (both hold every cited current version), the whole
   gap is Ensembl (UTA's ENST transcripts are unversioned and aligned to GRCh37 only, by
   `genebuild`, so it holds none of the cited versions).

cdot sequences are served by cdot's own `FastaSeqFetcher` (transcript sequence spliced
from a local genome FASTA), so no pair is dropped for a missing sequence: this covers
the Ensembl transcripts SeqRepo does not hold, and reproduces Ensembl transcript
sequence exactly. The whole committed set is counted (500 RefSeq + 818 Ensembl).

How the per-source columns were measured (GRCh38, cdot 0.2.34 / UTA uta_20241220; re-run
2026-11-05 on PyPI cdot 0.2.37 with data_v0.2.36, identical rates):

```bash
# cdot end-to-end resolution over the committed pairs, --fasta = FastaSeqFetcher:
F=GCF_000001405.39_GRCh38.p13_genomic.fna.gz   # NCBI GRCh38, NC_ contig names
python paper/scripts/benchmark_resolution.py tests/test_data/clinvar_hgvs/clinvar_hgvs_500.tsv \
    --json cdot-0.2.34.refseq.GRCh38.json.gz --fasta $F --out cdot_rs.json
python paper/scripts/benchmark_resolution.py tests/test_data/clinvar_hgvs/clinvar_hgvs_ensembl.tsv \
    --json cdot-0.2.34.ensembl.GRCh38.json.gz --fasta $F --out cdot_en.json
```

cdot: RefSeq 500/500 = 100.0%; Ensembl 816/818 = 99.8% (the 2 misses are Ensembl
patch-scaffold-only transcripts absent from the data, issue #113, not sequence).
Rates identical on 0.2.33 and 0.2.34.

UTA coverage is membership of the exact cited accession.version in UTA's GRCh38
alignment set (biocommons has no version fallback, so holding the exact version is
what UTA resolution requires). Against the UTA GRCh38 alignment dump (`ac` column of
`Homo_sapiens_GRCh38_UTA_20241220.csv`): RefSeq 500/500 = 100.0%, Ensembl 0 (no ENST
rows: the dump is `splign` only, and UTA's `genebuild` ENST alignments are unversioned and
on GRCh37) = 0.0%. The live UTA DB gives the same rates; the offline
cdot-JSON conversion of UTA is NOT used because its splign projection under-counts.

## clinvar_submitted.csv, clinvar_submitted_residual.csv

`uta_missed_2024_2025_*` (added 2026-12-16): the aggregate run again on the final re-measure's
pass tables with the UTA GRCh37 and GRCh38 dump CSVs (`--uta-grch37`, `--uta-grch38`); every
other fact in the file came out unchanged.

R2 submitted-HGVS ClinVar corpus facts: version-age distribution plus the cdot-vs-UTA
comparison on strings as the submitting labs wrote them.

The variant_summary-based corpora take c.HGVS from ClinVar's recomputed `Name` column,
always at the current transcript version, so they are a current-version ceiling. This
corpus instead uses the per-SCV HGVS attributes of the VCV XML (submitted strings
verbatim), joined to the ClinVar VCF coordinate via AlleleID, and tags each pair with
the earliest SCV submission date so it can be sampled by era. The corpus (built from a
ClinVar XML download) is not committed, but a 500-pair seed-42 random sample is
(`tests/test_data/clinvar_hgvs/clinvar_submitted_500.tsv`). Nothing reads it for a
reported number, so it was drawn once (2026-08, ClinVarVCVRelease_2026-06) and is not redrawn with each ClinVar
release.

The cdot-vs-UTA head-to-head is run over the **whole** corpus (no sampling) and broken
down by submission-year era (`era_*` columns); a committed 500-pair random sample
supports quick checks. The full run supersedes the earlier two-sample approach (a
time-bucketed and a random draw); `build_clinvar_submitted_pairs.py` still emits those
draws (`--sample-out` / `--time-bucketed-out`) but R2 now reports the full corpus.

Measured on ClinVarVCVRelease_2026-10 with the data_v0.2.36 RefSeq GRCh38 JSON and local
uta_20241220 (FastaSeqFetcher for cdot, SeqRepo for UTA sequence). The cdot pass is cdot
0.2.37 from PyPI, 2026-11-05. The UTA pass, version age and submitter attribution do not
run cdot resolution code and come from the 2026-11-02 run:

```bash
# corpus: 4,082,030 SCV transcript expressions -> 3,245,277 unique (AlleleID, string)
# pairs; 100% RefSeq, 0 ENST; all dated (2008-2026). The XML path scans to the first
# *transcript* HGVS per assertion, capturing SCVs whose first HGVS attribute is
# genomic/protein (the --scv-csv-dir path drops those).
python paper/scripts/build_clinvar_submitted_pairs.py \
    --xml ClinVarVCVRelease_2026-10.xml.gz clinvar_20261025.GRCh38.vcf.gz \
    clinvar_submitted_pairs.GRCh38.tsv

# version age vs the current annotation release (RS_2025_08): 74.65% not-current;
# of those, cdot GRCh38 holds 99.26% and UTA GRCh38 76.08% (--uta-grch38 added 2026-11-30)
python paper/scripts/compute_submitted_version_age.py clinvar_submitted_pairs.GRCh38.tsv \
    --refseq-grch38 cdot-0.2.36.refseq.GRCh38.json.gz --refseq-allbuilds ... \
    --uta-grch38 Homo_sapiens_GRCh38_UTA_20241220.csv

# full-corpus resolution (VCF-coordinate scoring), cdot (1 h 25 min wall, 634 HGVS/s)
# then UTA (3 h 19 min, 272 HGVS/s):
F=GCF_000001405.39_GRCh38.p13_genomic.fna.gz
python paper/scripts/resolve_clinvar_pass.py clinvar_submitted_pairs.GRCh38.tsv \
    --json cdot-0.2.36.refseq.GRCh38.json.gz --fasta $F --with-fixes --out submitted_full_cdot.csv
UTA_DB_URL=postgresql://postgres@127.0.0.1:5433/uta/uta_20241220 HGVS_SEQREPO_DIR=... \
python paper/scripts/resolve_clinvar_pass.py clinvar_submitted_pairs.GRCh38.tsv \
    --uta --out submitted_full_uta.csv
```

Full head-to-head over 3,245,277 pairs, both sides on the string as submitted (2026-12-10
pass tables, aggregated 2026-12-11): cdot 99.2% vs UTA 81.9% matched; 560,930 resolve
through cdot alone, 64 through UTA alone. `clean_hgvs_with_transcripts` rescues a further 1,468, and 0 pairs
that resolve as written fail after it. Per-era: 2008-2015 cdot 98.6% / UTA 76.2%;
2016-2020 99.3% / 88.9%; 2021-2026 99.2% / 81.1%.

Against the cdot 0.2.36 pass, 2,240 pairs change, all citing (or substituted to) one of
the transcript versions with bases that align to neither of two adjacent exons (#235):
1,404 `no_data` and 832 `error` pairs move to `correct`, 1 `no_data` to `incorrect` and 3
`error` to `no_data` (positions inside the unaligned bases). Most are on versions absent
from the VCF pass, led by VWF `NM_000552.2`, FCGBP `NM_003890.2` and SHANK3
`NM_033517.1`. `uta_only` falls from 971 to 87 because UTA already resolved 884 of them.
The `error` rows were reference or position mismatches downstream of the gap, from the
same `FastaSeqFetcher` omission as in the VCF pass.

Against the cdot 0.2.35 pass, the 0.2.36 pass moved 6,859 pairs to `correct`. 5,808 are `incorrect` rows
citing one of the 4,788 GRCh38 versions whose first exon starts after transcript
position 0, which 0.2.35 resolved shifted by the unaligned length (#230). The other 1,051
(mostly `reference_mismatch` errors) are on minus-strand transcripts with alignment gaps,
whose genome-built sequence `FastaSeqFetcher` assembled wrongly in 0.2.35 (fixed in the
same release). 10 further pairs, all on minus-strand gapped transcripts, change between
non-correct buckets or leave `correct` (1).

The facts CSV is aggregated from the two pass tables by
`paper/scripts/aggregate_clinvar_submitted.py`, joined row by row on the pairs file. A pair counts for cdot and for UTA when its `bucket` (the string as submitted) is
`correct`; `rescued_by_fix` is cdot `bucket != correct` with `fixed_bucket == correct`
(after `clean_hgvs_with_transcripts`), `regressions` the reverse. Eras use the earliest SCV
submission year (2008-2015, 2016-2020, 2021-2026). The version-age columns come from
`compute_submitted_version_age.py` and `n_scv_tx_strings` from
`submitter_attribution.py` (`n_versioned_submissions`). Every percentage is rounded once,
from the counts.

`clinvar_submitted_residual.csv` is derived from the full cdot pass rows with
`fixed_bucket != correct` (23,439 of 3,245,277); the `no_data` bucket is split into
`version_refused` (accession holds other versions, via `get_tx_versions`) vs
`unknown_accession`, `incorrect` maps to `coordinate_drift`, and the `error` bucket is
re-resolved to recover the exception, which `error_class` maps to a class.

Classified again 2026-12-28 from the cdot 0.3.0 pass table (2026-12-23), with no new resolution
pass. It reads sequence from SeqRepo, then the genome FASTA, as the pass does. Of 5,679 pairs:

- position_out_of_bounds 3,279, of which 3,004 are before the start of the transcript
  (2,786 `c.-N`, 218 `n.-N`).
- position_unaligned 49, on 5 transcripts whose alignment leaves out some of their bases
  (`NM_001100631.1` 32, `NM_206808.2` 13).
- reference_mismatch 77.
- grammar_unsupported 286: valid HGVS that biocommons cannot parse, by the DNA recommendations on
  hgvs-nomenclature.org (read 2026-12-28). 283 repeats, 2 deletions with uncertain breakpoints and
  1 insertion made of 2 parts. 9 of the repeats are in the CDS with a unit that is not a multiple
  of 3 bases, which the recommendations advise against, and are left in this class.
- malformed 1,013. 973 do not parse: 672 a single variant in brackets, 144 `dup` or `del` with a
  count, 66 insertions given as a length, 40 repeats with no sequence and 51 others. 40 parse: 13
  insertion positions not adjacent, 13 start after end, 12 deletion length differs from its
  sequence, 2 `c.` on a non-coding transcript.

## submitter_attribution.csv

R2 submitter attribution of absent-from-cdot transcript versions (why version
substitution is needed at all). `paper/scripts/submitter_attribution.py` streams the
VCV XML, attributes each SCV's first RefSeq transcript version to its submitting
laboratory, and flags versions cdot does not hold (same test as
`compute_submitted_version_age.py`). Measured 2026-11-02 (ClinVarVCVRelease_2026-10,
data_v0.2.36 RefSeq GRCh38):

```bash
python paper/scripts/submitter_attribution.py --xml ClinVarVCVRelease_2026-10.xml.gz \
    --refseq-grch38 cdot-0.2.36.refseq.GRCh38.json.gz --out submitter_attribution.csv
```

18,155 of 4,082,030 submissions with a versioned RefSeq transcript (0.445%) cite a version
absent from cdot.
Of 3,028 submitters only 88 ever do; a single laboratory contributes 94.8% of absent-version
submissions, and 82.9% of the 287 distinct absent versions are cited by one submitter
alone (the self-alignment signature). Only the aggregate CSV is committed; the
per-submitter table (`--top-out`, which names laboratories) is NOT checked in.

## benchmark_clinvar_pairs.csv

R3 full-scale throughput of a single local-JSON process over the whole current ClinVar
(g.HGVS, c.HGVS) pair set (`clinvar_pairs.GRCh38.tsv` from ClinVar 2026-10, a local install
of `main` at `f32110d` labelled cdot 0.2.41, data_v0.2.40's RefSeq GRCh38, local SeqRepo with
fd caching), with
`paper/scripts/benchmark_clinvar_pairs.py`: 2 passes, each in a fresh process, give
`mean_tps` and `wall_min` (both the mean of the passes) and `runs_diff_pct` (the percent
difference between the fastest and the slowest). Run alone on the machine with
`UTA_DB_URL` unset.

```bash
HGVS_SEQREPO_DIR=... SEQREPO_FD_CACHE_MAXSIZE=128 \
python paper/scripts/benchmark_clinvar_pairs.py clinvar_pairs.GRCh38.tsv \
    --json cdot-0.2.40.refseq.GRCh38.json.gz --out benchmark_clinvar_pairs.csv
```

Measured 2026-12-10 in the `remeasure` run: passes of 652.5 and 661.0 HGVS/s (wall 7,024
and 6,935 s), so `n_pairs` 4,583,798; `resolved_pct` 99.5; `mean_tps` 657 HGVS/s;
`wall_min` 116; `runs_diff_pct` 1.3. The pass resolves
with SeqRepo as the sequence source; the VCF pass uses `FastaSeqFetcher`. A pass differs
more between days on this VM than between passes of one run: the 2026-11-05 run (cdot
0.2.37, data_v0.2.36) gave 629 to 633 HGVS/s. The controlled backend comparison (local
JSON vs prefetched REST) stays in Table 1 / `benchmark.csv`.

Derived row: `uta_remote_days` (`n_pairs` divided by `benchmark.csv`'s `uta_remote_tps`,
in days: the same pass against the public remote UTA): 584 at 0.0913 HGVS/s.
`benchmark_clinvar_pairs.py --derive-only --measured <measured rows> --out benchmark_clinvar_pairs.csv
--benchmark-csv benchmark.csv` adds it to the measured rows (rule `benchmark_clinvar_pairs_facts`).

## injection_benchmark.csv, residual_taxonomy.csv, cleaning_fix_categories.csv (table CSVs, not facts)

Multi-row table CSVs rendered inline by the `<!-- include-csv: ... -->` directive in
`supplementary.md` (Tables S2 and S3) and `results.md` (Table 3, frozen with
`cleaning_corpus.csv`), so the numbers live in a CSV rather than hardcoded
in the markdown. `vibepaper`'s fact loader skips multi-row CSVs, so these are not `{{ }}`
facts; edit the CSV to change the table.

* `injection_benchmark.csv` (Table S3): per-category recovery of LOVD /
  VariantValidator / Mutalyzer on the injection benchmark (`clean_hgvs()` recovers every case, so has
  no column). Body rows from the LOVD / VV / Mutalyzer head-to-heads; the **Total** row is
  the frozen aggregate (matches `lovd_comparison.csv` / `vv_mutalyzer_comparison.csv`).
  `make_injection_table.py` (rule `injection_benchmark`) writes it from their JSON.
* `residual_taxonomy.csv` (Table S2): the residual classes of the private cleaning corpus,
  counted from the `classify_search_residual.py` worksheet (see `search_residual.csv`).
  Percentages are of the 888 residual queries. The worksheet's `Grammar gap` class is the row
  "Valid HGVS, unsupported by biocommons".

## search_residual.csv

How the Table S2 classes were given: `classify_search_residual.py` (rule `search_residual`,
with `private_dir`) over `cdot_private/combined_search_hgvs.csv`. It writes the worksheet
`cdot_private/residual_to_classify.csv`, one row per unique string that fails to parse after
cleaning, with `rule_class` and `rule` where a rule decides it. Classes typed by hand go in
`hand_class`, which a re-run keeps. Run 2026-12-22 with cdot 0.2.43 from PyPI: no rule decides 33 strings, which DML
classified. DML also gave a class to 33 strings a rule decides, which agree
with the rule on 25. The corpus is without the searches `process_search_hgvs.py` drops as not HGVS:
ontology and gene IDs (`HGNC:` and a symbol), URLs, genomic coordinates with no variant,
SPDI, file and sample names, and pasted text of 8 words or more. That is 111 queries, leaving
37,494 rows. 110 of them failed to parse before and after cleaning. The other is a pasted
sentence that cleaning took a variant out of. 3 more queries (2 strings) were classified
`Non-HGVS` by hand and are left out, so `nonhgvs_n` of `cleaning_corpus.csv` is 114.

`residual_taxonomy.csv` sums the `queries` column of the worksheet per class (the rule's
class where there is one, else the hand class), less the one query the provider-verified
prefix restoration rescues (a Bad accession row with no `NM` prefix), so it is over the 888
of `residual_n` while `failing_n` is 889.

## cleaning_corpus.csv (frozen, Tier 2)

Updated 2026-12-22 for cdot 0.2.43 from PyPI, over the same corpus (37,491 queries). The same
counting script run with cdot 0.2.42 gives the numbers of 2026-12-21 below exactly. 34,553
parse as submitted, cleaning rescues 2,049 and the provider-verified restoration is taken as
still 1 (`rescued` 2,050), none regress, and 888 still fail (`residual_n`). 46 more queries are
rescued than with 0.2.42. In Table 3 `FIXED_LEGACY_SUBSTITUTION` (7 rescued) is in "other",
which is counted as 42 fired and 18 rescued. A fix fired on 2,478 queries (`fix_fired_pct`).
The `residual_*_pct` shares are of the 888: incomplete 591, fixable 197, grammar gap 90, other
10.

Updated 2026-12-21, with the cdot main checkout, over the corpus `process_search_hgvs.py`
now builds (37,494 rows) less the 3 queries classified `Non-HGVS` by hand: `corpus_n`
37,491, 34,553 parse as submitted, cleaning rescues 2,003 and the provider-verified
restoration 1 (`rescued` 2,004), none regress, and 934 still fail (`residual_n`). The rescued
counts of Table 3 are unchanged. Its "% of all searches" column and `fix_fired_pct` (2,447
rows with a WARNING-level fix) are recounted over the 37,491 with the grouping below. The
`residual_*_pct` shares are summed from `residual_taxonomy.csv`: incomplete = Truncated + No
reference (590), fixable = Edit syntax + Bad accession + Concatenated + Insertion (length
only) + Wrong character + Brackets (240), grammar gap (91), other (13). The paragraphs below
describe earlier corpora.

R4 production cleaning-corpus headline numbers, transcribed from a deterministic run of
`cdot_private/analyze_cleaning.py` (`clean_hgvs()` plus provider-verified accession
restoration) over the private search-box corpus (issue #112). Not reproducible here (the
corpus is private); these are the literal constants R4 / Table 3 / Table S2 render from.

`corpus_n` (37,517) is the loosely-HGVS search-box corpus after removing a small residue
of non-HGVS input (88 queries: pasted URLs, report templates, prose, file names) that slipped the
collection regex and is a data-collection artifact, not something cleaning could fix
(issue #112 feedback). Removing it from the denominator: as-submitted parseable
`as_submitted_pct` 92.1%, after-cleaning `after_pct` 97.4% (`gain_pct` +5.3%, `rescued`
2,004 = `rescued_share_pct` ~68% of the `failed_pp` 7.9 points that failed
as-submitted, `regressions` 0 parseable rows made unparseable), residual `residual_n` 960 (`residual_pct` 2.6%); `nonhgvs_n` 88.
The three `residual_*_pct` shares are of the 960 residual queries, summed from the Table S2
classes (`residual_taxonomy.csv`): incomplete = Truncated + No reference (595), fixable =
Edit syntax + Bad accession + Trailing / concatenated + Insertion (length only) (264),
grammar gap = Grammar gap (101).

Updated 2026-12-15 to a new export of the search logs (`cdot_private`
`csv/hgvs_search_2026-12-15`, the earlier one moved to `csv/hgvs_search_2026-06-23`), with
the cdot 0.2.42 checkout. Every row of the earlier corpus is in the new one, which adds
4,853 rows (37,605 in all). `process_search_hgvs.py` now also strips the
`slowest: Variant/HGVS N s` suffix that one server has logged since 2026-11-04 (216 rows),
which otherwise made a valid search fail. 0.2.42 reproduces the earlier numbers on the
earlier corpus exactly (1,832 rescued, 964 still failing before the exclusions below, and
the Table 3 counts), so only the new rows move them: 172 more are rescued (none
non-HGVS), none regress, and 84 still fail. `resolve_missing_accession_prefix` rescues none of the 84. Table 3 is recounted the same
way as below over the whole corpus (fired) and the rescued rows, less the one rescued
non-HGVS row (structural punctuation, wrapper and protein suffix), plus the provider-verified
restoration; `fix_fired_pct` is rows with any WARNING-level fix (2,540 of 37,517). The
paragraphs below describe the earlier corpus.

Updated 2026-12-09 for PyPI cdot 0.2.40 by comparing `clean_hgvs()` on every corpus row
between 0.2.37 and 0.2.40: 4 more rows are rescued, none regress, and 3 other rows (2 of
them non-HGVS) are cleaned differently but still fail. The 4 are a transcript variant
followed by a protein description, which `STRIPPED_PROTEIN_SUFFIX` now removes, so they
leave the Trailing / concatenated class of Table S2 (36 to 32) and Table 3 gains 4 in
protein suffix and 1 each in structural punctuation and wrapper (one row has all three).
Recomputing Table 3 from the 0.2.37 results gave the committed counts. The
provider-verified restoration was not run again and is taken as still 1. The paragraph
below describes the 0.2.36 measurement this started from.

Measured 2026-11-04 with PyPI cdot 0.2.36 (`combined_search_hgvs.csv`, 32,752 rows):
`clean_hgvs()` takes 29,956 parseable rows to 31,784 (1,828 rescued, 0 regressed, 968
still failing), and provider-verified accession-prefix restoration
(`resolve_missing_accession_prefix` against the 0.2.36 RefSeq GRCh38 JSON) rescues 1 more.
Three rows of the excluded 81 are non-HGVS strings that cleaning changes: a pasted report
row holding two variants (twice), which still fails to parse, and a sentence quoting one
variant, from which 0.2.36 extracts it. That one is not counted as a rescue. So
`rescued` = 1,828 - 1 + 1 and `residual_n` = 968 - 1 - (81 - 1). cdot 0.2.35 parsed the
report row too, keeping only its first variant, and gives the same `rescued`,
`residual_n` and Table 3 counts once all three are excluded. The same procedure on PyPI cdot 0.2.33 reproduces the
previous snapshot (1,721 rescued, 994 residual) and the previous Table 3 row counts exactly.

Table 3 groups the rescued rows by `HGVSFixCode` (a row counts once per category). In the
order of its rows, the groups are structural punctuation, whitespace, wrapper, reconstruction,
protein suffix, genomic ref in parens, prefix/kind, base re-casing, other, and the
provider-verified restoration:
whitespace `STRIPPED_WHITESPACE`; structural punctuation `FIXED_SEPARATOR_TYPO`,
`STRIPPED_SURROUNDING_PUNCTUATION`, `FIXED_MULTIPLE_COLON`, `STRIPPED_UNBALANCED_BRACKETS`,
`FIXED_MULTIPLE_DOT`, `FIXED_MULTIPLE_UNDERSCORE`, `STRIPPED_LEADING_JUNK`,
`STRIPPED_BUILD_NAME`, `REPLACED_UNICODE_DASH`, `DROPPED_EMPTY_VERSION`,
`FIXED_PREFIX_COLON`, `FIXED_MULTIPLE_KIND`; wrapper `SWAPPED_GENE_TRANSCRIPT`,
`FIXED_GENE_WRAPPER`, `WRAPPED_GENE_SYMBOL`, `UPPERCASED_TRANSCRIPT`; reconstruction
`RECONSTRUCTED_STRUCTURE`; protein suffix `STRIPPED_PROTEIN_SUFFIX`; genomic ref in parens
`DROPPED_GENOMIC_REF_IN_PARENS`; base re-casing `UPPERCASED_BASES`; other
`DROPPED_DEL_DUP_COUNT`, `LOWERCASED_MUTATION_TYPE`; prefix/kind `ADDED_N_PREFIX`,
`ADDED_TRANSCRIPT_UNDERSCORE`; plus the one provider-verified restoration. Refresh by
re-running the procedure above and editing this CSV and `cleaning_fix_categories.csv`
(Table 3), and `residual_taxonomy.csv` from the `search_residual.csv` worksheet.

Table 3's "% of all searches" column and `fix_fired_pct`, measured 2026-12-09 with cdot
0.2.40 (repository checkout): the same loop as `analyze_cleaning.py` (parse, `clean_hgvs()`
with no provider, parse again), counting a row for a category when any of its fix codes
is returned, whatever the row's outcome. The grouping is the one above, with
`ADDED_MISSING_KIND` added to prefix/kind (it fires on 18 rows that still fail, so it is
in no rescued count). Restricted to rescued rows, the loop reproduces the Table 3 counts
exactly. Fired / rescued / parsed as submitted anyway / still failing: structural
punctuation 756 / 691 / 3 / 62; whitespace 739 / 663 / 0 / 76; wrapper 392 / 288 / 90 /
14; reconstruction 322 / 243 / 1 / 78; protein suffix 159 / 143 / 0 / 16; genomic ref in
parens 59 / 57 / 0 / 2; prefix/kind 127 / 47 / 62 / 18; base re-casing 119 / 42 / 72 / 5;
other 32 / 11 / 21 / 0. A fix in at least one category fired on 2,307 rows (7.1% of
32,671). The provider-verified restoration was not run again and is taken as 1 row.
Percentages are of `corpus_n`. The per-row labels of the 81 non-HGVS rows were not kept,
so they are removed by shape: the sentence row above, and the 21 still-failing rows of 5
or more whitespace-separated tokens (pasted prose and report text, each with a fix fired).
The other 59 are among the still-failing rows and could lower a count further. No
still-failing row with a fix fired holds a URL, and dropping every such row that has
neither an accession nor a c./g. position changes one figure at 1 decimal place, structure
reconstruction (1.0% to 0.8%).

## historical.csv (Tier 2, computed only with the private corpus)

Historical clinical-lab resolution benchmark (cdot vs UTA). The source corpus is the
set of HGVS descriptions imported into the Shariant platform: real, patient-derived
clinical-lab classifications that are NOT shareable, so a referee cannot regenerate
these numbers (hence Tier 2). They were produced by resolving the full corpus against
a local cdot RefSeq+Ensembl JSON and a locally loaded UTA (uta_20241220), identical
biocommons engine, pure coordinate projection. Reproduction (on a machine with the
private corpus):

```bash
UTA_DB_URL=... HGVS_SEQREPO_DIR=... python paper/scripts/benchmark_historical.py \
    shariant_imported_alleles_uniq-2026-12-15.txt \
    --json cdot.refseq.grch38.json.gz cdot.ensembl.grch38.json.gz \
    --uta-uri postgresql://uta:uta@localhost:5432/uta/uta_20241220
```

Measured 2026-08-14 (cdot data 0.2.34, refseq+ensembl GRCh38 JSON; re-run 2026-11-05 on
PyPI cdot 0.2.37 with data_v0.2.36, identical after rounding: cdot resolves 16 more strings
than on 0.2.36, the 16 that only UTA resolved before): cdot 99.6% vs UTA
93.7% over 36,010 strings; of the 2,141 (5.9%) cdot resolves and UTA does not, 98.6%
are RefSeq historical versions UTA holds no GRCh38 alignment for, 1.3% Ensembl, 0.1%
other. The jump from the previous measurement (97.5% on 0.2.33-era data, 2026-06-18)
is the #51 historical GRCh38 RefSeq alignments plus the #95 UTA-source restore; the
corpus itself also grew slightly (35,695 -> 36,010 lines). The corpus source mix,
per-source rates and the cdot-only cause split come from `benchmark_historical.py`'s
`--out` JSON (`source_mix`, `cdot.by_source`, `uta.by_source`,
`head_to_head.cdot_only_by_cause`); `n_unique_tx` / `n_multi_version` are counted from
the corpus accessions.

`oldest_classification_years` is not from the benchmark. The oldest classification in
Shariant has a last curation date of 2011-10-25 (reported by the author, 2026-12-07), which
is 15 whole years before that day.

## clinvar_vcf.csv, clinvar_vcf_residual.csv

Full-ClinVar cdot-only resolution accuracy scored against the ClinVar VCF coordinate
(R1 / Supplementary S1). Built by `paper/scripts/build_clinvar_pairs.py` (joining
variant_summary c.HGVS to the VCF ground truth via AlleleID) and resolved by
`paper/scripts/resolve_clinvar_pass.py` over the full pair set (rule `vcf_pass`);
`summarize_clinvar_pass.py --facts-out` counts the table into `clinvar_vcf.csv`.
Measured 2026-11-05: ClinVar `variant_summary` and `clinvar_20261025.GRCh38.vcf.gz`,
cdot 0.2.37 from PyPI, data_v0.2.36 RefSeq GRCh38, FastaSeqFetcher (1 h 53 min wall).
Comparing `c_to_g` output as a VCF tuple (via biocommons Babelfish) is
representation-robust (3'-shift, equivalent del/dup spellings) and is defined even for
the ClinVar variants whose CLNHGVS uses tandem-repeat `ref[N]` or identity `=`
notation the HGVS parser cannot read.

4,583,798 pairs: 99.46% resolved, and of those 99.954% match the ClinVar VCF
coordinate exactly. `clinvar_vcf_residual.csv` breaks the 2,082 incorrect rows down by
cause with `paper/scripts/categorize_vcf_residual.py` (pairs TSV, the pass table and
`--json` the release file; first matching rule wins: transcript with unaligned bases
between two exons, identity or symbolic ALT, IUPAC ambiguity code at the same position,
cdot allele over 10 bases longer than ClinVar's, ClinVar SNV, other indel).

Against the cdot 0.2.36 pass, rows change only on the seven transcripts with transcript
bases that align to neither of two adjacent exons (SHANK3 `NM_001372044.2`,
`NM_001401501.2`, `NM_003890.3`, `NM_001137667.2`, `NM_001405666.3`, `NM_033517.1`,
`NM_173600.2`), which 0.2.36 refused with "Exons X and Y are not adjacent" (#235).
2,077 `no_data` rows move: 1,815 to `correct`, 232 to `incorrect`, 30 to `error`. A further
708 `error` rows move, 705 to `correct` and 3 to `no_data`: these sit downstream of the
gap, where `FastaSeqFetcher`, which builds the transcript from the same exon alignment,
left out the unaligned bases in 0.2.36, so the cited reference base or position failed
validation. Re-resolving the 232 `incorrect` rows through local UTA (uta_20241220): 199
give the same coordinate as UTA, 29 cite versions UTA has no alignment for, and 4
differ from UTA, 3 of them matching ClinVar. Those 3 are SHANK3 intronic offsets from
`c.1530` (eg `NM_001372044.2:c.1530-280dup`). In the RefSeq alignment cdot uses, the 39
bases are unaligned and `c.1530` is one of them (cdot appends them to the end of exon
10), while UTA's alignment (like ClinVar's numbering) aligns `c.1530` to the first base
of exon 11 and leaves fewer bases unaligned. The new errors come from the same
difference: 29 are intronic offsets anchored on an unaligned base, where biocommons/hgvs
takes its alignment-gap path, drops the offset and raises `IndexError` (7 on SHANK3
`c.1530-N`, which UTA resolves correctly; 22 on versions UTA does not hold), and 1 is a
deletion spanning the gap (`ValueError`). The 3 new `no_data` rows and 38 that stay `no_data` cite a position
inside the unaligned bases, which `FastaSeqFetcher` cannot read from the genome
(`GenomeMismatchError`). Analysis writeup: `paper/notes/clinvar_diff_coordinates.md`.
`--examples-out` writes the first 20 rows of each category to
`clinvar_vcf_residual_examples.csv` (public ClinVar data) for inspecting by hand. Of the 68
`ambiguity_code_allele` rows, ClinVar's VCF writes the ALT with N in all of them. 27 cite an
R/Y/K/M/B/V/D/H code in the c.HGVS; the 16 of those on minus-strand transcripts are also
wrong against ClinVar's g.HGVS, because bioutils `reverse_complement` leaves ambiguity
codes uncomplemented (c.315G>Y maps to g.C>Y, not g.C>R; biocommons/bioutils#121). The other 41 are long
insertions holding N runs. Of the 71 `long_cdot_allele` rows, 67 are c. ranges whose two
ends are in different exons (eg `NM_000059.4:c.8331_8332del`, c.8331 being the last base of
an exon), which biocommons HGVS maps to a genomic deletion that includes the intron
(`g.32363533_32370402del`); 2 have intronic offsets, and 2 are ClinVar joins of a
multi-base deletion to an SNV.

## clinvar_residual_positions.csv

Where along the CDS the residual `incorrect` projections of that same full-ClinVar VCF
pass (cdot 0.2.37, 2026-11-05) sit, binned into deciles (1 = 5'-most tenth) against the `correct` rows' baseline
distribution, with 5'UTR / 3'UTR / non-coding citations counted separately. Companion
to the version-bump positional drift in `positional_drift.csv`. Produced by
`paper/scripts/bin_residual_positions.py` from the per-variant table of the run above
plus the same release JSON.gz.

## clinvar_source_breakdown.csv

Per-source resolution outcome breakdown of the full-ClinVar pass (Supplementary S1),
produced by `paper/scripts/summarize_clinvar_pass.py` from the same per-variant table.
A table (one row per transcript source plus a total), not a facts file.
Not rendered by any template; it supports the Table S1 caveat that the Ensembl share of
`variant_summary` is zero. Regenerated 2026-11-05 from the 2026-11-05 pass table (cdot
0.2.37 from PyPI, data_v0.2.36, ClinVar 2026-10); its totals equal `clinvar_vcf.csv`.

## genomic_mismatch.csv (frozen)

Cause breakdown of the residual `incorrect` bucket under the *older* g.HGVS string
comparison, produced by `paper/scripts/categorize_genomic_mismatches.py`. It shows
that most string mismatches are representation differences rather than cdot
coordinate errors (raw 0.513% vs genuine 0.025%). Superseded for the headline numbers
by the VCF-coordinate scoring in `clinvar_vcf.csv`, kept as the supporting analysis.

## version_safety_validation.csv

Empirical ClinVar validation of safe transcript-version substitution (R5b): take every
ClinVar variant where another version of its transcript exists and
`is_version_substitution_safe` calls the V->W substitution safe, resolve under W, and
confirm the genomic coordinate is identical to resolving under V. Produced by
`paper/scripts/validate_safe_versions.py` from the full-ClinVar per-variant table
above. A VCF-format pass table is compared as a VCF tuple (Babelfish). Measured
2026-11-05 on the 2026-10 VCF pass (PyPI cdot 0.2.37, data_v0.2.36 RefSeq GRCh38,
FastaSeqFetcher; 3 h 40 min wall):

```bash
python paper/scripts/validate_safe_versions.py vcf_pass_cdot.csv \
    --json cdot-0.2.36.refseq.GRCh38.json.gz --fasta $F \
    --out version_safety_validation.csv --show-changes
```

4,345,081 variants have another version of their transcript; 8,411,749 substitutions are
called safe and tested, 8,411,000 resolve under the substitute (749 do not, which is not
a coordinate change), and 0 move the coordinate. Against the 0.2.36 run (4,342,420
variants, 8,409,757 tested, 8,403,420 resolved, 6,337 unresolved, 0 moved), the only
client change is #235, so both shifts come from transcripts with bases that align to
neither of two adjacent exons: more VCF-pass rows on them resolve and so enter the test,
and substitutes onto them now resolve. The structural Tier-1 claim of
`version_stability.csv` becomes an observed zero error rate.

Measured again 2026-12-23 with PyPI cdot 0.3.0, data_v0.2.42 and the ClinVar 2026-12 VCF pass of cdot
0.2.43 (`--workers 4`, 64 min). 4,371,021 variants, 12,653,488 potential substitutions, 2,324,263
refused (18.4%, 26.4% with 0.2.43, which compared the gaps of the whole CDS), 10,329,225 accepted, 0
moved the coordinate and 2 did not resolve (`NM_012335.4` to `.1`).

`n_potential_substitutions` is every (variant, other version) pair the check was asked
about: the ones it accepted (`n_safe_substitutions`) plus the ones it refused
(`n_unsafe_substitutions`). `unsafe_substitutions_pct` is the refused share of it.

## adoption.csv (frozen)

Count of public GitHub projects outside SACGF whose own code imports the cdot Python
package or loads cdot JSON, split by language. Counted by hand on 2026-11-20 from GitHub
code search, the SACGF/cdot dependents page and deps.dev, with each repository read to
confirm the use. The rule, the queries, every counted project with the file that shows
the use, and the ones excluded (and why) are in `paper/notes/cdot_adoption_census.md`.
`n_ensembl_projects` (6) counts the projects whose code loads cdot's Ensembl data, checked on
2026-12-15 by reading each counted project's clone (the note's "Ensembl" section).
Public GitHub only, so a lower bound. To refresh, repeat the searches in that note,
re-check each project, and update the CSV, the note and `census_date`.

`n_interface_projects` and `n_interface_implementers` count public projects that use
biocommons/hgvs's data-provider layer (implement, subclass, wrap or consume it) and the
subset that implement or subclass a provider. They come from the survey in
biocommons/hgvs#958 (same 2026-11-20 snapshot, public GitHub only, so a lower bound), and
include SACGF and biocommons projects, unlike `n_projects`.

---

## Release-file, cleaning and Table 1 results

### coverage.csv

Run again 2026-12-23 over data 0.2.42 (rule `coverage`), which adds the alignment gap counts (`*_gapped_*`: alignments
with an indel between transcript and genome in any exon, over all RefSeq alignments to the build, `XM_`/`XR_` included).
Every other fact is unchanged.

`paper/scripts/compute_coverage.py` over the release JSON.gz files. Committed snapshot: data 0.2.36, measured 2026-10-13 (counts
identical to 0.2.34, as no transcript sources were added between them); re-run
2026-11-04 on PyPI cdot 0.2.36, identical. `uta_count` (and so `improvement_fold`) is
`uta_alignments.total_count` (below).

### uta_alignments.csv (frozen)

`paper/scripts/count_uta_alignments.py` against a local `uta_20241220`, measured 2026-12-09.
It counts UTA's alignments on the 3 genome builds cdot covers in cdot's unit, a transcript
version aligned to a build, with every alignment method and every contig of the build, so
UTA gets the largest figure it can be given (SACGF/cdot_private#3). Each transcript version is counted once
per build, however many contigs or methods it is aligned by (about 8,000 per build on
GRCh37 and GRCh38 are on more than one contig).

- GRCh37 153,534: `splign`, plus the transcripts aligned only by `blat`, `splign-manual` or
  `BLAST` (the BIC accessions `U14680.1` and `U43746.1`).
- GRCh38 148,692.
- T2T-CHM13v2.0 89,126, all `splign`. biocommons HGVS resolves on them
  (`AssemblyMapper(assembly_name="T2T-CHM13v2.0")`, checked with `NM_000059.4` on hgvs
  1.5.7).

All are RefSeq `NM_`/`NR_` except the 2 BIC accessions and, on GRCh37 and GRCh38, UTA's 37
mitochondrial transcripts (`NC_012920.1_<start>_<end>`), which cdot's files also hold 37 of.

Not counted:

- UTA's 164,601 Ensembl alignments (`unversioned_ensembl_count`: method `genebuild`, GRCh37
  only). Their accessions have no version, so they cannot resolve an HGVS that cites a
  versioned Ensembl transcript. Counting them would give 555,953 and 4.1x.
- Alignments to assemblies cdot does not cover (CHM1_1.1 34,096 transcripts, HuRef `AC_`
  contigs 33,841) and to RefSeqGene (`NG_`) records.

`splign_chromosome_count` (301,271) is what the data build's 2 UTA dumps hold: `splign`
alignments on the 24 chromosomes of GRCh37 and GRCh38.

### clinvar_submitted.csv, version_stability.csv, version_safety_validation.csv, coverage.csv (2026-12-12)

Run again on 2026-12-12 (cdot 0.2.41 from PyPI, data_v0.2.40, ClinVar 2026-10,
SACGF/cdot_private#4). Both submitted passes read sequence from SeqRepo and from the
genome FASTA for what SeqRepo lacks. The UTA table is identical, row for row, to the
SeqRepo-only one it replaces (no UTA pair was served by the FASTA). The cdot table has 15
more matched pairs than the FASTA-only one (3,220,385), with 314 pairs moving from a
reference-mismatch error to a coordinate that differs from ClinVar's; the FASTA served
35,775 resolved pairs on 772 transcripts SeqRepo does not hold. The earlier tables are
kept beside the new ones (`*.seqrepo-only.csv`, `*.fasta-only.csv`).
`validate_safe_versions.py` was run for the first time on the released client and gave
the committed numbers. `version_stability.csv` gained the counts behind the moved and
refused percentages, and `coverage.csv` the RefSeq GRCh37 + GRCh38 comparison.

### vvta_alignments.csv (frozen)

`paper/scripts/count_uta_alignments.py` against a local restore of VVTA `vvta_2025_02`
(schema 1.1), measured 2026-12-12, the same query and unit as `uta_alignments.csv`. VVTA's
Ensembl transcripts are versioned, so they are counted: GRCh37 151,283 RefSeq and 147,119
Ensembl, GRCh38 175,980 RefSeq and 195,857 Ensembl, no T2T. Left out, as for UTA:
alignments to RefSeqGene (`NG_`) records (14,515 transcripts).

### benchmark.csv, benchmark_uta_remote_runs.csv

Current: 2026-12-23 with cdot 0.3.0, the public UTA row pooled. `benchmark_uta_remote_runs.csv` has a row for each
run of the public UTA in which every pass finished without a connection error, `tps` being the median of its 5 passes
over the first 25 pairs. The row in Table 2 is the median and IQR of those 7 medians (their mean is 0.104), and the
round trip and query facts are the medians of the runs that measured them. The server, the schema (`uta_20241220`)
and the pairs are the same in every run. In the runs of 2026-12-10 and 2026-12-12, 1 of the 25 pairs gave no data. The
medians of 2026-12-10 to 2026-12-15 are recovered to 4 decimals from the ratios stored with them; the others were
only stored to 2. Left out: 2 runs of 2026-12-14 and 2 of 2026-12-15 with connection errors, and the run of
2026-12-13, whose median was overwritten (its log has only 1 decimal).

The paragraphs below describe earlier snapshots.

Measured 2026-12-12 (cdot 0.2.41 from PyPI, data_v0.2.40 GRCh38 RefSeq, cdotlib.org on data
0.2.40, every row including the public UTA one). The prefetch row times the `prefetch()`
call with the pass. The client was in the ARDC Nectar Research Cloud, Adelaide zone.
cdotlib.org answered from Cloudflare's Adelaide edge (`cf-ray` code ADL, 1.8 ms away by
TCP traceroute, the route leaving Nectar through AARNet), and the public UTA host
(`uta.biocommons.org`) is an AWS us-west-2 address. Log:
`/data/clinvar/2026-10/remeasure-2026-12-09/benchmark-2026-12-12.log`. The paragraph below
describes the earlier snapshot.

`paper/scripts/compute_benchmark.py`. Committed snapshot measured 2026-11-05 (cdot
0.2.37 from PyPI, data_v0.2.36 GRCh38 RefSeq, uta_20241220 local, public
uta.biocommons.org remote, cdotlib.org REST, biocommons engine, one shared local SeqRepo
with fd caching), run alone on the machine with `UTA_DB_URL` unset, since
`uta.connect()` with no URL reads that variable and would turn the remote row local:
median (q1, q3) HGVS/s over 5 passes of the committed 500-pair set (remote UTA: first
25 pairs). See R3 / Table 1. The remote UTA row does not depend on the cdot client and
is kept from the 2026-11-03 run (`--skip-uta-remote` on 2026-11-04 and 2026-11-05;
with `--uta-remote-from` the script takes the remote rows from the committed file). Against the 0.2.36 snapshot every row moves by 3% or less (local JSON
744 -> 741, REST 111 -> 108, prefetched REST 733 -> 746, local UTA 186 -> 187), within
run-to-run variation; one local UTA repeat dropped to 107 HGVS/s, which the median
absorbs.

The derived facts `cdot_local_vs_uta_local_ratio`, `cdot_rest_vs_uta_remote_ratio`,
`cdot_rest_prefetch_vs_uta_remote_ratio` and `rest_prefetch_vs_local_pct` feed the R3 and abstract wording ("about four times",
"nearly three orders of magnitude", "within 2%"). A full run computes them from the
unrounded medians; the committed values were computed from the rounded medians above with
`compute_benchmark.py --derive-only benchmark.csv`, which is also the step to run after
merging rows from separate runs.

### version_stability.csv, positional_drift.csv

`paper/scripts/compute_version_stability.py`, data 0.2.42, PyPI cdot 0.3.0, 2026-12-23. It measures
every accession with 2 or more coding versions on GRCh38. A sample of 12,000 accessions is not
stable between data releases: 1 more accession in the sorted list gives a different sample, and
the partial-drift deciles rest on 165 RefSeq and 49 Ensembl pairs. Over all accessions data 0.2.41 and
0.2.42 give nearly the same RefSeq numbers (moved 4.1% and 4.0%, partial drift 0.8% in both, last
partial decile 36.1% in both). Those shares left out pairs with an alignment gap in either version. The
committed ones include them, comparing only bases with a coordinate in both versions: 187,510 RefSeq pairs
(174,159 without), 5.8% moved, 1.8% partial. Ensembl has no gaps, so its numbers are the same.

The `*_check_*` counts come from the all-builds files, where a version that is only on another build
separates two GRCh38 versions, so they cover fewer pairs than `*_pairs`. Run on the RefSeq GRCh38 file,
the check refuses all 10,877 pairs that moved.

`*_struct_portable_pct` is over every coding version with a CDS structure on 2 or more builds
(`*_struct_portable_n`), identical on all of them. `*_struct_portable_builds` is how many builds
those versions cover: 3 for RefSeq, and 2 for Ensembl, which has no coding version on both T2T and
another build. RefSeq between GRCh38 and one other build is 99.1% (GRCh37) and 99.3% (T2T), over
accessions with 2 or more versions.

### cleaning.csv

`paper/scripts/inject_and_clean.py` over public ClinVar c.HGVS committed to this repo.
Fully reproducible, no inputs needed.

### lovd_comparison.csv

`paper/scripts/lovd_head_to_head.py`. Committed snapshot measured 2026-12-10 (a local
install of `main` at `f32110d`, labelled cdot 0.2.41) on the 1,000-string sample, LOVD HGVS
syntax checker v1.2.2 (commit 4cd074ba9cbd), PHP 8.5.

### vv_mutalyzer_comparison.csv

`paper/scripts/vv_mutalyzer_head_to_head.py` against the public VariantValidator and
Mutalyzer services, with responses cached in `output/rest_cache/`. Measured 2026-12-10 on a
1,000-string sample (all 3,419 injected cases and the originals). On 2026-12-24 the 149
originals that a service rejected with no error injected were swapped (see
below) and only their 570 cases were sent again. The answers of 2026-12-10 to
the other cases are no longer all in the cache, so the scores were put together from both runs:
each service fixes all or none of the cases of an error type that it accepts, except the
redundant del/dup count (both) and the lowercased accession (Mutalyzer), which were completed
case by case. VariantValidator answers 3 of the separator typo cases with HTTP 500 each time;
they count as not fixed. Running the script again would send the missing cases.

The sample is the seeded 1,000 of the committed pairs with the swaps of
`paper/scripts/injection_sample_swaps.tsv` (original, reason, replacement) applied, chosen by
`swap_injection_originals.py` with ClinVar 2026-12: 37 on Ensembl transcripts not in
VariantValidator's database, and 112 with an intronic position on a RefSeq transcript, which
Mutalyzer rejects as `EINTRONIC`. `cleaning.csv` counts them (`inject_swapped_*`).

### web_services.csv

`paper/scripts/web_service_pass.py` against the public VariantValidator, Mutalyzer and ClinGen
Allele Registry, measured 2026-12-15 (`*_service_date`) in the final re-measure. Accuracy is on
a seeded (42) 1,000 of the ClinVar 2026-12 submitted pairs, one request at a time, scored against
ClinVar's coordinate. The one-at-a-time throughput rows come from those 1,000 requests (1 / median
seconds per request, IQR over requests). The batch rows (`*_batch_*`) are 5 passes of a new 75
committed pairs each (pairs 26 to 475), through VariantValidator's batch request (10
pipe-delimited variants per GET) and ClinGen's anonymous bulk POST, so no request repeats one a
service has seen. `*_no_data_not_current_pct` is the share of no-data pairs whose version is not
the current one, and `sample_{cdot,uta,vvta}_*` scores the local passes on the same 1,000 pairs.
VariantValidator returned HTTP 503 or 500 for 26 consecutive requests during the run (a server
outage); failed requests are not cached, so the rule was run again the same day and those 26 were
sent again and answered.

### sources.csv

`paper/scripts/compute_sources.py` over `generate_transcript_data/cdot_transcripts.yaml`.
Fully reproducible, no inputs needed.
