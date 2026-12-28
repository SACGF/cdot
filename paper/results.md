# Results

## Transcript coverage

Subsequent counts refer to alignments, defined as a specific transcript version aligned to a particular
genome build.
cdot contains {{ coverage.total_count | commas }} total alignments, compared with
{{ coverage.uta_count | commas }} in the latest UTA release (2024),
{{ coverage.improvement_fold | dp(1) }} times as many. This reflects the inclusion of all
archived RefSeq releases, Ensembl transcript versions (UTA includes only unversioned
Ensembl transcripts), and systematically generated alignments for transcript
version and build combinations not available in official releases.

Considering only RefSeq alignments to GRCh37 and GRCh38, cdot provides
{{ coverage.refseq_grch37_grch38_count | commas }} compared with
{{ coverage.uta_grch37_grch38_count | commas }} in UTA
({{ coverage.refseq_grch37_grch38_fold | dp(1) }}x as many) and
{{ coverage.vvta_refseq_grch37_grch38_count | commas }} in VVTA
({{ coverage.refseq_grch37_grch38_vvta_fold | dp(1) }}x as many). VVTA also generates alignments
independently. Comparison of exon and gap structures showed that
{{ splign_comparison.vvta_agree_pct | pct(1) }} of the
{{ splign_comparison.n_vvta_compared | commas }} VVTA alignments that we also generated agreed
with cdot.

GRCh38 has had many releases since {{ sources.grch38_first_release_year }}, resulting in
substantial turnover in RefSeq transcript versions.
Of the {{ coverage.refseq_grch38_official_count | commas }} RefSeq GRCh38 transcript versions in
official releases, just over a third are included in the latest release (Table 1).
Ensembl GRCh38 alone contributes a further {{ coverage.ensembl_unique_count | commas }} transcript
versions, while the inclusion of the T2T reference adds {{ coverage.t2t_unique_count | commas }} alignments.

**Table 1. cdot alignments by source/build.** Alignments are counted once, against the original source. NCBI archived
and cdot (splign) columns are for alignments missing from the official releases.

| Source | Genome build | Number of releases | Alignments | Latest release / official releases | NCBI archived | cdot (splign) |
|---|---|---|---|---|---|---|
| RefSeq | GRCh37 | {{ sources.refseq_grch37_releases | int }} | {{ coverage.refseq_grch37_official_count | commas }} | {{ coverage.refseq_grch37_latest_count | commas }} ({{ coverage.refseq_grch37_latest_pct | pct(0) }}) | {{ coverage.refseq_grch37_knownrefseq_count | commas }} | {{ coverage.refseq_grch37_splign_count | commas }} |
| RefSeq | GRCh38 | {{ sources.refseq_grch38_releases | int }} | {{ coverage.refseq_grch38_official_count | commas }} | {{ coverage.refseq_grch38_latest_count | commas }} ({{ coverage.refseq_grch38_latest_pct | pct(0) }}) | {{ coverage.refseq_grch38_knownrefseq_count | commas }} | {{ coverage.refseq_grch38_splign_count | commas }} |
| RefSeq | T2T-CHM13v2.0 | {{ sources.refseq_t2t_releases | int }} | {{ coverage.t2t_official_count | commas }} | {{ coverage.t2t_latest_count | commas }} ({{ coverage.t2t_latest_pct | pct(0) }}) |  | {{ coverage.t2t_splign_count | commas }} |
| Ensembl | GRCh37 | {{ sources.ensembl_grch37_releases | int }} | {{ coverage.ensembl_grch37_count | commas }} | {{ coverage.ensembl_grch37_latest_count | commas }} ({{ coverage.ensembl_grch37_latest_pct | pct(0) }}) |  |  |
| Ensembl | GRCh38 | {{ sources.ensembl_grch38_releases | int }} | {{ coverage.ensembl_grch38_count | commas }} | {{ coverage.ensembl_grch38_latest_count | commas }} ({{ coverage.ensembl_grch38_latest_pct | pct(0) }}) |  |  |
| Ensembl | T2T-CHM13v2.0 | {{ sources.ensembl_t2t_releases | int }} | {{ coverage.ensembl_t2t_count | commas }} | {{ coverage.ensembl_t2t_latest_count | commas }} ({{ coverage.ensembl_t2t_latest_pct | pct(0) }}) |  |  |
| Total alignments | | | {{ coverage.total_count | commas }} | | | |
| Distinct transcript versions | | | {{ coverage.distinct_count | commas }} | | | |

## ClinVar and clinical resolution accuracy

As a test of resolving c.HGVS to genomic coordinates, we used ClinVar
({{ clinvar_vcf._prov.tools.clinvar }}) variant summary
({{ clinvar_vcf.n_pairs | commas }} pairs, almost all RefSeq). This is an end to end
test of reading GTF/GFFs, converting to JSON then providing them to the biocommons hgvs
library and ensuring we have the same result as NCBI. cdot was able to resolve
{{ clinvar_vcf.resolved_pct | pct(1) }}, and
{{ clinvar_vcf.matched_of_resolved_pct | pct(2) }} of those that resolved matched
ClinVar's provided genomic (VCF) coordinates. The {{ clinvar_vcf.incorrect_pct | pct(2) }}
that resolved to a different coordinate than ClinVar were mostly differences in indel
representation (Supplementary Table S1).

ClinVar regularly releases new VCV XMLs which contain historical submissions (of which
{{ clinvar_submitted.version_not_current_pct | pct(1) }} used non-current transcript
versions). We
used these {{ clinvar_submitted.full_n | commas }} unique pairs as a historical test. cdot
had all but 4 of the non-current transcript
versions used (UTA: {{ clinvar_submitted.not_current_in_uta_pct | pct(1) }},
VVTA: {{ clinvar_submitted.not_current_in_vvta_pct | pct(1) }}) and
matched {{ clinvar_submitted.cdot_resolved_pct | pct(1) }} of provided genomic coordinates
(UTA: {{ clinvar_submitted.uta_resolved_pct | pct(1) }},
VVTA: {{ clinvar_submitted.vvta_resolved_pct | pct(1) }}, see Supplementary Results for submissions by
date range). On a random sample of {{ web_services.vv_accuracy_n | commas }} pairs
(cdot: {{ web_services.sample_cdot_resolved_pct | pct(1) }}, UTA:
{{ web_services.sample_uta_resolved_pct | pct(1) }}, VVTA:
{{ web_services.sample_vvta_resolved_pct | pct(1) }}), VariantValidator matched {{ web_services.vv_resolved_pct | pct(1) }}, the ClinGen Allele
Registry {{ web_services.clingen_resolved_pct | pct(1) }} and Mutalyzer
{{ web_services.mutalyzer_resolved_pct | pct(1) }}, with most of the failures being non-current
versions (ClinGen: {{ web_services.clingen_no_data_not_current_pct | pct(0) }}, Mutalyzer:
{{ web_services.mutalyzer_no_data_not_current_pct | pct(0) }}). From our own
Shariant historical submissions from Australian clinical labs cdot
resolved
{{ historical.cdot_resolved_pct | pct(1) }} vs UTA {{ historical.uta_resolved_pct | pct(1) }} and VVTA
{{ historical.vvta_resolved_pct | pct(1) }} (we had no ground truth genomic
coordinate for these, so this only tests transcript availability).

## Throughput

**Table 2. Throughput by data provider**: median (interquartile range, IQR) HGVS/s with
{{ benchmark.n_repeats | int }} replicates of the identical {{ benchmark.n_pairs | commas }}-pair ClinVar set
with consistent engine and sequence layer (Methods). cdot and local UTA measured on
{{ benchmark.measured_date }}. Public UTA used the first {{ benchmark.uta_remote_n | int }} pairs, and is the
median (IQR) of {{ benchmark.uta_remote_runs_n | int }} runs from {{ benchmark.uta_remote_first_date }} to
{{ benchmark.uta_remote_last_date }}; web services were timed on new pairs to avoid potential caching
issues (Methods, measured on {{ web_services.vv_service_date }}).

| Configuration | Throughput (HGVS/s), median (IQR) |
|---|---|
| UTA: public remote database | {{ benchmark.uta_remote_tps | dp(2) }} ({{ benchmark.uta_remote_tps_q1 | dp(2) }}–{{ benchmark.uta_remote_tps_q3 | dp(2) }}) |
| Mutalyzer: public REST API | {{ web_services.mutalyzer_tps | dp(2) }} ({{ web_services.mutalyzer_tps_q1 | dp(2) }}–{{ web_services.mutalyzer_tps_q3 | dp(2) }}) |
| VariantValidator: public REST API | {{ web_services.vv_tps | dp(2) }} ({{ web_services.vv_tps_q1 | dp(2) }}–{{ web_services.vv_tps_q3 | dp(2) }}) |
| VariantValidator: public REST API (batches of 10) | {{ web_services.vv_batch_tps | dp(2) }} ({{ web_services.vv_batch_tps_q1 | dp(2) }}–{{ web_services.vv_batch_tps_q3 | dp(2) }}) |
| ClinGen Allele Registry: public REST API | {{ web_services.clingen_tps | dp(2) }} ({{ web_services.clingen_tps_q1 | dp(2) }}–{{ web_services.clingen_tps_q3 | dp(2) }}) |
| ClinGen Allele Registry: public REST API (one bulk request) | {{ web_services.clingen_batch_tps | dp(1) }} ({{ web_services.clingen_batch_tps_q1 | dp(1) }}–{{ web_services.clingen_batch_tps_q3 | dp(1) }}) |
| UTA: local Postgres | {{ benchmark.uta_local_tps | int }} ({{ benchmark.uta_local_tps_q1 | int }}–{{ benchmark.uta_local_tps_q3 | int }}) |
| cdot REST (one request per transcript) | {{ benchmark.cdot_rest_tps | int }} ({{ benchmark.cdot_rest_tps_q1 | int }}–{{ benchmark.cdot_rest_tps_q3 | int }}) |
| cdot REST (one batch `prefetch()`, timed with the pairs) | {{ benchmark.cdot_rest_prefetch_tps | int }} ({{ benchmark.cdot_rest_prefetch_tps_q1 | int }}–{{ benchmark.cdot_rest_prefetch_tps_q3 | int }}) |
| cdot local JSON | {{ benchmark.cdot_local_tps | int }} ({{ benchmark.cdot_local_tps_q1 | int }}–{{ benchmark.cdot_local_tps_q3 | int }}) |


A local cdot JSON file containing all {{ coverage.refseq_grch38_count | commas }} RefSeq
GRCh38 transcript versions ({{ benchmark.grch38_file_size_mb | dp(1) }} MB on disk) took
{{ benchmark.grch38_load_time_s | dp(1) }} seconds to initially load, taking up
{{ benchmark.grch38_loaded_memory_gb | dp(2) }} GB of memory. Once loaded, it ran at a median of {{ benchmark.cdot_local_tps | int }}
HGVS/s, and outperformed local UTA by a factor of
{{ benchmark.cdot_local_vs_uta_local_ratio | dp(0) }}.
The remote cdot REST server (without batch requests) ran at {{ benchmark.cdot_rest_tps | int }}
HGVS/s against public UTA's {{ benchmark.uta_remote_tps | dp(2) }}
({{ benchmark.cdot_rest_vs_uta_remote_ratio | int | commas }}x faster). Using batch prefetching,
cdot REST ran at {{ benchmark.rest_prefetch_vs_local_pct | pct(0) }} of the throughput of
local JSON ({{ benchmark.cdot_rest_prefetch_tps | int }} HGVS/s),
{{ benchmark.cdot_rest_prefetch_vs_uta_remote_ratio | int | commas }}x faster than public
UTA.
For UTA, {{ benchmark.uta_remote_round_trip_s_per_hgvs | dp(2) }} s of
~{{ benchmark.uta_remote_s_per_hgvs | dp(1) }} s per HGVS
({{ benchmark.uta_remote_round_trip_pct | pct(0) }}) is round trip, so a closer server would
be marginally faster. Even with client and cdot REST server in the same city, the
round trip to the server accounts for {{ benchmark.cdot_rest_wait_pct | pct(0) }} of the time
({{ benchmark.cdot_rest_wait_ms_per_hgvs | dp(1) }} ms of
{{ benchmark.cdot_rest_ms_per_hgvs | dp(1) }} ms), so individual calls would be much slower
from the other side of the world, though we estimate still
~{{ benchmark.cdot_rest_far_vs_uta_remote_ratio | dp(0) }}x faster than the public UTA server. Batch requests require fewer network trips, so we estimate
they would only be {{ benchmark.cdot_rest_prefetch_far_slower_pct | pct(0) }} slower.
The public HGVS REST services ran at {{ web_services.mutalyzer_tps | dp(2) }} (Mutalyzer)
to {{ web_services.clingen_batch_tps | dp(0) }} HGVS/s (ClinGen Allele Registry, one bulk
request). We are using these services as a way for a user to resolve HGVS without local
transcript data, but it is not a like for like comparison as they also perform validation,
normalization and return other information. These services take a HGVS as a request, while cdot
REST takes transcripts to resolve HGVSs locally, so there will be less than 1 request per HGVS
if they share transcripts ({{ benchmark.cdot_rest_requests_per_hgvs | dp(2) }} requests per HGVS
here, or a single request with prefetch). A local process resolved all {{ benchmark_clinvar_pairs.n_pairs | commas }} ClinVar pairs
in {{ benchmark_clinvar_pairs.wall_min | int }} minutes.

## String cleaning recovers malformed real-world HGVS

We evaluated cdot's HGVS string cleaning against our private search
corpus of {{ cleaning_corpus.corpus_n | commas }} HGVS-like strings entered into
production search boxes on VariantGrid [@VariantGrid] based platforms (Shariant,
variantgrid.com, RUNX1db [@Homan2021], SA Pathology Clinical intranet server) by users
searching for variants. Errors were typically whitespace
and non-printable characters from copy-pasting from Word and PDFs, lost casing,
rearranged syntax and genes and protein pasted before or after (Table 3). Those parseable by
biocommons hgvs rose from {{ cleaning_corpus.as_submitted_pct | pct(1) }} to
{{ cleaning_corpus.after_pct | pct(1) }} after cleaning (rescuing
{{ cleaning_corpus.rescued | commas }} strings, or
{{ cleaning_corpus.rescued_share_pct | pct(0) }} of those that failed originally, see
Supplementary Table S2 for details on what could not be fixed). All parseable strings remained so after cleaning, so it introduced no new parsing errors.

**Table 3. HGVS string errors detected from private search corpus (N =
{{ cleaning_corpus.corpus_n | commas }}) by fix category** ({{ cleaning_corpus.fix_fired_pct | pct(0) }} of searches had
one or more fixes). The last 2 columns count strings that could be parsed only after cleaning.
Multiple fixes can be applied, so the counts add up to more than total.

<!-- include-csv: empirical_results/cleaning_fix_categories.csv
  {align: left, na_rep: ""}
-->


We produced a synthetic test set of invalid HGVS strings with errors weighted by our
production data. In an unfair comparison to benchmark other tools using our own data
set (which we tuned our own tool to fix, so it scores
{{ lovd_comparison.cdot_weighted_pct | pct(0) }}), LOVD {{ lovd_comparison.lovd_version }} fixed
{{ lovd_comparison.lovd_top1_weighted_pct | pct(0) }}. VariantValidator fixed
{{ vv_mutalyzer_comparison.vv_weighted_pct | pct(0) }} and Mutalyzer
{{ vv_mutalyzer_comparison.mut_weighted_pct | pct(0) }} (see Supplementary Table S3). None altered a valid input.

## Transcript version substitution and coordinate safety

Substituting {{ version_stability.refseq_pairs | commas }} consecutive RefSeq transcript
version pairs with no check,
{{ version_stability.refseq_moved_pct | pct(1) }} moved genomic coordinates. In
{{ version_stability.ensembl_pairs | commas }} Ensembl pairs,
{{ version_stability.ensembl_moved_pct | pct(1) }} moved. The version substitution safety
check (Methods) identified all coordinates that moved, with a
{{ version_stability.refseq_unmoved_refused_pct | pct(1) }} false positive rate for RefSeq and
{{ version_stability.ensembl_unmoved_refused_pct | pct(1) }} for Ensembl. Transcript structures were compared
across genome builds: {{ version_stability.refseq_struct_portable_pct | pct(1) }} of RefSeq
and {{ version_stability.ensembl_struct_portable_pct | pct(1) }} of Ensembl transcript
versions were identical across GRCh37, GRCh38 and T2T (Ensembl: GRCh37 and GRCh38 only), so the check is robust even
when the requested transcript version was never aligned to the desired build. The check
flagged {{ version_safety_validation.unsafe_substitutions_pct | pct(1) }} of the
{{ version_safety_validation.n_potential_substitutions | commas }} potential ClinVar
transcript version substitutions. Of the
{{ version_safety_validation.n_safe_substitutions | commas }} that passed the check:
2 results returned no data, all others produced identical genomic coordinates after substitution.
