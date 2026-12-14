# Results

## Transcript coverage

Subsequent counts are of alignments: a transcript version aligned against a particular
genome build.
cdot has {{ coverage.total_count | commas }} total alignments compared to
{{ coverage.uta_count | commas }} in the latest 2024 UTA release,
{{ coverage.improvement_fold | dp(1) }} times as many. This gain comes from ingesting every
archived RefSeq release, bringing in Ensembl transcript versions (UTA only has unversioned
Ensembl transcripts), and systematically performing our own alignments for transcript
version / build combinations that were not officially released. Only counting RefSeq GRCh37
and GRCh38, cdot provides
{{ coverage.refseq_grch37_grch38_count | commas }} compared to UTA with
{{ coverage.uta_grch37_grch38_count | commas }},
{{ coverage.refseq_grch37_grch38_fold | dp(1) }}x as many. UTA and VVTA also produce
some of their own alignments, comparing against cdot's exon/gaps UTA's
{{ splign_comparison.n_uta_compared | commas }} alignments agree
{{ splign_comparison.uta_agree_pct | pct(1) }} of the time, VVTA's
{{ splign_comparison.n_vvta_compared | commas }} alignments agree
{{ splign_comparison.vvta_agree_pct | pct(1) }}.
GRCh38 has had many releases since {{ sources.grch38_first_release_year }}, so transcript
versions have churned.
Of the {{ coverage.refseq_grch38_official_count | commas }} RefSeq GRCh38 transcript versions, just
over a third are in the latest release (Table 1).
Ensembl GRCh38 alone accounts for {{ coverage.ensembl_unique_count | commas }} transcript
versions. T2T brings in {{ coverage.t2t_unique_count | commas }} additional alignments.

**Table 1. cdot alignments by source/build.**

| Source | Genome build | Number of releases | Alignments | In latest release |
|---|---|---|---|---|
| RefSeq | GRCh37 | {{ sources.refseq_grch37_releases | int }} | {{ coverage.refseq_grch37_official_count | commas }} | {{ coverage.refseq_grch37_latest_count | commas }} ({{ coverage.refseq_grch37_latest_pct | pct(0) }}) |
| RefSeq | GRCh38 | {{ sources.refseq_grch38_releases | int }} | {{ coverage.refseq_grch38_official_count | commas }} | {{ coverage.refseq_grch38_latest_count | commas }} ({{ coverage.refseq_grch38_latest_pct | pct(0) }}) |
| RefSeq | T2T-CHM13v2.0 | {{ sources.refseq_t2t_releases | int }} | {{ coverage.t2t_official_count | commas }} | {{ coverage.t2t_latest_count | commas }} ({{ coverage.t2t_latest_pct | pct(0) }}) |
| Ensembl | GRCh37 | {{ sources.ensembl_grch37_releases | int }} | {{ coverage.ensembl_grch37_count | commas }} | {{ coverage.ensembl_grch37_latest_count | commas }} ({{ coverage.ensembl_grch37_latest_pct | pct(0) }}) |
| Ensembl | GRCh38 | {{ sources.ensembl_grch38_releases | int }} | {{ coverage.ensembl_grch38_count | commas }} | {{ coverage.ensembl_grch38_latest_count | commas }} ({{ coverage.ensembl_grch38_latest_pct | pct(0) }}) |
| Ensembl | T2T-CHM13v2.0 | {{ sources.ensembl_t2t_releases | int }} | {{ coverage.ensembl_t2t_count | commas }} | {{ coverage.ensembl_t2t_latest_count | commas }} ({{ coverage.ensembl_t2t_latest_pct | pct(0) }}) |
| NCBI knownrefseq | GRCh37 | {{ sources.refseq_grch37_knownrefseq_files | int }} | {{ coverage.refseq_grch37_knownrefseq_count | commas }} | |
| NCBI knownrefseq | GRCh38 | {{ sources.refseq_grch38_knownrefseq_files | int }} | {{ coverage.refseq_grch38_knownrefseq_count | commas }} | |
| cdot (splign) | GRCh37 | | {{ coverage.refseq_grch37_splign_count | commas }} | |
| cdot (splign) | GRCh38 | | {{ coverage.refseq_grch38_splign_count | commas }} | |
| cdot (splign) | T2T-CHM13v2.0 | | {{ coverage.t2t_splign_count | commas }} | |
| Total alignments | | | {{ coverage.total_count | commas }} | |
| Distinct transcript versions | | | {{ coverage.distinct_count | commas }} | |

## ClinVar and clinical resolution accuracy

As a test of resolving c.HGVS to genomic coordinates, we used ClinVar
({{ clinvar_vcf._prov.tools.clinvar }}) variant summary
({{ clinvar_vcf.n_pairs | commas }} pairs, almost all RefSeq). cdot was able to resolve
{{ clinvar_vcf.resolved_pct | pct(1) }}, and
{{ clinvar_vcf.matched_of_resolved_pct | pct(2) }} of those that resolved matched
ClinVar's provided genomic (VCF) coordinates. The {{ clinvar_vcf.incorrect_pct | pct(2) }}
that resolved to a different coordinate than ClinVar were mostly differences in indel
representation, and paralog transcripts with multiple loci (Supplementary Table S4).

ClinVar regularly release new VCV XMLs which contain historical submissions (of which
{{ clinvar_submitted.version_not_current_pct | pct(1) }} used non-current transcript
versions). We
used these {{ clinvar_submitted.full_n | commas }} unique pairs as a historical test. cdot
had {{ clinvar_submitted.not_current_in_cdot_pct | pct(1) }} of the non-current transcript
versions used (UTA: {{ clinvar_submitted.not_current_in_uta_pct | pct(1) }},
VVTA: {{ clinvar_submitted.not_current_in_vvta_pct | pct(1) }}) and
matched {{ clinvar_submitted.cdot_resolved_pct | pct(1) }} of provided genomic coordinates
(UTA: {{ clinvar_submitted.uta_resolved_pct | pct(1) }},
VVTA: {{ clinvar_submitted.vvta_resolved_pct | pct(1) }}, see Supplementary Results for submissions by
date range). From our own
Shariant historical submissions from Australian clinical labs cdot
resolved
{{ historical.cdot_resolved_pct | pct(1) }} vs UTA {{ historical.uta_resolved_pct | pct(1) }} and VVTA
{{ historical.vvta_resolved_pct | pct(1) }} (we had no ground truth genomic
coordinate for these, so this only tests transcript availability).

## Throughput

**Table 2. End-to-end HGVS resolution throughput by transcript backend**: median
(interquartile range, IQR) HGVS/s over {{ benchmark.n_repeats | int }} timed passes of the identical
{{ benchmark.n_pairs | commas }}-pair ClinVar set, engine and sequence layer held
constant (Methods). The public remote UTA row uses the first
{{ benchmark.uta_remote_n | int }} pairs of the same set, measured on
{{ benchmark.measured_date }}.

| Configuration | Throughput (HGVS/s), median (IQR) |
|---|---|
| UTA: public remote database | {{ benchmark.uta_remote_tps | dp(2) }} ({{ benchmark.uta_remote_tps_q1 | dp(2) }}–{{ benchmark.uta_remote_tps_q3 | dp(2) }}) |
| UTA: local PostgreSQL | {{ benchmark.uta_local_tps | int }} ({{ benchmark.uta_local_tps_q1 | int }}–{{ benchmark.uta_local_tps_q3 | int }}) |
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
({{ benchmark.cdot_rest_vs_uta_remote_ratio | int }}x faster). Using batch prefetching,
cdot REST ran at {{ benchmark.rest_prefetch_vs_local_pct | pct(0) }} of the throughput of
local JSON ({{ benchmark.cdot_rest_prefetch_tps | int }} HGVS/s),
{{ benchmark.cdot_rest_prefetch_vs_uta_remote_ratio | int | commas }}x faster than public
UTA. A local process resolved all {{ benchmark_clinvar_pairs.n_pairs | commas }} ClinVar pairs
in {{ benchmark_clinvar_pairs.wall_min | int }} minutes.

## String cleaning recovers malformed real-world HGVS

We evaluated HGVS string cleaning against our private real-world
corpus of {{ cleaning_corpus.corpus_n | commas }} HGVS-like strings entered into
production search boxes on VariantGrid [@VariantGrid] based platforms (Shariant,
variantgrid.com, RUNX1db [@Homan2021], SA Pathology Clinical intranet server) by users
searching for variants. Errors were typically whitespace
and non-printable characters from copy-pasting from Word and PDFs, lost casing,
rearranged syntax and genes and protein pasted before or after (Table 3). Those parseable by
biocommons HGVS rose from {{ cleaning_corpus.as_submitted_pct | pct(1) }} to
{{ cleaning_corpus.after_pct | pct(1) }} after cleaning (rescuing
{{ cleaning_corpus.rescued | commas }} strings, or
{{ cleaning_corpus.rescued_share_pct | pct(0) }} of those that failed originally, see
Supplementary Table S6 for details on what could not be fixed). All parseable strings remained so after cleaning.

**Table 3. Fixes applied across the production corpus (N = {{ cleaning_corpus.corpus_n | commas }}).** Each row is a
cleaning fix category. "% of all searches" is the share of all queries in which the fix
fired, whether or not the query then parsed (a fix fired in
{{ cleaning_corpus.fix_fired_pct | pct(0) }} of queries). The last 2 columns are the
number of rescued queries in which it fired and its share of the
{{ cleaning_corpus.rescued | commas }} rescued queries. Categories overlap
(a single query may need several fixes), so the counts sum to more than the total.

<!-- include-csv: empirical_results/cleaning_fix_categories.csv
  {align: left, na_rep: ""}
-->


We produced a synthetic test set of invalid HGVS strings with errors weighted by our
production data. In an unfair comparison to benchmark other tools using our own data
set (which we tuned our own tool to fix, so it scores
{{ lovd_comparison.cdot_weighted_pct | pct(0) }}), LOVD {{ lovd_comparison.lovd_version }} fixed
{{ lovd_comparison.lovd_top1_weighted_pct | pct(0) }}. Using their public APIs on
{{ vv_mutalyzer_comparison.service_date }} VariantValidator fixed
{{ vv_mutalyzer_comparison.vv_weighted_pct | pct(0) }} and Mutalyzer
{{ vv_mutalyzer_comparison.mut_weighted_pct | pct(0) }} (see Supplementary Table S5). None altered a valid input.

## Transcript version substitution and coordinate safety

Substituting {{ version_stability.refseq_pairs | commas }} consecutive RefSeq transcript
version pairs with no check,
{{ version_stability.refseq_moved_pct | pct(1) }} moved genomic coordinates. In
{{ version_stability.ensembl_pairs | commas }} Ensembl pairs,
{{ version_stability.ensembl_moved_pct | pct(1) }} moved. The version substitution safety
check (Methods) identified all coordinates that moved, with a
{{ version_stability.refseq_unmoved_refused_pct | pct(2) }} false positive rate for RefSeq and
{{ version_stability.ensembl_unmoved_refused_pct | pct(0) }} for Ensembl (see Supplementary
Table S9). Details are in
Supplementary Results and Supplementary Figure S1. Transcript structures were compared
across genome builds: {{ version_stability.refseq_struct_portable_pct | pct(1) }} of RefSeq
and {{ version_stability.ensembl_struct_portable_pct | pct(1) }} of Ensembl transcript
versions were identical across GRCh37, GRCh38 and T2T, so the check is robust even
when the requested transcript version was never aligned to the desired build. The check
flagged {{ version_safety_validation.unsafe_substitutions_pct | pct(1) }} of the
{{ version_safety_validation.n_potential_substitutions | commas }} potential ClinVar
transcript version substitutions. The
{{ version_safety_validation.n_safe_substitutions | commas }} that passed the check
produced identical genomic coordinates after substitution.
