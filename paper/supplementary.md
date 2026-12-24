# Supplementary Material

## Supplementary Methods

### Documentation

- Data sources: https://github.com/SACGF/cdot/blob/main/generate_transcript_data/cdot_transcripts.yaml
- Annotation releases merged for each build: https://github.com/SACGF/cdot/blob/main/docs/release_files.md
- cdot's own splign alignments: https://github.com/SACGF/cdot/blob/main/docs/splign_alignments.md
- JSON format: https://github.com/SACGF/cdot/blob/main/docs/json_data_format.md
- HGVS string cleaning, gene symbol to transcript, REST prefetch: https://github.com/SACGF/cdot/blob/main/docs/advanced_usage.md
- Version substitution: https://github.com/SACGF/cdot/blob/main/docs/transcript_version_safety.md
- Data providers: https://github.com/SACGF/cdot/blob/main/docs/examples_biocommons.md
- Transcript sequences from a genome FASTA: https://github.com/SACGF/cdot/blob/main/docs/fasta_seqfetcher.md
- Scripts and pipeline for the results: https://github.com/SACGF/cdot/blob/main/paper/README.md
- Evaluation details and secondary results: https://github.com/SACGF/cdot/blob/main/paper/notes/evaluation_details.md

### Evaluation

The Results estimate for a distant client gives each cdotlib.org request the
public UTA's round trip time ({{ benchmark.uta_remote_round_trip_ms | int }} ms) in place of the
{{ benchmark.cdot_rest_round_trip_ms | dp(1) }} ms measured, with the batch of
{{ benchmark.n_pairs | int }} used here: a larger batch is slowed less.

## Supplementary Results

### Transcript versions cited in ClinVar submissions

By submission date, cdot reproduced the coordinate for
{{ clinvar_submitted.era_old_cdot_pct | pct(1) }} of the oldest (2008-2015) submissions,
{{ clinvar_submitted.era_mid_cdot_pct | pct(1) }} of 2016-2020 and
{{ clinvar_submitted.era_recent_cdot_pct | pct(1) }} of 2021-2026, while UTA reached
{{ clinvar_submitted.era_old_uta_pct | pct(1) }},
{{ clinvar_submitted.era_mid_uta_pct | pct(1) }} and
{{ clinvar_submitted.era_recent_uta_pct | pct(1) }}: lowest on the oldest submissions, which
cite the most superseded versions, and lower on the newest than on 2016-2020.

The residual {{ clinvar_submitted.residual_pct | pct(1) }} after cleaning and version
substitution ({{ clinvar_submitted.residual_n | commas }} of
{{ clinvar_submitted.full_n | commas }}) is mostly descriptions that do not fit the cited
version (Supplementary Table S4).

## Supplementary Tables

### Table S1: ClinVar's current-version transcript HGVS resolved through cdot

Each pair is a transcript HGVS from the Name column of ClinVar's `variant_summary`
(GRCh38 rows) and the allele's coordinate in ClinVar's VCF, joined on AlleleID. Each HGVS
was resolved through cdot's RefSeq GRCh38 file (cdot {{ clinvar_vcf._prov.tools.cdot }},
data release {{ clinvar_vcf._prov.tools.cdot_data }}; ClinVar
{{ clinvar_vcf._prov.tools.clinvar }}) and scored as a VCF coordinate
(CHROM/POS/REF/ALT) against ClinVar's VCF, so equivalent representations and ClinVar's
tandem repeat and identity notations are not counted as differences. Percentages are of
all {{ clinvar_vcf.n_pairs | commas }} pairs.

| Outcome | Count | % |
|---|---|---|
| Resolved | {{ clinvar_vcf.n_resolved | commas }} | {{ clinvar_vcf.resolved_pct | dp(2) }} |
| Matched (cdot coordinate = ClinVar VCF) | {{ clinvar_vcf.n_correct | commas }} | {{ clinvar_vcf.matched_pct | dp(2) }} |
| Coordinate differs | {{ clinvar_vcf.incorrect | commas }} | {{ clinvar_vcf.incorrect_pct | dp(2) }} |
| Unresolved (no data) | {{ clinvar_vcf.no_data | commas }} | |
| Unresolved (input not parseable / convertible) | {{ clinvar_vcf.error | commas }} | |

The {{ clinvar_vcf_residual.n_incorrect | commas }} coordinate differences by cause:

| Cause | Count |
|---|---:|
| Indel / left-alignment representation | {{ clinvar_vcf_residual.indel_mismatch | commas }} |
| SNV in one of {{ clinvar_vcf_residual.snv_diff_pos_transcripts }} transcripts, mostly paralog and copy-number genes that map to more than one genomic locus | {{ clinvar_vcf_residual.snv_diff_pos | commas }} |
| Transcript bases that align to neither of two adjacent exons, numbered differently by ClinVar ({{ clinvar_vcf_residual.unaligned_between_exons_transcripts | int }} transcripts) | {{ clinvar_vcf_residual.unaligned_between_exons | commas }} |
| Allele much longer than ClinVar's, almost all c. ranges whose two ends lie in different exons | {{ clinvar_vcf_residual.long_cdot_allele | commas }} |
| IUPAC ambiguity code (position matches, only the degenerate base differs) | {{ clinvar_vcf_residual.ambiguity_code_allele }} |
| Identity or symbolic allele | {{ clinvar_vcf_residual.identity_or_symbolic }} |

### Table S2: Search queries that still fail to parse after cleaning, by class

Each of the {{ cleaning_corpus.residual_n | commas }} queries of the
private search corpus that look like HGVS but still fail to parse after cleaning
is given one class from a fixed
set. The {{ cleaning_corpus.nonhgvs_n | int }} queries that are not HGVS are
left out. Percentages are of the {{ cleaning_corpus.residual_n | commas }}.

<!-- include-csv: empirical_results/residual_taxonomy.csv
  {align: {Class: left, Queries: right, "%": right, "What it is (*example*)": left}}
-->

*Method and limitation:* we wrote a script (`paper/scripts/classify_search_residual.py`) to
classify the queries automatically where a simple rule decides the class. The rules
classified {{ search_residual.rule_n | commas }} of the
{{ search_residual.failing_n | commas }} queries that fail to parse after cleaning
({{ search_residual.rule_pct | pct(1) }}). One author (DML) then classified the other
{{ search_residual.hand_n | commas }} by hand ({{ search_residual.hand_strings_n | commas }}
unique strings). A query with more than one problem was given the class of the first,
reading left to right. There was no second rating, so no inter-rater agreement (κ) is
reported. The examples are synthesised from public `NM_000059.4`, and no
corpus string is reproduced.

### Table S3: Recovery of injected errors, by error type

Each row is one error type, injected into 200 of the
{{ cleaning.inject_sample_size | commas }} public ClinVar c.HGVS strings, or fewer where given
({{ lovd_comparison.n_cases | commas }} cases in total). A
case is recovered when the tool's output equals the canonical target exactly. `clean_hgvs()`
recovered every case, so it has no column. LOVD top-1 is
the first correction suggested by the LOVD HGVS syntax checker [@LovdHgvsChecker]
{{ lovd_comparison.lovd_version }}. VariantValidator (VV) and Mutalyzer were run through
their public REST APIs on {{ vv_mutalyzer_comparison.service_date }}. The Total row is over
all cases, unweighted. Examples use BRCA2 `NM_000059.4`.

<!-- include-csv: empirical_results/injection_benchmark.csv
  align: left
-->

The services' sub-100% ceilings in the categories they otherwise fix are service-level
rejections independent of the injected error, measured on the uncorrupted originals:
VariantValidator rejects {{ vv_mutalyzer_comparison.vv_rejected_valid | int }} of the
{{ vv_mutalyzer_comparison.originals_n | commas }} valid originals (all Ensembl transcripts
absent from its vvta_2025_02 database), and Mutalyzer rejects
{{ vv_mutalyzer_comparison.mut_rejected_valid | int }} (`EINTRONIC`: intronic positions on a
RefSeq transcript reference; it resolves intronic Ensembl descriptions). For input it could
not parse, VariantValidator's responses included the LOVD syntax checker's ranked
suggestions in {{ vv_mutalyzer_comparison.vv_lovd_suggestion_cases | commas }} of the
{{ vv_mutalyzer_comparison.n_cases | commas }} cases without applying them, which it has
done since version 4.0.0 [@VariantValidator400].

### Table S4: Submitted strings that did not match ClinVar's coordinate, by cause

The {{ clinvar_submitted.residual_n | commas }} of
{{ clinvar_submitted.full_n | commas }} submitted-string pairs (Results, ClinVar and
clinical resolution accuracy) that still did not match ClinVar's coordinate after
cleaning and version substitution. Pairs that failed with any other error are in no row,
so the counts add up to less than the total.

| Cause | n |
|---|---|
| Cited version has no chromosome alignment in the data (absent, or aligned only to a patch or alt locus), so there is no coordinate to compare | {{ clinvar_submitted_residual.version_refused | commas }} |
| Resolves through the cited historical version to a coordinate that differs from ClinVar's current interpretation | {{ clinvar_submitted_residual.coordinate_drift | commas }} |
| Cited position does not exist on the cited version | {{ clinvar_submitted_residual.position_out_of_bounds | commas }} |
| Cited reference base does not exist on the cited version | {{ clinvar_submitted_residual.reference_mismatch | commas }} |
| Repeat or allele notation the biocommons grammar rejects | {{ clinvar_submitted_residual.grammar_unsupported | commas }} |

## Supplementary Figures

### Figure S1: Coordinate preservation along the CDS between consecutive transcript versions

![](paper/figures/figure_s1_positional_drift.svg)

**Figure S1. Share of coding bases that keep their GRCh38 coordinate between consecutive
transcript versions, by position along the CDS.** Pairs of consecutive versions from every
accession with 2 or more coding versions. Position is the decile of the CDS shared by the
two versions, 1 being the 5'-most tenth. **(A)** Only the pairs where some coding bases move
and others do not ({{ positional_drift.refseq_partial_pairs | commas }} RefSeq and
{{ positional_drift.ensembl_partial_pairs | commas }} Ensembl pairs,
{{ version_stability.refseq_partial_drift_pct | pct(1) }} and
{{ version_stability.ensembl_partial_drift_pct | pct(1) }} of the pairs compared).
Preservation falls with every decile toward the 3' end, from
{{ positional_drift.refseq_partial_decile1_pct | pct(1) }} to
{{ positional_drift.refseq_partial_decile10_pct | pct(1) }} of coding bases for RefSeq and
from {{ positional_drift.ensembl_partial_decile1_pct | pct(1) }} to
{{ positional_drift.ensembl_partial_decile10_pct | pct(1) }} for Ensembl. **(B)** All pairs.
The curve falls only slightly (RefSeq {{ positional_drift.refseq_all_decile1_pct | pct(1) }}
to {{ positional_drift.refseq_all_decile10_pct | pct(1) }}; Ensembl
{{ positional_drift.ensembl_all_decile1_pct | pct(1) }} to
{{ positional_drift.ensembl_all_decile10_pct | pct(1) }}), because most pairs that move move
the whole CDS.
