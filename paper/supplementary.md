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

The estimate for geographically distant clients in results comes from the median of 20 minimal
requests to each system on an open connection (GET of /capabilities for cdotlib.org and
"SELECT 1" for public UTA). We swapped the {{ benchmark.cdot_rest_round_trip_ms | dp(1) }} ms for
{{ benchmark.uta_remote_round_trip_ms | int }} ms.

For the synthetic error test (Table S3) we only used HGVS strings that VV and Mutalyzer would
accept before errors were added. For instance we use transcript versions the tool supports, and
avoid intronic positions on RefSeq transcripts which Mutalyzer does not accept.

## Supplementary Results

### Transcript versions cited in ClinVar submissions

Percentage of ClinVar historical pairs that resolved submitted c.HGVS to ClinVar's genomic
coordinates by tool and submission date.

| Submitted | Pairs | cdot | UTA | VVTA |
|---|---:|---:|---:|---:|
| 2008-2015 | {{ clinvar_submitted.era_old_n | commas }} | {{ clinvar_submitted.era_old_cdot_pct | pct(1) }} | {{ clinvar_submitted.era_old_uta_pct | pct(1) }} | {{ clinvar_submitted.era_old_vvta_pct | pct(1) }} |
| 2016-2020 | {{ clinvar_submitted.era_mid_n | commas }} | {{ clinvar_submitted.era_mid_cdot_pct | pct(1) }} | {{ clinvar_submitted.era_mid_uta_pct | pct(1) }} | {{ clinvar_submitted.era_mid_vvta_pct | pct(1) }} |
| 2021-2026 | {{ clinvar_submitted.era_recent_n | commas }} | {{ clinvar_submitted.era_recent_cdot_pct | pct(1) }} | {{ clinvar_submitted.era_recent_uta_pct | pct(1) }} | {{ clinvar_submitted.era_recent_vvta_pct | pct(1) }} |

{{ clinvar_submitted.residual_pct | pct(1) }} of the pairs
({{ clinvar_submitted.residual_n | commas }} of {{ clinvar_submitted.full_n | commas }}) still
didn't match ClinVar coordinates after cleaning and version substitution. See Supplementary
Table S4.

## Supplementary Tables

### Table S1: ClinVar's current-version transcript c.HGVS resolved via cdot

The {{ clinvar_vcf.n_pairs | commas }} pairs are c.HGVS from the Name column from ClinVar's
variant_summary ({{ clinvar_vcf._prov.tools.clinvar }}, GRCh38 rows) and the coordinate from
the VCF, joined on AlleleID. They were resolved through cdot
v{{ clinvar_vcf._prov.tools.cdot }}, data {{ clinvar_vcf._prov.tools.cdot_data }} and compared
as VCF coordinates.

| Outcome | Count | % |
|---|---|---|
| Resolved | {{ clinvar_vcf.n_resolved | commas }} | {{ clinvar_vcf.resolved_pct | dp(2) }} |
| Matched (cdot coordinate = ClinVar VCF) | {{ clinvar_vcf.n_correct | commas }} | {{ clinvar_vcf.matched_pct | dp(2) }} |
| Coordinate differs | {{ clinvar_vcf.incorrect | commas }} | {{ clinvar_vcf.incorrect_pct | dp(2) }} |
| Unresolved (no data) | {{ clinvar_vcf.no_data | commas }} | |
| Unresolved (input not parseable / convertible) | {{ clinvar_vcf.error | commas }} | |

Coordinate differences by cause ({{ clinvar_vcf_residual.n_incorrect | commas }} total)

| Cause | Count |
|---|---:|
| Indel normalization | {{ clinvar_vcf_residual.indel_mismatch | commas }} |
| SNV in transcripts with different positions (transcripts have alignment gaps, multiple loci, paralogs) | {{ clinvar_vcf_residual.snv_diff_pos | commas }} |
| Transcript bases that don't align to adjacent exons | {{ clinvar_vcf_residual.unaligned_between_exons | commas }} |
| Indels across 2 exons, biocommons hgvs includes intron bases | {{ clinvar_vcf_residual.long_cdot_allele | commas }} |
| Ambiguous base (IUPAC) | {{ clinvar_vcf_residual.ambiguity_code_allele }} |
| Identical / Reference alt | {{ clinvar_vcf_residual.identity_or_symbolic }} |

### Table S2: Search HGVS classes that fail to parse after cleaning

The {{ cleaning_corpus.residual_n | commas }} HGVS strings in the private search corpus that
could not be cleaned were assigned to one of 9 classes (and "Other")

<!-- include-csv: empirical_results/residual_taxonomy.csv
  {align: {Class: left, Queries: right, "%": right, "Example (synthetic)": left}}
-->

*Methods and limitations:* HGVS strings that still could not be parsed after cleaning were
assigned to a single class (first used if multiple problems). A script
(classify_search_residual.py) was able to classify {{ (search_residual.rule_n - 1) | commas }} and one
author (DML) then classified the remaining by hand ({{ search_residual.hand_n | commas }} total,
{{ search_residual.hand_strings_n | commas }} unique).

### Table S3: Recovery of injected errors, by error type

Rows show an error class used to create synthetic data by injecting into 200 of the
{{ cleaning.inject_sample_size | commas }} public ClinVar c.HGVS strings, or fewer where given
({{ lovd_comparison.n_cases | commas }} cases in total).

Success is measured if original HGVS string is restored. `clean_hgvs()` recovered all
original strings so it is not shown. LOVD top-1 is the first correction suggested by the LOVD
HGVS syntax checker [@LovdHgvsChecker] {{ lovd_comparison.lovd_version }}. VariantValidator
(VV) and Mutalyzer were run through their public REST APIs on
{{ vv_mutalyzer_comparison.service_date }}. Total row is for all cases (unweighted).

<!-- include-csv: empirical_results/injection_benchmark.csv
  align: left
-->

### Table S4: Submitted c.HGVS strings that did not match ClinVar's provided coordinate, by cause

Identified causes for the {{ clinvar_submitted.residual_n | commas }} records (of
{{ clinvar_submitted.full_n | commas }} total) that still did not match ClinVar's genomic
coordinate after cdot's cleaning and version substitution.

| Cause | n |
|---|---|
| No chromosome alignment | {{ clinvar_submitted_residual.version_refused | commas }} |
| Different coordinate | {{ clinvar_submitted_residual.coordinate_drift | commas }} |
| Position outside the transcript or CDS | {{ clinvar_submitted_residual.position_out_of_bounds | commas }} |
| Position on a base that doesn't align to the genome | {{ clinvar_submitted_residual.position_unaligned | commas }} |
| Reference base differs | {{ clinvar_submitted_residual.reference_mismatch | commas }} |
| Valid HGVS, grammar unsupported by biocommons hgvs | {{ clinvar_submitted_residual.grammar_unsupported | commas }} |
| Malformed HGVS | {{ clinvar_submitted_residual.malformed | commas }} |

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
