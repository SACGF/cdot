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
