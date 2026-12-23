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

### Version substitution

The check has 4 steps for a coding transcript.

1. **CDS structure.** The requested version's CDS structure (the CDS length and the lengths
   of the coding exon segments, in transcript coordinates) must equal the substitute's. The
   structure is almost always the same on every build (Results), so the requested version
   can be read from any build that has it.
2. **Alignment gaps.** An alignment gap (a transcript-vs-genome indel) that is in one
   version and not the other shifts every coding base downstream of it, so the CDS alignment
   gaps of the two versions must match up to the variant's position. A gap after the
   position cannot move it and is not compared. Alignment gaps are RefSeq only, present in
   {{ coverage.refseq_grch37_gapped_pct | pct(1) }} (GRCh37) and
   {{ coverage.refseq_grch38_gapped_pct | pct(1) }} (GRCh38) of transcript versions.
3. **Genomic placement.** When both versions are on the requested build, they must be on the
   same contig with the same genomic CDS coordinates.
4. **UTR.** A 5' or 3' UTR position can move when only the UTR changes, so for a cited UTR
   position that UTR must have the same length and the same alignment gaps in both versions.

### Evaluation

Accuracy and throughput were measured with the scripts in `paper/scripts/`. Results
marked **[private data]** are aggregate counts from private production data. They are
stored as fixed values that a reader cannot regenerate. Every other result can be
reproduced from public data with the scripts.

**Version substitution.** The version substitution results were measured with cdot
{{ version_safety_validation._prov.tools.cdot }}, the first version that compares alignment
gaps only up to the variant's position. The other results were measured with cdot
{{ versions.cdot_version }}. The conversion code is the same in both.

**Throughput.** The Results estimate for a distant client gives each cdotlib.org request the public UTA's round trip time
({{ benchmark.uta_remote_round_trip_ms | int }} ms) in place of the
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
cite the most superseded versions, and lower on the newest than on 2016-2020. In 2024 and
2025, the 2 years with the most pairs, the
{{ clinvar_submitted.uta_missed_2024_2025_n | commas }} pairs UTA does not match mostly cite
a version UTA aligns to GRCh37 only
({{ clinvar_submitted.uta_missed_2024_2025_grch37_only_pct | pct(1) }}), or one it has no
chromosome alignment for
({{ clinvar_submitted.uta_missed_2024_2025_no_chrom_pct | pct(1) }}), rather than one it
aligns to GRCh38 ({{ clinvar_submitted.uta_missed_2024_2025_grch38_pct | pct(1) }}).

The residual {{ clinvar_submitted.residual_pct | pct(1) }} after cleaning and version
substitution ({{ clinvar_submitted.residual_n | commas }} of
{{ clinvar_submitted.full_n | commas }}) is mostly descriptions that do not fit the cited
version (Supplementary Table S8).

### How transcript versions drift

When a coordinate does move it is usually the whole CDS
({{ version_stability.refseq_full_drift_pct | pct(1) }} of RefSeq pairs,
{{ version_stability.ensembl_full_drift_pct | pct(1) }} Ensembl), driven by a re-annotation
of the coding region; the most dangerous case, a partial substitution that mis-places some
variants but not others, is rare ({{ version_stability.refseq_partial_drift_pct | pct(1) }}
of RefSeq pairs, {{ version_stability.ensembl_partial_drift_pct | pct(1) }} Ensembl). Within
that tail the risk is positional: a partial drift keeps a 5' prefix intact up to its first
alignment change and moves what lies downstream (Supplementary Figure S1).

## Supplementary Tables

### Table S4: ClinVar's current-version transcript HGVS resolved through cdot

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

### Table S5: Recovery of injected errors, by error type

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

### Table S6: Search queries that still fail to parse after cleaning, by class

**[private data].** Each of the {{ cleaning_corpus.residual_n | commas }} queries of the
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
reported. The examples are synthesised from public `NM_000059.4` and `NM_001754.5`, and no
corpus string is reproduced.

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

### Table S8: Submitted strings that did not match ClinVar's coordinate, by cause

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

### Table S9: Consecutive transcript versions refused by the version substitution check

Pairs of consecutive coding versions from every accession with 2 or more (Results, Transcript
version substitution and coordinate safety), compared on GRCh38 in the release files that
hold every genome build. A pair moved when any coding base aligned in both versions has a
different GRCh38 coordinate in them. A pair that moved is judged at its first base that
moved, and one that did not at the last coding base the versions share.
The moved counts in Results are from the GRCh38-only files
({{ version_stability.refseq_moved_pairs | commas }} of
{{ version_stability.refseq_pairs | commas }} RefSeq and
{{ version_stability.ensembl_moved_pairs | commas }} of
{{ version_stability.ensembl_pairs | commas }} Ensembl pairs), so they differ slightly
from these. False positives are pairs that did not move but were refused.

| | RefSeq | Ensembl |
|---|---|---|
| Pairs that moved | {{ version_stability.refseq_check_moved_pairs | commas }} | {{ version_stability.ensembl_check_moved_pairs | commas }} |
| Refused by the check | {{ version_stability.refseq_check_moved_refused_pairs | commas }} ({{ version_stability.refseq_drift_flagged_pct | pct(0) }}) | {{ version_stability.ensembl_check_moved_refused_pairs | commas }} ({{ version_stability.ensembl_drift_flagged_pct | pct(0) }}) |
| Pairs that did not move | {{ version_stability.refseq_check_unmoved_pairs | commas }} | {{ version_stability.ensembl_check_unmoved_pairs | commas }} |
| Refused by the check (false positives) | {{ version_stability.refseq_check_unmoved_refused_pairs | commas }} ({{ version_stability.refseq_unmoved_refused_pct | pct(2) }}) | {{ version_stability.ensembl_check_unmoved_refused_pairs | commas }} ({{ version_stability.ensembl_unmoved_refused_pct | pct(2) }}) |
