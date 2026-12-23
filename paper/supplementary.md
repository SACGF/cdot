# Supplementary Material

## Supplementary Methods

### Documentation

- Data sources: https://github.com/SACGF/cdot/blob/main/generate_transcript_data/cdot_transcripts.yaml
- cdot's own splign alignments: https://github.com/SACGF/cdot/blob/main/docs/splign_alignments.md
- JSON format: https://github.com/SACGF/cdot/blob/main/docs/json_data_format.md
- HGVS string cleaning, gene symbol to transcript, REST prefetch: https://github.com/SACGF/cdot/blob/main/docs/advanced_usage.md
- Version substitution: https://github.com/SACGF/cdot/blob/main/docs/transcript_version_safety.md
- Data providers: https://github.com/SACGF/cdot/blob/main/docs/examples_biocommons.md
- Transcript sequences from a genome FASTA: https://github.com/SACGF/cdot/blob/main/docs/fasta_seqfetcher.md
- Scripts and pipeline for the results: https://github.com/SACGF/cdot/blob/main/paper/README.md

### Version substitution

The check has 4 steps for a coding transcript.

1. **CDS structure.** The requested version's CDS structure (the CDS length and the lengths
   of the coding exon segments, in transcript coordinates) must equal the substitute's. The
   structure is almost always the same on every build (Results), so the requested version
   can be read from any build that has it.
2. **Alignment gaps.** An alignment gap (a transcript-vs-genome indel) that is in one
   version and not the other shifts every coding base downstream of it, so the CDS alignment
   gaps of the two versions must match up to the variant's position. A gap after the
   position cannot move it and is not compared.
3. **Genomic placement.** When both versions are on the requested build, they must be on the
   same contig with the same genomic CDS coordinates.
4. **UTR.** A 5' or 3' UTR position can move when only the UTR changes, so for a cited UTR
   position that UTR must have the same length and the same alignment gaps in both versions.

A non-coding transcript has no CDS, so its whole exon structure, alignment gaps and
placement are compared instead.

When the requested version is in no build there is no structure to compare. The check
then looks at the nearest held versions on each side of it. If they place every coding
base at the same coordinate on the requested build, the substitution is accepted. This
is not certain, because a version can change and change back between its neighbours. If
they disagree, or one side is missing, the substitution is refused.

### Evaluation

Accuracy and throughput were measured with the scripts in `paper/scripts/`. Results
marked **[private data]** are aggregate counts from private production data. They are
stored as fixed values that a reader cannot regenerate. Every other result can be
reproduced from public data with the scripts.

**Submitted-string corpus.** `build_clinvar_submitted_pairs.py` builds the submitted-string
corpus (Results, ClinVar and clinical resolution accuracy) from a ClinVar VCV XML release
(ClinVarVCVRelease_{{ versions.clinvar_version }}). For each ClinicalAssertion (SCV) it
keeps, as written, the first RefSeq or Ensembl transcript c. or n. expression among the
`Attribute[@Type="HGVS"]` values. ClinVar does not deduplicate submitted HGVS across SCVs,
so the rows are collapsed to unique (AlleleID, submitted string) pairs, keeping the number
of submissions collapsed and the earliest SCV submission date. Each pair is joined to the
variant's VCF coordinate, and scoring uses that coordinate and not the g.HGVS string,
because a submitted string can spell an indel differently from ClinVar's normalised form.
Both backends read sequence the same way in that comparison: from SeqRepo, and from the
genome FASTA for a transcript SeqRepo does not hold.

**Cleaning.** Cleaning was evaluated on the private search corpus and, as a control that can
be reproduced, with `inject_and_clean.py`. It injects each fix category into a seeded sample
(seed 112) of {{ cleaning.inject_sample_size | commas }} clean, parseable public ClinVar
c.HGVS strings committed to the repository, with at most 200 cases per category.

`lovd_head_to_head.py` runs the injected cases through `clean_hgvs()` and the LOVD HGVS
syntax checker [@LovdHgvsChecker] ({{ lovd_comparison.lovd_version }}, run locally as a PHP
CLI). A case is recovered when the tool's output (for LOVD, its top-ranked correction)
exactly matches the canonical target. biocommons hgvs keeps a gene symbol in parentheses
(`NM_x.y(GENE):c.`) and LOVD removes it, so the comparison ignores the gene symbol on both
sides.

`vv_mutalyzer_head_to_head.py` applies the same cases and scoring rule to the two validation
services that use sequence, VariantValidator [@Freeman2018] and Mutalyzer [@Lefter2021],
through their public REST APIs on {{ vv_mutalyzer_comparison.service_date }}.
VariantValidator has a separate endpoint for Ensembl transcripts, so each request went to
the GRCh38 endpoint for the accession family of the case's target, and a case was recovered
when the validated transcript description equalled the target. Mutalyzer's `normalize`
endpoint returns a corrected and a normalised description, and a case was recovered when
either equalled the target.

**Version substitution.** `compute_version_stability.py` measures version substitution
safety on GRCh38, for each consortium, on every accession that cdot holds at 2 or more
coding versions ({{ version_stability.refseq_accessions | commas }} RefSeq and
{{ version_stability.ensembl_accessions | commas }} Ensembl accessions with a pair to
compare). Coding bases are compared when they have a genomic coordinate in both versions, so
a base that is aligned in only one of them is not compared. The script calls the steps of
the shipped check on each consecutive pair of versions. The check depends on the position,
so a pair that moved is judged at its first base that moved, and a pair that did not move at
the last coding base the two versions share, where every alignment gap before it counts. It
also compares the CDS structure of every coding version aligned to 2 or more genome builds,
and counts a version as identical only when its structure is the same on all of them
({{ version_stability.refseq_struct_portable_n | commas }} RefSeq versions over GRCh37,
GRCh38 and T2T, and {{ version_stability.ensembl_struct_portable_n | commas }} Ensembl
versions over GRCh37 and GRCh38: no Ensembl coding version on T2T is also on another build).
The version substitution results were measured with cdot
{{ version_safety_validation._prov.tools.cdot }}, the first version that compares alignment
gaps only up to the variant's position. The other results were measured with cdot
{{ versions.cdot_version }}. The conversion code is the same in both.

`validate_safe_versions.py` tests the check on ClinVar. It takes the VCF-coordinate ClinVar
pass resolved through cdot's RefSeq GRCh38 file and keeps each variant that resolved under
the cited version and whose transcript cdot holds at another version on GRCh38. Each other
version is a potential substitution, in either direction. The script runs the shipped check
(`is_version_substitution_safe_by_accession()`, given the cited position) on each one and
counts refusals by reason. It rewrites the variant to cite each version the check accepts,
resolves it again with the same provider and genome FASTA, and compares the result with the
coordinate from the cited version as a VCF tuple.

**Throughput.** What is timed is resolution (HGVS parse plus coordinate projection per
string), and in the prefetch row the `prefetch()` call that fills the cache, since a client
makes that call for every batch. Provider setup (JSON load, database connection) and one
untimed pass per configuration are left out.

The share of the REST time spent on round trips is the time inside its requests (network and
server) during the timed passes, timed around each request. The Results estimate for a
distant client gives each cdotlib.org request the public UTA's round trip time
({{ benchmark.uta_remote_round_trip_ms | int }} ms) in place of the
{{ benchmark.cdot_rest_round_trip_ms | dp(1) }} ms measured, with the batch of
{{ benchmark.n_pairs | int }} used here: a larger batch is slowed less. biocommons hgvs
keeps its own cache of the data provider's answers (the last 100 calls of each method). It
is cleared before every timed pass, so each pass fetches every transcript from the provider
again, and the rates are for transcripts the client has not already cached.

## Supplementary Results

### Comparison with VVTA's own alignments

VVTA also aligned some of the versions cdot aligns itself to the same chromosome. Of the
{{ splign_comparison.n_vvta_compared | commas }} alignments compared,
{{ splign_comparison.n_vvta_agree | commas }} are the same in both,
{{ splign_comparison.n_vvta_gap_moved | commas }} have the same exons and indels with an
indel placed differently within an exon, and {{ splign_comparison.n_vvta_differ | commas }}
differ in exon coordinates or indels.

### Current-version ClinVar check

For the current-version check, the committed ClinVar [@Landrum2025] pair sets
({{ clinvar.n_refseq | commas }} RefSeq NM_ and {{ clinvar.n_ensembl | commas }} Ensembl
ENST preferred-transcript descriptions) were resolved through cdot. UTA's rate is membership
of the exact cited accession.version in its GRCh38 alignment set, which is what resolution
through UTA requires.

On RefSeq the two backends were at parity (cdot {{ clinvar.cdot_refseq_pct | pct(1) }}, UTA
{{ clinvar.uta_refseq_pct | pct(1) }}). UTA stores no versioned Ensembl transcripts and no
Ensembl alignments to GRCh38 (its Ensembl set is unversioned and aligned to GRCh37), so on
the Ensembl set it resolved {{ clinvar.uta_ensembl_pct | pct(1) }} against cdot's
{{ clinvar.cdot_ensembl_pct | pct(1) }}.

### Transcript versions cited in ClinVar submissions

The submitted-string corpus has the mix of transcripts that laboratories submitted,
which is all RefSeq (not one submitted string cites an Ensembl transcript; Ensembl
accessions enter ClinVar through the names it computes, not through submitters).
Weighted by submission count,
{{ clinvar_submitted.scv_weighted_not_current_pct | pct(1) }} of submitted strings cite
a superseded version (the {{ clinvar_submitted.version_not_current_pct | pct(1) }} in Results
counts each unique pair once), and {{ clinvar_submitted.base_retired_pct | pct(1) }} cite a
transcript that is no longer annotated at any version. Most submitted traffic is
historical, yet only {{ submitter_attribution.n_absent_versions | int }} cited versions
({{ submitter_attribution.n_absent_version_submissions | commas }} submissions) are absent
from cdot's GRCh38 data.

Of {{ submitter_attribution.n_submitters_total | commas }} submitters only
{{ submitter_attribution.n_submitters_with_absent | int }} ever cite a version cdot lacks,
one large laboratory accounts for {{ submitter_attribution.top1_absent_share_pct | pct(1) }}
of all absent-version submissions, and
{{ submitter_attribution.single_submitter_version_pct | pct(1) }} of the
{{ submitter_attribution.n_absent_versions | int }} distinct absent versions are cited by
one submitter alone. This is what we would expect if a laboratory aligned the transcript to
the genome itself and did not take it from a published release.

By submission date, cdot reproduced the coordinate for
{{ clinvar_submitted.era_old_cdot_pct | pct(1) }} of the oldest (2008-2015) submissions,
{{ clinvar_submitted.era_mid_cdot_pct | pct(1) }} of 2016-2020 and
{{ clinvar_submitted.era_recent_cdot_pct | pct(1) }} of 2021-2026, while UTA reached
{{ clinvar_submitted.era_old_uta_pct | pct(1) }},
{{ clinvar_submitted.era_mid_uta_pct | pct(1) }} and
{{ clinvar_submitted.era_recent_uta_pct | pct(1) }}: lowest on the oldest submissions, which
cite the most superseded versions, and lower on the newest than on 2016-2020 (Figure S2 has
each year). In 2024 and 2025, the 2 years with the most pairs, the
{{ clinvar_submitted.uta_missed_2024_2025_n | commas }} pairs UTA does not match mostly cite
a version UTA aligns to GRCh37 only
({{ clinvar_submitted.uta_missed_2024_2025_grch37_only_pct | pct(1) }}), or one it has no
chromosome alignment for
({{ clinvar_submitted.uta_missed_2024_2025_no_chrom_pct | pct(1) }}), rather than one it
aligns to GRCh38 ({{ clinvar_submitted.uta_missed_2024_2025_grch38_pct | pct(1) }}).

Cleaning had little to rescue on these strings. `clean_hgvs_with_transcripts()` fixed
{{ clinvar_submitted.rescued_by_fix | commas }} of the
{{ clinvar_submitted.full_n | commas }}, with {{ clinvar_submitted.regressions | int }}
regressions.

The residual {{ clinvar_submitted.residual_pct | pct(1) }} after cleaning and version
substitution ({{ clinvar_submitted.residual_n | commas }} of
{{ clinvar_submitted.full_n | commas }}) is mostly descriptions that do not fit the cited
version (Supplementary Table S8).

### Shariant: what cdot resolves that UTA does not

**[private data].** Of the Shariant strings cdot resolved but UTA could not
({{ historical.cdot_only_pct | pct(1) }} of the corpus),
{{ historical.cdot_only_historical_pct | pct(0) }} were RefSeq transcript versions for
which UTA holds no GRCh38 alignment and
{{ historical.cdot_only_ensembl_pct | pct(0) }} were Ensembl transcripts.

### What cleaning could not fix

**[private data].** {{ cleaning_corpus.nonhgvs_n | int }} queries in the private search
corpus were not HGVS (pasted URLs, report templates, prose). They passed the regular
expression that collected the corpus, and are excluded from the counts. The remaining
{{ cleaning_corpus.residual_pct | pct(1) }} ({{ cleaning_corpus.residual_n | commas }}
queries) looked like HGVS and still failed to parse after cleaning. Classified under a fixed
set of classes (Supplementary Table S6), about two thirds is incomplete or reference-less
input that no string-level cleaning can invent, over a fifth is in principle fixable by new
cleaning rules, ~{{ cleaning_corpus.residual_grammar_gap_pct | pct(0) }} is valid HGVS the
biocommons grammar rejects, and the other ~{{ cleaning_corpus.residual_other_pct | pct(0) }}
fits none of the classes. The grammar gap includes uncertain ranges
(`NM_000059.4:c.(67+1_68-1)_(70+1_71-1)del`), which biocommons hgvs parses on its main
branch but not in release {{ versions.hgvs_version }}.

### How transcript versions drift

Weighted by coding base (the chance that a random variant is unaffected by substituting the
next version), safety is {{ version_stability.refseq_pervariant_safety | pct(1) }} (RefSeq)
and {{ version_stability.ensembl_pervariant_safety | pct(1) }} (Ensembl). When a coordinate
does move it is usually the whole CDS
({{ version_stability.refseq_full_drift_pct | pct(1) }} of RefSeq pairs,
{{ version_stability.ensembl_full_drift_pct | pct(1) }} Ensembl), driven by a re-annotation
of the coding region; the most dangerous case, a partial substitution that mis-places some
variants but not others, is rare ({{ version_stability.refseq_partial_drift_pct | pct(1) }}
of RefSeq pairs, {{ version_stability.ensembl_partial_drift_pct | pct(1) }} Ensembl). Within
that tail the risk is positional: a partial drift keeps a 5' prefix intact up to its first
alignment change and moves what lies downstream (Supplementary Figure S1). Drift is also
concentrated: only {{ version_stability.refseq_accessions_drift_pct | pct(1) }} of RefSeq
accessions ({{ version_stability.ensembl_accessions_drift_pct | pct(1) }} of Ensembl) ever
drift, and the 5% of accessions with the most drifting pairs hold
{{ version_stability.refseq_top5_drift_share_pct | pct(1) }} of them
({{ version_stability.ensembl_top5_drift_share_pct | pct(1) }} for Ensembl), so the risky
transcripts form a short, identifiable list that can be flagged or blocklisted.

## Supplementary Tables

### Table S1: RefSeq GFF3 annotation releases

Each NCBI annotation release cdot merges, by genome build (newer releases take precedence).
Numbered releases with a date are updates of that release; the RS_ releases are named by
year and month.

| Genome build | Releases | Annotation releases |
|-------------|---------:|-------------------|
| GRCh37 | {{ sources.refseq_grch37_releases | int }} | {{ sources.refseq_grch37_release_names }} |
| GRCh38 | {{ sources.refseq_grch38_releases | int }} | {{ sources.refseq_grch38_release_names }} |
| T2T-CHM13v2.0 | {{ sources.refseq_t2t_releases | int }} | {{ sources.refseq_t2t_release_names }} |

### Table S2: Ensembl GTF releases

Each Ensembl release cdot merges, by genome build. T2T-CHM13v2.0 annotations are Ensembl
rapid releases, named by year and month.

| Genome build | Releases | Ensembl releases |
|-------------|---------:|-----------------|
| GRCh37 | {{ sources.ensembl_grch37_releases | int }} | {{ sources.ensembl_grch37_release_names }} |
| GRCh38 | {{ sources.ensembl_grch38_releases | int }} | {{ sources.ensembl_grch38_release_names }} |
| T2T-CHM13v2.0 | {{ sources.ensembl_t2t_releases | int }} | {{ sources.ensembl_t2t_release_names }} |

### Table S3: Main fields of the cdot JSON format (data release {{ clinvar_vcf._prov.tools.cdot_data }})

Level is where a field sits: the file (root), a transcript, or one genome build of a
transcript. The full JSON Schema is `docs/cdot-json-schema.json` in the repository.

| Field | Level | Description |
|-------|-------|-------------|
| `schema_version` | root | Schema compatibility version (major.minor checked on load) |
| `transcripts` | root | Dict keyed by transcript accession.version |
| `gene_name` | transcript | Gene symbol |
| `hgnc` | transcript | HGNC ID |
| `biotype` | transcript | Sorted list of transcript types, e.g. `["mRNA", "protein_coding"]` |
| `protein` | transcript | Protein accession.version (coding only) |
| `start_codon` / `stop_codon` | transcript | 0-based transcript (cDNA) CDS start and exclusive end (coding only) |
| `genome_builds` | transcript | Dict keyed by build name (`GRCh37`, `GRCh38`, `T2T-CHM13v2.0`) |
| `contig` | build | Chromosome/contig accession, e.g. `NC_000007.14` |
| `strand` | build | `"+"` or `"-"` |
| `exons` | build | List of `[alt_start, alt_end, exon_id, cds_start, cds_end, gap]`; `gap` records transcript-vs-genome indels, `null` when the exon aligns without one |
| `cds_start` / `cds_end` | build | 0-based genomic CDS coordinates (coding only) |
| `tag` | build | Comma-separated canonical tags from the source, e.g. `MANE_Select,Ensembl_canonical` (MANE Select, MANE Plus Clinical, RefSeq Select, Ensembl canonical) |
| `url` | build | Source annotation file the alignment was taken from |
| `aligned_by` | build | The aligner, when cdot made the alignment itself (eg `splign 2.1.0`) |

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

Of the {{ clinvar_vcf.matched_of_resolved_pct | pct(2) }} match rate among resolved
variants, the {{ clinvar_vcf_residual.n_incorrect | commas }} coordinate differences are
overwhelmingly representation, multi-mapping or alignment choice, not cdot errors:
{{ clinvar_vcf_residual.unaligned_between_exons | commas }} on
{{ clinvar_vcf_residual.unaligned_between_exons_transcripts | int }} transcripts with
transcript bases that align to neither of two adjacent exons, most of them the same
coordinate UTA gives, where ClinVar's numbering distributes the unaligned bases differently;
{{ clinvar_vcf_residual.indel_mismatch | commas }} indel / left-alignment representation
differences; {{ clinvar_vcf_residual.snv_diff_pos | commas }} SNVs concentrated in
{{ clinvar_vcf_residual.snv_diff_pos_transcripts }} transcripts (paralog and copy-number
genes that map to more than one genomic locus);
{{ clinvar_vcf_residual.long_cdot_allele | commas }} alleles much longer than ClinVar's,
almost all c. ranges whose two ends lie in different exons, which biocommons hgvs maps to a
genomic span that includes the intron; {{ clinvar_vcf_residual.ambiguity_code_allele }}
IUPAC ambiguity-code alleles (position matches, only the degenerate base differs); and
{{ clinvar_vcf_residual.identity_or_symbolic }} identity/symbolic alleles.

### Table S5: Recovery of injected errors, by error type

Each row is one error type, injected by `inject_and_clean.py` into the
{{ cleaning.inject_sample_size | commas }} public ClinVar c.HGVS strings (Supplementary
Methods, Evaluation). n is the number of strings it could be injected into, at most 200. A
case is recovered when the tool's output equals the canonical target exactly. LOVD top-1 is
the first correction suggested by the LOVD HGVS syntax checker
{{ lovd_comparison.lovd_version }}. VariantValidator (VV) and Mutalyzer were run through
their public REST APIs on {{ vv_mutalyzer_comparison.service_date }}. The Total row is over
all cases, unweighted. Examples use BRCA2 `NM_000059.4`.

<!-- include-csv: empirical_results/injection_benchmark.csv
  align: left
-->

Weighted by how often each fix rescued a query in an earlier export of the private search
corpus, the totals are {{ lovd_comparison.cdot_weighted_pct | pct(1) }} for `clean_hgvs()`,
{{ lovd_comparison.lovd_top1_weighted_pct | pct(1) }} for LOVD top-1,
{{ vv_mutalyzer_comparison.vv_weighted_pct | pct(1) }} for VariantValidator and
{{ vv_mutalyzer_comparison.mut_weighted_pct | pct(1) }} for Mutalyzer.

LOVD's partial rates come from fixes it makes for one accession family and not the other. It
fixes the gene/transcript swap for RefSeq but not Ensembl accessions, and accession casing
for Ensembl but not RefSeq.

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
(Supplementary Results, "What cleaning could not fix") is given one class from a fixed
set. The {{ cleaning_corpus.nonhgvs_n | int }} queries that are not HGVS are
left out. Percentages are of the {{ cleaning_corpus.residual_n | commas }}.

<!-- include-csv: empirical_results/residual_taxonomy.csv
  align: left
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

### Figure S2: ClinVar submitted strings matched by year of first submission

![](paper/figures/figure2_submitted_by_year.svg)

**Figure S2. ClinVar submitted strings resolved to ClinVar's coordinate through cdot, UTA
and VVTA, by year of first submission.** The {{ clinvar_submitted.full_n | commas }} unique
submitted pairs are grouped by the year of their earliest submission, with the years to 2015
as one group (n pairs under each group). Each bar is the share of a group whose transcript
HGVS, exactly as submitted (no cleaning or version substitution), resolved to ClinVar's
GRCh38 coordinate. UTA is release {{ versions.uta_version }}, and VVTA, VariantValidator's
transcript archive, release {{ versions.vvta_version }}.

### Table S7: `clean_hgvs()` operations

The operations, grouped by what they fix. `clean_hgvs()` runs them in a fixed order that
mixes the groups. Each operation makes one kind of change and records an `HGVSFix` when
it changes the string.

- **Stripping**: stray leading characters before the accession (e.g. a `GRCh38.p2` build tag
  or a stray `#`/`:`), all internal and surrounding whitespace and non-printable characters,
  wrapping quotes/backticks, trailing separators, and brackets only when unbalanced. Also a
  trailing protein description (`NM_000059.4:c.316+5G>A p.Arg106*` →
  `NM_000059.4:c.316+5G>A`), and a chromosome name in front of its own accession (`chr13
  NC_000013.11:g.32316528del` → `NC_000013.11:g.32316528del`).
- **Structural punctuation**: collapsing a doubled colon, dot, or underscore (`NM_000059..4`
  → `NM_000059.4`); normalising a gene symbol wedged between extra colons or stray
  parentheses so that `NM_000059.4:(BRCA2):c.…` becomes the canonical
  `transcript(GENE):c.…`; collapsing a doubled kind token (`c.c.` → `c.`); fixing a comma or
  colon used in place of the kind dot, a period used in place of a substitution `>`, a
  semicolon, underscore, or space used in place of the reference:allele colon
  (`NM_000059.4;c.68del` and `BRCA2 c.68del` → `NM_000059.4:c.68del` / `BRCA2:c.68del`); and
  dropping the dangling dot of an empty transcript version (`NM_000059.:c.68del` →
  `NM_000059:c.68del`).
- **Casing and prefixes**: uppercasing nucleotides in substitutions and del/ins/dup edits
  (`c.123delg` → `c.123delG`), lowercasing an uppercased mutation type, restoring a missing
  `N` prefix (`M_000059.4` → `NM_000059.4`) or transcript underscore, and adding a missing
  `c.`/`g.` kind where the accession type makes it unambiguous.
- **Allele notation**: replacing a typographic dash from a word processor with `-`
  (`c.67–2A>G` → `c.67-2A>G`), and dropping a redundant base count after a ranged del/dup
  (`c.1315_1337dup23` → `c.1315_1337dup`).
- **Reconstruction and gene/transcript cleaning**: a lenient pattern that rebuilds the
  canonical `transcript(gene):kind.variant` shape from a mangled one, and a final step that
  detects and fixes the common clinical mistake of swapping the gene symbol and transcript
  accession (`BRCA2(NM_000059.4):c.…` → `NM_000059.4(BRCA2):c.…`), then dropping a genomic
  accession written in the gene-symbol parentheses (`NM_000059.4(NC_000013.11):c.68del` →
  `NM_000059.4:c.68del`).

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
| Accession absent entirely | {{ clinvar_submitted_residual.unknown_accession | commas }} |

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
