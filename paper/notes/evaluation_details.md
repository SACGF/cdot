# Evaluation details

How the results in the paper were measured, and secondary results that are not in the paper or its
supplement. The scripts are in `paper/scripts/`, how to run them is in [`paper/README.md`](../README.md), and what
each number was measured on is in [`PROVENANCE.md`](../empirical_results/PROVENANCE.md).

Numbers here are from cdot 0.3.0 with data release 0.2.42, ClinVar 2026-12, UTA `uta_20241220` and VVTA
`vvta_2025_02`, except where another version is given. **[private data]** marks aggregate counts from private
production data, which a reader cannot regenerate.

## Methods

### Submitted-string corpus

`build_clinvar_submitted_pairs.py` builds the corpus from a ClinVar VCV XML release. For each ClinicalAssertion
(SCV) it keeps, as written, the first RefSeq or Ensembl transcript c. or n. expression among the
`Attribute[@Type="HGVS"]` values. ClinVar does not deduplicate submitted HGVS across SCVs, so the rows are collapsed
to unique (AlleleID, submitted string) pairs, keeping the number of submissions collapsed and the earliest SCV
submission date.

Each pair is joined to the variant's VCF coordinate. Scoring uses that coordinate and not the g.HGVS string, because
a submitted string can spell an indel differently from ClinVar's normalised form. cdot, UTA and VVTA read sequence
the same way: from SeqRepo, and from the genome FASTA for a transcript SeqRepo does not hold.

### Cleaning

`inject_and_clean.py` injects each error type into a seeded sample (seed 112) of 1,000 clean, parseable public ClinVar
c.HGVS strings committed to the repository, with at most 200 cases per type. The 2 types with fewer (redundant del/dup
count, uppercased mutation type) only fit strings with a del, dup or similar edit.

The sample holds only strings that VariantValidator and Mutalyzer both accept with no error injected.
`swap_injection_originals.py` swapped the 149 they rejected for ClinVar strings of the same accession type that the
same error types fit: 37 on Ensembl transcripts VariantValidator does not hold, and 112 intronic positions on RefSeq
transcripts, which Mutalyzer does not accept. They are listed in `paper/scripts/injection_sample_swaps.tsv`.

`lovd_head_to_head.py` runs the cases through `clean_hgvs()` and the LOVD HGVS syntax checker (run locally as a PHP
CLI). A case is recovered when the tool's output (for LOVD, its top-ranked correction) exactly matches the canonical
target. biocommons hgvs keeps a gene symbol in parentheses (`NM_x.y(GENE):c.`) and LOVD removes it, so the comparison
ignores the gene symbol on both sides.

`vv_mutalyzer_head_to_head.py` applies the same cases and scoring rule to VariantValidator and Mutalyzer through their
public REST APIs. VariantValidator has a separate endpoint for Ensembl transcripts, so each request went to the GRCh38
endpoint for the accession family of the case's target, and a case was recovered when the validated transcript
description equalled the target. Mutalyzer's `normalize` endpoint returns a corrected and a normalised description,
and a case was recovered when either equalled the target.

The weighted totals in the Results weight each error type by how often its fix rescued a query in an earlier export of
the private search corpus.

LOVD's partial rates come from fixes it makes for one accession family and not the other. It fixes the gene/transcript
swap for RefSeq but not Ensembl accessions, and accession casing for Ensembl but not RefSeq.

### Version substitution

The check and what it catches are in
[`docs/transcript_version_safety.md`](../../docs/transcript_version_safety.md).

`compute_version_stability.py` measures substitution safety on GRCh38, for each consortium, on every accession that
cdot holds at 2 or more coding versions. Coding bases are compared when they have a genomic coordinate in both
versions, so a base that is aligned in only one of them is not compared. The script calls the steps of the shipped
check on each consecutive pair of versions. The check depends on the position, so a pair that moved is judged at its
first base that moved, and a pair that did not move at the last coding base the two versions share, where every
alignment gap before it counts.

It also compares the CDS structure of every coding version aligned to 2 or more genome builds, and counts a version as
identical only when its structure is the same on all of them. No Ensembl coding version on T2T is also on another
build, so Ensembl is compared over GRCh37 and GRCh38 only.

`validate_safe_versions.py` tests the check on ClinVar. It takes the VCF-coordinate ClinVar pass resolved through cdot's
RefSeq GRCh38 file and keeps each variant that resolved under the cited version and whose transcript cdot holds at
another version on GRCh38. Each other version is a potential substitution, in either direction. The script runs
`is_version_substitution_safe_by_accession()`, given the cited position, on each one and counts refusals by reason. It
rewrites the variant to cite each version the check accepts, resolves it again with the same provider and genome FASTA,
and compares the result with the coordinate from the cited version as a VCF tuple.

### Throughput

What is timed is resolution (HGVS parse plus coordinate projection per string), and in the prefetch row the
`prefetch()` call that fills the cache, since a client makes that call for every batch. Provider setup (JSON load,
database connection) and one untimed pass per configuration are left out.

The share of the REST time spent on round trips is the time inside its requests (network and server) during the timed
passes, timed around each request.

biocommons hgvs keeps its own cache of the data provider's answers (the last 100 calls of each method). It is cleared
before every timed pass, so each pass fetches every transcript from the provider again, and the rates are for
transcripts the client has not already cached.

## Secondary results

### cdot's own alignments compared with VVTA's

VVTA also aligned some of the versions cdot aligns itself to the same chromosome. Of the 347 alignments compared, 321
are the same in both, 2 have the same exons and indels with an indel placed differently within an exon, and 24 differ
in exon coordinates or indels (`splign_comparison.csv`).

### Current-version ClinVar check

The committed ClinVar pair sets (500 RefSeq `NM_` and 818 Ensembl `ENST` preferred-transcript descriptions) were
resolved through cdot. UTA's rate is membership of the exact cited accession.version in its GRCh38 alignment set, which
is what resolution through UTA requires.

| | cdot | UTA |
|---|---:|---:|
| RefSeq | 100.0% | 100.0% |
| Ensembl | 99.8% | 0.0% |

UTA stores no versioned Ensembl transcripts and no Ensembl alignments to GRCh38 (its Ensembl set is unversioned and
aligned to GRCh37).

### Who cites the versions cdot lacks

Every transcript in the submitted-string corpus is RefSeq. Ensembl accessions enter ClinVar through the names it
computes, not through submitters. Weighted by submission count, 69.9% of submitted strings cite a superseded version
(75.1% when each unique pair is counted once), and 0.7% cite a transcript that is no longer annotated at any version.

4 cited versions (27 submissions) are absent from cdot's GRCh38 data. 4 of the 3,097 submitters cite one, each version
is cited by a single submitter, and one laboratory accounts for 85.2% of these submissions.

### Submitted strings matched, by year of first submission

Share of unique submitted pairs that resolved to ClinVar's GRCh38 coordinate exactly as submitted, with no cleaning or
version substitution (`clinvar_submitted_by_year.csv`).

| Year | Pairs | cdot | UTA | VVTA |
|---|---:|---:|---:|---:|
| 2008-2015 | 37,674 | 98.8% | 76.2% | 98.2% |
| 2016 | 24,629 | 99.6% | 89.8% | 99.5% |
| 2017 | 26,340 | 99.7% | 89.5% | 99.5% |
| 2018 | 59,578 | 99.2% | 85.0% | 99.1% |
| 2019 | 88,790 | 98.8% | 87.3% | 98.7% |
| 2020 | 179,592 | 99.7% | 90.7% | 99.7% |
| 2021 | 98,506 | 99.8% | 86.4% | 99.7% |
| 2022 | 125,896 | 99.3% | 94.0% | 99.2% |
| 2023 | 99,729 | 99.7% | 94.6% | 99.7% |
| 2024 | 1,134,627 | 99.9% | 77.0% | 99.5% |
| 2025 | 1,208,360 | 99.9% | 81.3% | 99.6% |
| 2026 | 258,969 | 99.7% | 89.2% | 99.6% |

### Cleaning the submitted strings

`clean_hgvs_with_transcripts()` fixed 1,819 of the 3,342,690 submitted strings, with no regressions.

### Shariant: what cdot resolves that UTA does not

**[private data]** Of the Shariant strings cdot resolved but UTA could not (5.9% of the corpus), 98.7% were RefSeq
transcript versions for which UTA holds no GRCh38 alignment and 1.2% were Ensembl transcripts.
