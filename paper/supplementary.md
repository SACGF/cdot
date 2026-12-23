# Supplementary Material

## Supplementary Methods

### Data sources and generation

cdot merges the annotation releases of RefSeq and Ensembl, NCBI's archived alignments and
alignments it makes itself,
into one dataset per genome build (Figure 1A). It downloads every historical release that
RefSeq and Ensembl keep on their FTP sites.

1. **RefSeq GFF3** [@Goldfarb2025]: {{ sources.refseq_grch37_releases | int }} GRCh37,
   {{ sources.refseq_grch38_releases | int }} GRCh38 and
   {{ sources.refseq_t2t_releases | int }} T2T-CHM13v2.0 NCBI annotation releases, up to
   {{ sources.refseq_latest_release }} (Supplementary Table S1). NCBI's historical
   transcript alignment files (RS_2024_08 and RS_2026_11) add GRCh38 alignments for versions
   that were replaced or suppressed before any archived release, with their coding sequence
   boundaries from NCBI's GenBank records of those versions. The oldest GFF3 files
   (GRCh37 p5 to 105, GRCh38 106 to 108) give each exon without its alignment gaps, and
   NCBI's alignment of the transcript (the transcript coordinates of each exon, unaligned
   bases and gaps) in separate `match` rows, which cdot reads.

2. **NCBI's archived knownrefseq alignments**: until February 2024 NCBI published daily
   alignments of every current known RefSeq transcript (NM_/NR_) to GRCh37 and GRCh38,
   apart from the annotation releases. cdot uses
   {{ sources.refseq_grch37_knownrefseq_files | int }} GRCh37 and
   {{ sources.refseq_grch38_knownrefseq_files | int }} GRCh38 of the snapshots kept in NCBI's
   archive, for the versions no annotation release places on a chromosome
   ({{ coverage.refseq_grch37_knownrefseq_count | commas }} alignments on GRCh37 and
   {{ coverage.refseq_grch38_knownrefseq_count | commas }} on GRCh38). The files hold only
   the alignment (`cDNA_match` rows), so each version's gene, coding sequence and protein come
   from NCBI's GenBank record of that version. They are merged after cdot's own alignments
   and before the annotation releases.

3. **Ensembl GTF** [@Dyer2025]: {{ sources.ensembl_grch37_releases | int }} GRCh37,
   {{ sources.ensembl_grch38_releases | int }} GRCh38 and
   {{ sources.ensembl_t2t_releases | int }} T2T-CHM13v2.0 releases (Supplementary
   Table S2). The GRCh38 releases run from 81 to 116, and the GRCh37 releases are 82, 85
   and 87. GTF is used because Ensembl's GFF3 files leave out the protein version.

4. **cdot's own alignments**: some RefSeq transcript versions have no alignment to a
   chromosome of a build in any of these files, because NCBI placed them only on a patch
   or alt locus scaffold, or annotated them on another build only. cdot aligns these
   itself with splign [@Kapustin2008], the aligner UTA uses, against the chromosome
   region where the version's scaffold alignment is placed, or where the accession's
   other versions or its gene lie
   ({{ coverage.refseq_grch37_splign_count | commas }} on GRCh37,
   {{ coverage.refseq_grch38_splign_count | commas }} on GRCh38 and
   {{ coverage.t2t_splign_count | commas }} on T2T-CHM13v2.0). The transcript sequences and
   coding sequences come from NCBI. A version is left out when a second locus, such as a
   paralogue, scores within 90% of the best one, when part of the transcript between its
   ends does not align, or when less than 95% of it aligns. A transcript in a
   pseudoautosomal region is also aligned to its copy on chrY, which is kept as an
   alternative alignment. The alignments are made outside the release build, stored as
   cdot JSON and merged first, so a chromosome placement from NCBI's knownrefseq alignments
   or any annotation release replaces them. Each records the aligner in `aligned_by` (eg
   `splign 2.1.0`), and the alignment statistics where it differs from the genome.

   VVTA also aligned some of these versions to the same chromosome. Of the
   {{ splign_comparison.n_vvta_compared | commas }} alignments compared,
   {{ splign_comparison.n_vvta_agree | commas }} are the same in both,
   {{ splign_comparison.n_vvta_gap_moved | commas }} have the same exons and indels with an indel
   placed differently within an exon, and {{ splign_comparison.n_vvta_differ | commas }} differ in
   exon coordinates or indels.

Releases are merged in date order, and a newer entry replaces an older one for the same
transcript version. This also fills in fields that early files lack. There is one
exception: when a later
release aligns a transcript version only to a patch or alt scaffold and an earlier
release aligned it to a chromosome, the chromosome alignment stays the primary one and
the later alignments are stored as alternatives.

A Snakemake pipeline parses each source, normalises contig names with bioutils
[@bioutils], takes the coding sequence (CDS) boundaries from the start and stop codon
features, adds gene metadata (symbols, HGNC IDs, biotypes) from HGNC and NCBI gene info
files, and writes gzip-compressed JSON.

### JSON format

JSON is quick to parse in most languages and can be sent as is over HTTP, so the same
files serve the in-memory provider and the REST API. Each transcript entry holds its
shared metadata and a `genome_builds` dict keyed by assembly name. One entry therefore
carries a transcript's GRCh37, GRCh38 and T2T-CHM13v2.0 alignments, and a single-build
file can be used in place of a GTF or GFF file.

The per-build fields include a `gap` string for each exon that records
transcript-vs-genome indels. It is converted to HGVS CIGAR format at query time.
Transcript bases that align to neither of two adjacent exons become a transcript-only
run at the end of the first. The build also holds the canonical tags (MANE Select and
Plus Clinical, RefSeq Select, Ensembl canonical) where the source gives them. A
root-level `schema_version` lets a client reject an incompatible file on load.
Supplementary Table S3 summarises the schema, and the full JSON Schema is in the
repository (`docs/cdot-json-schema.json`).

### HGVS string cleaning

`clean_hgvs()` works on the string alone. It takes an HGVS string and returns the
cleaned string with a list of `HGVSFix` records, one for each change. It needs no genome
build, sequence, parser or data provider, so it can run before any HGVS library.

Cleaning is a fixed sequence of single-purpose operations. They strip extra characters,
fix structural punctuation, normalise casing and prefixes, and rebuild the canonical
`transcript(GENE):c.` shape. Supplementary Table S7 lists the operations with examples.
Each `HGVSFix` has a severity, a stable code, a message and the before and after values,
so a caller can audit what changed. What cleaning cannot fix (no colon at all, a variant
with no reference, an insertion given as a length instead of a sequence) is returned as
an `ERROR`-level fix. By default cleaning does not raise an exception, and it returns
its best attempt.

A caller can restrict cleaning to some of the operations with the `ops` argument of
`clean_hgvs()`, either as the set of operations wanted or as all of them minus the ones
not wanted. The selected operations still run in the fixed order, and selecting an
operation without one it relies on gives a warning.

One fix needs transcript data, so it is outside `clean_hgvs()`: restoring a RefSeq
accession prefix that was dropped completely (`000059.4:c.68del` →
`NM_000059.4:c.68del`). `clean_hgvs_with_transcripts()` applies it, through
`resolve_missing_accession_prefix()`, when a data provider is supplied. It builds the
candidates the kind letter allows (`c.` gives `NM_` and `XM_`, `n.` gives `NR_` and
`XR_`, and a field of 7 or 8 digits is zero-padded to the 9-digit form), and applies the
fix only when exactly one candidate accession is in the loaded data. The fix is
reported as an `HGVSFix` like the others.

### Canonical transcript selection

`resolve_gene_hgvs()` maps a gene symbol to its MANE Select (or MANE Plus Clinical)
transcript [@Morales2022; @Wright2023], so `BRCA1:c.68_69del` can be resolved through
`NM_007294.4`. It uses the data provider's `get_tx_ac_tags_for_gene()`, which ranks a
gene's transcripts by tag priority. The choice is a default for search and gene name
lookup. It is not a clinical decision about which transcript to report.

The default tag order is MANE Select, MANE Plus Clinical, RefSeq Select, then Ensembl
canonical, and the caller can pass a different order. Tags are stored per genome build as
the source annotation gives them, so the result depends on the build asked for: MANE is
defined on GRCh38, and on GRCh37 the lookup falls through to RefSeq Select or Ensembl
canonical. When no transcript of the gene has a tag in the list, an `ERROR`-level fix is
returned, unless the caller sets `fallback_to_longest`, which picks the longest spliced
transcript and reports it as a warning. The lookup returns RefSeq transcripts by default,
and does not cross to Ensembl when the gene has no RefSeq transcript (or the reverse when
Ensembl is asked for).

### Version substitution

Substituting another transcript version can change what a variant means, so it is off
unless the caller passes a strategy as `version_fallback` to `clean_hgvs_with_transcripts()`, which calls
`resolve_transcript_version()`. When the requested version is not in the caller's data,
the strategy ranks the candidate versions (higher versions then lower, closest, or
latest). The candidate is then checked for coordinate safety with
`is_version_substitution_safe()`. A substitution that passes is applied and reported as
a warning-level `HGVSFix`. One that fails is refused by default: the string is left
unchanged with an `ERROR`-level fix. The caller can choose to substitute anyway, with a
warning that the coordinate may have moved.

The check has 4 steps for a coding transcript.

1. **CDS structure.** The requested version's CDS structure (the CDS length and the
   lengths of the coding exon segments, in transcript coordinates) must equal the
   substitute's. The structure is almost always the same on every build (Results), so the requested version can
   be read from any build that has it. To substitute on GRCh38, a GRCh37 or T2T record
   of the requested version is enough. Because the comparison is on the structure and
   not on flanking genomic coordinates, it also catches a version that changes and then
   changes back (a coordinate that goes A→B→A), which a comparison of the neighbouring
   versions cannot see.
2. **Alignment gaps.** An alignment gap (a transcript-vs-genome indel) that is in one
   version and not the other shifts every coding base downstream of it, so the CDS
   alignment gaps of the two versions must match up to the variant's position. A gap after
   the position cannot move it and is not compared. All the CDS gaps must match when the
   position cannot be read (eg an uncertain range or a repeat).
3. **Genomic placement.** When both versions are on the requested build, they must be on
   the same contig with the same genomic CDS coordinates. A placement belongs to one
   genome build, so this step cannot run across builds. It matters for RefSeq versions
   that NCBI aligns only to a patch or alt scaffold: a bump from one of those to a
   version on the chromosome keeps the structure and moves every coordinate. It also
   catches the same CDS structure aligned to a different locus on the same contig. cdot
   ships a small precomputed blocklist of these re-placements, which is applied even when
   the requested version is not in the loaded data.
4. **UTR.** The CDS structure says nothing about the UTRs, and UTR annotations change
   between versions far more often than the CDS. A 5' or 3' UTR position can move when
   only the UTR changes, so for a cited UTR position that UTR must have the same length
   and the same alignment gaps in both versions. A coding variant is still safe when
   only a UTR changes.

A non-coding transcript has no CDS, so its whole exon structure, alignment gaps and
placement are compared instead.

When the requested version is in no build there is no structure to compare. The check
then looks at the nearest held versions on each side of it. If they place every coding
base at the same coordinate on the requested build, the substitution is accepted. This
is not certain, because a version can change and change back between its neighbours. If
they disagree, or one side is missing, the substitution is refused.

### Access and client libraries

cdot's client (Figure 1B) has 3 data providers behind the same interface.

**Local JSON**: `JSONDataProvider` loads a JSON.gz file into memory, with lookup
dictionaries and interval trees that are built when first needed. Retrieval is O(1).

**REST API**: `cdot_rest` (https://github.com/SACGF/cdot_rest) serves the same JSON
data at cdotlib.org. `RESTDataProvider` fetches one transcript version per request,
which suits occasional lookups without downloading the full file. It can also fill its
cache with one batched `prefetch()` request (Results, Throughput).

**Ensembl TARK**: `EnsemblTarkDataProvider` reads the Ensembl Transcript Archive (TARK)
REST service through the same interface.

The local JSON and REST providers take 2 options on which alignment of a transcript
version they use. `official_alignments_only` leaves out the alignments cdot made itself
(`aligned_by`), using a version's patch or alt locus alignment instead where it has one.
`best_alignment` makes the alignment closest to the genome the primary one, even when it
is on a patch or alt locus. By default the primary alignment is on a chromosome whenever
the version has one.

**biocommons hgvs**: cdot implements the whole of
`hgvs.dataproviders.interface.Interface`, so it can replace UTA in a biocommons hgvs
pipeline:

```python
from cdot.hgvs.dataproviders import JSONDataProvider
hdp = JSONDataProvider(["cdot-{{ clinvar_vcf._prov.tools.cdot_data }}.refseq.GRCh38.json.gz"])
```

**PyHGVS**: `JSONPyHGVSTranscriptFactory` gives the same data to the Counsyl PyHGVS
library. PyHGVS is no longer maintained, so new development is on the biocommons hgvs
side.

**Sequences**: sequence data comes from SeqRepo [@Hart2020] or from cdot's
`FastaSeqFetcher`, which builds a transcript sequence by splicing its exon ranges out of
a local genome FASTA, so it works offline. That reproduces an Ensembl transcript exactly.
It is not guaranteed to match a curated RefSeq transcript at every position. In practice
a variant is usually called from reads aligned to the genome, so where the two differ
the genome is the reference the variant was described against. Where the exact RefSeq
sequence is needed, SeqRepo supplies it when it holds the accession (it does not hold
every version cdot covers). `ChainedSeqFetcher` tries several sequence sources in the
order the caller gives, so it can prefer SeqRepo and fall back to the FASTA, which
serves the most transcripts.

### Evaluation

Accuracy and throughput were measured with the scripts in `paper/scripts/`. Results
marked **[private data]** are aggregate counts from private production data. They are
stored as fixed values that a reader cannot regenerate. Every other result can be
reproduced from public data with the scripts.

**ClinVar pair sets.** `benchmark_resolution.py` resolves (g.HGVS, c.HGVS) pairs through
a provider (local JSON, REST or UTA) and reports the resolution rate, what cleaning and
version substitution recovered, and the speed. `build_clinvar_pairs.py` builds the
ClinVar pair set.

**Submitted-string corpus.** `build_clinvar_submitted_pairs.py` builds the
submitted-string corpus (Results, ClinVar and clinical resolution accuracy) from a
ClinVar VCV XML release (ClinVarVCVRelease_{{ versions.clinvar_version }}). It streams
the XML, which is about 80 GB uncompressed (a pre-extracted table with one row per
SCV is also accepted). For each ClinicalAssertion (SCV) it keeps, as written, the first
RefSeq or Ensembl transcript c. or n. expression among the `Attribute[@Type="HGVS"]`
values. This is what "the submitted string" means when an SCV has several HGVS
expressions. ClinVar does not deduplicate submitted HGVS across SCVs, so the rows are
collapsed to unique (AlleleID, submitted string) pairs, keeping the number of submissions
collapsed and the earliest SCV submission date. Different strings for the same variant
(for example 2 laboratories citing different transcript versions) are all kept. Each pair
is joined to the variant's VCF coordinate, and scoring uses that coordinate and not the
g.HGVS string, because a submitted string can spell an indel differently from ClinVar's
normalised form. The comparison of cdot with UTA ran on the whole corpus, and a committed
random sample of 500 pairs (seed 42) is for quick reproduction. Both backends read
sequence the same way in that comparison: from SeqRepo, and from the genome FASTA for a
transcript SeqRepo does not hold.
`compute_submitted_version_age.py` computes the age of each cited transcript version
against the released cdot RefSeq JSON, where the source URL of a transcript shows whether
it is present only through cdot's historical releases.

**Shariant corpus.** The Shariant corpus (Results, ClinVar and clinical resolution
accuracy; private data) was resolved as coordinate projection alone, with
`replace_reference=False`, so the sequence source was never a difference between the
two backends.

**Cleaning.** Cleaning was evaluated on the private search corpus and, as a control
that can be reproduced, with `inject_and_clean.py`. It injects each fix category into a
seeded sample (seed 112) of {{ cleaning.inject_sample_size | commas }} clean, parseable
public ClinVar c.HGVS strings committed to the repository, with at most 200 cases per
category. Every injected category can be cleaned from the string alone
(`inject_and_clean.py` does not inject errors whose fix needs transcript data, such as
a missing accession prefix), so every tool is eligible on every case.

`lovd_head_to_head.py` runs the injected cases through `clean_hgvs()` and the LOVD HGVS
syntax checker [@LovdHgvsChecker] ({{ lovd_comparison.lovd_version }}, run locally as a
PHP CLI). A case is recovered when the tool's output (for LOVD, its top-ranked
correction) exactly matches the canonical target. biocommons hgvs keeps a gene symbol in
parentheses (`NM_x.y(GENE):c.`) and LOVD removes it, so the comparison ignores the gene
symbol on both sides. The uncorrupted originals are run through each tool as well, to
count false corrections.

`vv_mutalyzer_head_to_head.py` applies the same cases and scoring rule to the two
validation services that use sequence, VariantValidator [@Freeman2018] and Mutalyzer
[@Lefter2021], through their public REST APIs on
{{ vv_mutalyzer_comparison.service_date }}. A remote service cannot be pinned to a
version, so the date and the version each API reported are recorded instead.
VariantValidator has a separate endpoint for Ensembl transcripts, so each request went to
the GRCh38 endpoint for the accession family of the case's target, and a case was
recovered when the validated transcript description equalled the target. Mutalyzer's
`normalize` endpoint returns a corrected and a normalised description, and a case was
recovered when either equalled the target. On the uncorrupted originals, a valid input
that the service alters is a false correction. One that it rejects is counted
separately, because a rejection reflects what the service accepts or holds data for.

**Version substitution.** `compute_version_stability.py` measures version substitution
safety on GRCh38, for each consortium, on every accession that cdot holds at 2 or more
coding versions ({{ version_stability.refseq_accessions | commas }} RefSeq and
{{ version_stability.ensembl_accessions | commas }} Ensembl accessions with a pair to
compare). Coding bases are compared when they have a genomic coordinate in both versions, so
a base that is aligned in only one of them is not compared. The script calls the steps of the
shipped check on each consecutive pair of versions. The check depends on the position, so a
pair that moved is judged at its first base that moved, and a pair that did not move at the
last coding base the two versions share, where every alignment gap before it counts.
It also compares the CDS structure of every coding version aligned to 2 or more genome
builds, and counts a version as identical only when its structure is the same on all of
them ({{ version_stability.refseq_struct_portable_n | commas }} RefSeq versions over GRCh37,
GRCh38 and T2T, and {{ version_stability.ensembl_struct_portable_n | commas }} Ensembl versions
over GRCh37 and GRCh38: no Ensembl coding version on T2T is also on another build).
The same run bins preserved coding bases by relative CDS position (Supplementary Figure
S1). The version substitution results were measured with cdot
{{ version_safety_validation._prov.tools.cdot }}, the first version that
compares alignment gaps only up to the variant's position. The other results were measured with cdot
{{ versions.cdot_version }}. The conversion code is the same in both.

`validate_safe_versions.py` tests the check on ClinVar. It takes the VCF-coordinate ClinVar
pass resolved through cdot's RefSeq GRCh38 file and keeps each variant that resolved under
the cited version and whose transcript cdot holds at another version on GRCh38. Each other
version is a potential substitution, in either direction. The script runs the shipped check
(`is_version_substitution_safe_by_accession()`, given the cited position) on each one and
counts refusals by reason. It rewrites the variant to cite each version the check accepts,
resolves it again with the same provider and genome FASTA, and compares the result with the
coordinate from the cited version as a VCF tuple. A safe substitution that moved the
coordinate would be a fault in the check, and one that did not resolve under the new version
is counted apart, since there is no coordinate to compare. Of
{{ version_safety_validation.n_potential_substitutions | commas }} potential substitutions
over {{ version_safety_validation.n_variants_with_alt_version | commas }} variants, the check
refused {{ version_safety_validation.n_unsafe_substitutions | commas }}
({{ version_safety_validation.unsafe_substitutions_pct | pct(1) }}). Of the
{{ version_safety_validation.n_safe_substitutions | commas }} it accepted,
{{ version_safety_validation.n_resolved_under_w | commas }} resolved, and
{{ version_safety_validation.n_coordinate_changes | int }} of those changed the coordinate.

**Throughput.** `compute_benchmark.py` measures throughput (Table 2). Each configuration
resolves the same committed set of {{ benchmark.n_pairs | commas }} ClinVar pairs through
the same biocommons hgvs engine and the same sequence source (one shared local SeqRepo),
so that the transcript data provider is the one thing that differs between rows. A
configuration is timed for {{ benchmark.n_repeats | int }} passes and reported as the
median (IQR). The REST rows ran against the production server at cdotlib.org over the
public internet. The public UTA row uses the first
{{ benchmark.uta_remote_n | int }} pairs, because a full pass is impractical at
{{ benchmark.uta_remote_tps | dp(2) }} HGVS/s. The public web services are timed on pairs
they have not been sent before (Methods): one request at a time on the accuracy sample,
and their batch requests on {{ benchmark.n_repeats | int }} passes of a different
{{ web_services.vv_batch_n | int }} committed pairs each.

What is timed is resolution (HGVS parse plus coordinate projection per string), and in
the prefetch row the `prefetch()` call that fills the cache, since a client makes that call
for every batch. Provider setup (JSON load, database connection) and one untimed pass per
configuration are left out. The JSON load is reported separately: the file is the RefSeq
GRCh38 file of the data release, and the memory it takes is the resident set size of a
process of its own after the load minus before. The public UTA row was measured on
{{ benchmark.measured_date }} and moves with the load on that server.

The round trip time of each remote row is the median of
{{ benchmark.n_round_trips | int }} requests on an open connection (a `/capabilities`
request to cdotlib.org, `select 1` to the public UTA), and the round trips per HGVS are
counted over the timed passes. The share of the REST time spent on round trips is the time
inside its requests (network and server) during the timed passes, timed around each request.
That is {{ benchmark.cdot_rest_wait_ms_per_hgvs | dp(1) }} ms per HGVS, about the same as
{{ benchmark.cdot_rest_requests_per_hgvs | dp(2) }} requests per HGVS at the
{{ benchmark.cdot_rest_round_trip_ms | dp(1) }} ms round trip of a `/capabilities` request, so
looking up the transcripts on the server adds little. That round trip includes Cloudflare and
the web server's handling of a request, so it is not the network alone.
A pass with an error (eg a dropped connection to the public UTA) is not counted and is run
again. The Results estimate for a distant client gives each
cdotlib.org request the public UTA's round trip time
({{ benchmark.uta_remote_round_trip_ms | int }} ms) in place of the
{{ benchmark.cdot_rest_round_trip_ms | dp(1) }} ms measured, with the batch of
{{ benchmark.n_pairs | int }} used here: a larger batch is slowed less. biocommons hgvs keeps its own cache of
the data provider's answers (the last 100 calls of each method). It is cleared before
every timed pass, so each pass fetches every transcript from the provider again, and the
rates are for transcripts the client has not already cached. The absolute numbers depend
on the sequence source. With SeqRepo's file descriptor cache disabled (its default),
SeqRepo opens a compressed FASTA file again on every fetch, every configuration is held
well under 200 HGVS/s by sequence fetching, and the differences between transcript
backends cannot be seen. All configurations therefore ran with that cache enabled.

## Supplementary Results

These results support the main Results. They cover what the ClinVar and Shariant corpora
show about how laboratories cite transcripts, what string cleaning cannot fix, and how
transcript versions drift.

### Current-version ClinVar check

The resolution rate was compared with a locally loaded UTA (release
`{{ clinvar_submitted._prov.tools.uta }}`), first on descriptions at the current
transcript version and then on the historical submitted-string corpus. For the
current-version check, the committed ClinVar [@Landrum2025] pair sets
({{ clinvar.n_refseq | commas }} RefSeq NM_ and {{ clinvar.n_ensembl | commas }} Ensembl
ENST preferred-transcript descriptions) were resolved through cdot, with transcript
sequence spliced from a local genome FASTA so that no Ensembl pair is dropped for a
sequence SeqRepo lacks. UTA's rate is membership of the exact cited accession.version in
its GRCh38 alignment set, which is what resolution through UTA requires. Querying the
locally loaded database gave the same rates.

On RefSeq the two backends were at parity (cdot {{ clinvar.cdot_refseq_pct | pct(1) }},
UTA {{ clinvar.uta_refseq_pct | pct(1) }}).
UTA stores no versioned Ensembl transcripts and no Ensembl alignments to GRCh38 (its
Ensembl set is unversioned and aligned to GRCh37), so on the Ensembl set it resolved
{{ clinvar.uta_ensembl_pct | pct(1) }} against cdot's {{ clinvar.cdot_ensembl_pct | pct(1) }}.
The pair sets hold a much higher share of Ensembl descriptions than ClinVar does
({{ clinvar.ensembl_pct | pct(1) }} of the pairs, against
{{ clinvar_submitted.ensembl_pct | pct(1) }} of the submitted strings), so a
rate over both together would not be a fair accuracy score, and we do not report one.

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

Because cdot ingests every RefSeq and Ensembl annotation release, a version absent from
its data should be one that never appeared in an official release, and the absent
versions fit that: of {{ submitter_attribution.n_submitters_total | commas }}
submitters only {{ submitter_attribution.n_submitters_with_absent | int }} ever cite a
version cdot lacks, one large laboratory accounts for
{{ submitter_attribution.top1_absent_share_pct | pct(1) }} of all absent-version
submissions, and {{ submitter_attribution.single_submitter_version_pct | pct(1) }} of the
{{ submitter_attribution.n_absent_versions | int }} distinct absent versions are cited by
one submitter alone.
This is what we would expect if a laboratory aligned the transcript to the genome
itself and did not take it from a published release. Ingesting more releases would not
add these versions, and version substitution is the way to resolve them.

The RefSeq gap invisible at the current-version ceiling (both backends
{{ clinvar.cdot_refseq_pct | pct(1) }} above) opens to
{{ clinvar_submitted.cdot_only_pct | dp(1) }} points on the submitted strings:
{{ clinvar_submitted.cdot_only | commas }} pairs resolved through cdot alone and
{{ clinvar_submitted.uta_only | commas }} through UTA alone, because UTA holds no GRCh38
alignment for {{ clinvar_submitted.uta_no_data_pct | pct(1) }} of the cited versions.
By submission date, cdot reproduced the coordinate for
{{ clinvar_submitted.era_old_cdot_pct | pct(1) }} of the oldest (2008-2015)
submissions, {{ clinvar_submitted.era_mid_cdot_pct | pct(1) }} of 2016-2020 and
{{ clinvar_submitted.era_recent_cdot_pct | pct(1) }} of 2021-2026, while UTA reached
{{ clinvar_submitted.era_old_uta_pct | pct(1) }},
{{ clinvar_submitted.era_mid_uta_pct | pct(1) }} and
{{ clinvar_submitted.era_recent_uta_pct | pct(1) }}: lowest on the oldest submissions,
which cite the most superseded versions, and lower on the newest than on 2016-2020 (Figure S2 has each year).
In 2024 and 2025, the 2 years with the most pairs, the
{{ clinvar_submitted.uta_missed_2024_2025_n | commas }} pairs UTA does not match mostly cite a
version UTA aligns to GRCh37 only ({{ clinvar_submitted.uta_missed_2024_2025_grch37_only_pct | pct(1) }}),
or one it has no chromosome alignment for
({{ clinvar_submitted.uta_missed_2024_2025_no_chrom_pct | pct(1) }}), rather than one it aligns
to GRCh38 ({{ clinvar_submitted.uta_missed_2024_2025_grch38_pct | pct(1) }}).

Cleaning had little to rescue on these strings. `clean_hgvs_with_transcripts()` fixed
{{ clinvar_submitted.rescued_by_fix | commas }} of the
{{ clinvar_submitted.full_n | commas }}, with
{{ clinvar_submitted.regressions | int }} regressions, against
{{ cleaning_corpus.rescued | commas }} of the {{ cleaning_corpus.corpus_n | commas }}
queries of the private search corpus (Results, String cleaning).

The residual {{ clinvar_submitted.residual_pct | pct(1) }} after cleaning and version
substitution ({{ clinvar_submitted.residual_n | commas }} of
{{ clinvar_submitted.full_n | commas }}) is mostly descriptions that do not fit the cited
version:
{{ clinvar_submitted_residual.position_out_of_bounds | commas }} cite a position and
{{ clinvar_submitted_residual.reference_mismatch | commas }} a reference base that does not
exist on it, and {{ clinvar_submitted_residual.grammar_unsupported | commas }} use notation
the biocommons grammar rejects. Of the rest,
{{ clinvar_submitted_residual.coordinate_drift | commas }} resolve through the cited version
to a coordinate that differs from ClinVar's current interpretation,
{{ clinvar_submitted_residual.version_refused | commas }} cite a version with no chromosome
alignment in the data (absent, aligned only to a patch or alt locus, or left out by cdot's
own alignment), so there is no coordinate to compare{% if clinvar_submitted_residual.unknown_accession %}, and
{{ clinvar_submitted_residual.unknown_accession | commas }} cite an accession absent
entirely{% else %}. None cite an accession absent entirely{% endif %} (Supplementary Table S8).

### Shariant: what cdot resolves that UTA does not

**[private data].** Of the Shariant strings cdot resolved but UTA could not
({{ historical.cdot_only_pct | pct(1) }} of the corpus),
{{ historical.cdot_only_historical_pct | pct(0) }} were RefSeq transcript versions for
which UTA holds no GRCh38 alignment and
{{ historical.cdot_only_ensembl_pct | pct(0) }} were Ensembl transcripts.

### What cleaning could not fix

**[private data].** {{ cleaning_corpus.nonhgvs_n | int }} queries in the private
search corpus were not HGVS (pasted URLs, report templates, prose). They passed the
regular expression that collected the corpus, and are excluded from the counts above.
The remaining {{ cleaning_corpus.residual_pct | pct(1) }}
({{ cleaning_corpus.residual_n | commas }} queries) looked like HGVS and still failed to
parse after cleaning. This is the limit of cleaning the string alone.
Classified under a fixed set of classes
(Supplementary Table S6), about two thirds is incomplete or reference-less input that no
string-level cleaning can invent, over a fifth is in principle fixable by new cleaning
rules,
~{{ cleaning_corpus.residual_grammar_gap_pct | pct(0) }} is valid HGVS the biocommons
grammar rejects, and the other
~{{ cleaning_corpus.residual_other_pct | pct(0) }} fits none of the classes. The grammar gap
includes uncertain ranges (`NM_000059.4:c.(67+1_68-1)_(70+1_71-1)del`), which biocommons
hgvs parses on its main branch but not in release {{ versions.hgvs_version }}.

### Injection control

`inject_and_clean.py` (Supplementary Methods, Evaluation) confirmed that `clean_hgvs()`
recovered the canonical target for the injected errors, with
{{ cleaning.inject_regressions | int }} regressions (Supplementary Table S5). The
benchmark injects the errors that `clean_hgvs()` was written to fix, so cdot's
recovery rate on it is given in the supplement alone. We use it as a regression check
(cleaning a valid string must leave it parseable) and as the public set of cases on
which the other tools are compared (Results, String cleaning).

### How transcript versions drift

Weighted by coding base (the chance that a random variant is unaffected by substituting
the next version), safety is
{{ version_stability.refseq_pervariant_safety | pct(1) }} (RefSeq) and
{{ version_stability.ensembl_pervariant_safety | pct(1) }} (Ensembl).
When a coordinate does move it is usually the whole CDS
({{ version_stability.refseq_full_drift_pct | pct(1) }} of RefSeq pairs,
{{ version_stability.ensembl_full_drift_pct | pct(1) }} Ensembl), driven by a
re-annotation of the coding region; the most dangerous case, a partial substitution
that mis-places some variants but not others, is rare
({{ version_stability.refseq_partial_drift_pct | pct(1) }} of RefSeq pairs,
{{ version_stability.ensembl_partial_drift_pct | pct(1) }} Ensembl). Within that tail
the risk is positional: a partial drift keeps a 5' prefix intact up to its first
alignment change and moves what lies downstream, so preservation falls from
{{ positional_drift.refseq_partial_decile1_pct | pct(0) }} of coding bases in the
5'-most decile to {{ positional_drift.refseq_partial_decile10_pct | pct(0) }} in the
3'-most for RefSeq ({{ positional_drift.ensembl_partial_decile1_pct | pct(0) }} to
{{ positional_drift.ensembl_partial_decile10_pct | pct(0) }} for Ensembl; Supplementary
Figure S1). Drift is also concentrated: only
{{ version_stability.refseq_accessions_drift_pct | pct(1) }} of RefSeq accessions
({{ version_stability.ensembl_accessions_drift_pct | pct(1) }} of Ensembl) ever drift,
and the 5% of accessions with the most drifting pairs hold
{{ version_stability.refseq_top5_drift_share_pct | pct(1) }} of them
({{ version_stability.ensembl_top5_drift_share_pct | pct(1) }} for Ensembl), so the risky
transcripts form a short, identifiable list that can be flagged or blocklisted.

Taking the steps of the check (Supplementary Methods, Version substitution) one at a
time, the CDS structure step alone refused
{{ version_stability.refseq_drift_struct_flagged_pct | pct(1) }} of drifting RefSeq
bumps and {{ version_stability.ensembl_drift_struct_flagged_pct | pct(1) }} of drifting
Ensembl bumps, and
{{ version_stability.refseq_struct_unchanged_preserved_pct | pct(1) }} (RefSeq) and
{{ version_stability.ensembl_struct_unchanged_preserved_pct | pct(1) }} (Ensembl) of the
bumps it passed kept their genomic coordinates. Adding the alignment gap and genomic
placement steps, the whole check refused
{{ version_stability.refseq_drift_flagged_pct | pct(1) }} (RefSeq) and
{{ version_stability.ensembl_drift_flagged_pct | pct(1) }} (Ensembl) of drifting bumps.

The counts behind the whole check, and how many pairs that did not move it refused, are in
Supplementary Table S9.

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

The Name column is ClinVar's own name for the variant on its preferred transcript, at
the current version, and all of these names are RefSeq. The table therefore checks cdot
at scale on current RefSeq versions. Historical versions are tested on the submitted
strings, and Ensembl transcripts on the Ensembl pair set (Supplementary Results).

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
transcript bases that align to neither of two adjacent exons (SHANK3 `NM_001372044.2` and
others), most of them the same coordinate UTA gives, where ClinVar's numbering
distributes the unaligned bases differently;
{{ clinvar_vcf_residual.indel_mismatch | commas }} indel / left-alignment representation
differences; {{ clinvar_vcf_residual.snv_diff_pos | commas }} SNVs concentrated in
{{ clinvar_vcf_residual.snv_diff_pos_transcripts }} transcripts (paralog and copy-number
genes that map to more than one genomic locus, each with a constant per-transcript offset);
{{ clinvar_vcf_residual.long_cdot_allele | commas }} alleles much longer than ClinVar's, almost
all c. ranges whose two ends lie in different exons, which biocommons hgvs maps to a
genomic span that includes the intron; {{ clinvar_vcf_residual.ambiguity_code_allele }} IUPAC ambiguity-code
alleles (position matches, only the degenerate base differs); and
{{ clinvar_vcf_residual.identity_or_symbolic }} identity/symbolic alleles. On the
transcripts with unaligned bases, an intronic offset anchored on one of those bases stays
unresolved, because biocommons hgvs drops the offset when its anchor base has no
genomic position.

Binning these coordinate differences by relative CDS position (the decile scheme of
Figure S1, cited position over CDS length) shows no 3'-end concentration: correct projections
are nearly uniform across deciles
({{ clinvar_residual_positions.correct_decile10_pct | pct(1) }} in the 3'-most decile)
and the {{ clinvar_residual_positions.incorrect_binned | commas }} binned differences
track them with a mild mid-CDS excess and a depleted 3'-most decile
({{ clinvar_residual_positions.incorrect_decile10_pct | pct(1) }}). This fits differences
that come from representation, multi-mapping and alignment choice, and not from
alignment drift along the transcript (`bin_residual_positions.py`).

### Table S5: Recovery of injected errors, by error type

Each row is one error type, injected by `inject_and_clean.py` into the
{{ cleaning.inject_sample_size | commas }} public ClinVar c.HGVS strings (Supplementary
Methods, Evaluation). n is the number of strings it could be injected into, at most 200. A case is recovered when
the tool's output equals the canonical target exactly. LOVD top-1 is the first correction
suggested by the LOVD HGVS syntax checker {{ lovd_comparison.lovd_version }}.
VariantValidator (VV) and Mutalyzer were run through their public REST APIs on
{{ vv_mutalyzer_comparison.service_date }}. The Total row is over all cases, unweighted.
Fixes with no injector (eg rebuilding the HGVS structure, dropping an empty version,
restoring an accession prefix from transcript data) are not in the table. Examples use
BRCA2 `NM_000059.4`.

<!-- include-csv: empirical_results/injection_benchmark.csv
  align: left
-->

Weighted by how often each fix rescued a query in an earlier export of the private search
corpus, the totals are
{{ lovd_comparison.cdot_weighted_pct | pct(1) }} for `clean_hgvs()`,
{{ lovd_comparison.lovd_top1_weighted_pct | pct(1) }} for LOVD top-1,
{{ vv_mutalyzer_comparison.vv_weighted_pct | pct(1) }} for VariantValidator and
{{ vv_mutalyzer_comparison.mut_weighted_pct | pct(1) }} for Mutalyzer; accepting the
target anywhere in LOVD's ranked correction list changes no case. On the
{{ lovd_comparison.originals_n | commas }} uncorrupted originals no tool falsely
corrects any input ({{ lovd_comparison.cdot_false_corrections | int }} for `clean_hgvs()`,
{{ lovd_comparison.lovd_false_corrections | int }} for LOVD,
{{ vv_mutalyzer_comparison.vv_false_corrections | int }} for VariantValidator,
{{ vv_mutalyzer_comparison.mut_false_corrections | int }} for Mutalyzer); LOVD flags
{{ lovd_comparison.lovd_flagged_invalid_pct | pct(1) }} of them (intronic positions on
a transcript reference) as requiring a genomic reference while leaving the string
unchanged.

LOVD's partial rates come from fixes it makes for one accession family and not the
other. It fixes the gene/transcript swap for RefSeq but not Ensembl accessions, and
accession casing for Ensembl but not RefSeq, and the two rates follow the sample's even
split between RefSeq and Ensembl. Its misses on the protein suffix take the stray `p`
into the edit (`c.68del p.` becomes `c.68delP`).

The services' sub-100% ceilings in the categories they otherwise fix are
service-level rejections independent of the injected error, measured on the same
uncorrupted originals: VariantValidator rejects
{{ vv_mutalyzer_comparison.vv_rejected_valid | int }} of the
{{ vv_mutalyzer_comparison.originals_n | commas }} valid originals (all Ensembl
transcripts absent from its vvta_2025_02 database), and Mutalyzer rejects
{{ vv_mutalyzer_comparison.mut_rejected_valid | int }} (`EINTRONIC`: intronic positions
on a RefSeq transcript reference; it resolves intronic Ensembl descriptions).
Mutalyzer's rate on lowercased accessions is one-sided in the opposite direction to
LOVD's (it fixes the case of `enst...` but not `nm_...`). For input it could not parse,
VariantValidator's responses included the LOVD syntax checker's ranked suggestions in
{{ vv_mutalyzer_comparison.vv_lovd_suggestion_cases | commas }} of the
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
classify the queries automatically where a simple rule decides the class. For example, a
query that starts with `c.` has no reference, one that ends at a position has no edit, and
one that parses once a single punctuation character is changed, removed or added has a
wrong character. The rules classified {{ search_residual.rule_n | commas }} of the
{{ search_residual.failing_n | commas }} queries that fail to parse after cleaning
({{ search_residual.rule_pct | pct(1) }}). One author (DML) then classified the other
{{ search_residual.hand_n | commas }} by hand
({{ search_residual.hand_strings_n | commas }} unique strings). A query with more than one
problem was given the class of the first, reading left to right. There was no second
rating, so no inter-rater agreement (κ) is reported. Counts
are for the cdot client {{ clinvar_vcf._prov.tools.cdot }}. The examples are synthesised
from public `NM_000059.4` and `NM_001754.5`, and no corpus string is reproduced.

### Figure S1: Coordinate preservation along the CDS between consecutive transcript versions

![](paper/figures/figure_s1_positional_drift.svg)

**Figure S1. Share of coding bases that keep their GRCh38 coordinate between consecutive
transcript versions, by position along the CDS.** Pairs of consecutive versions from
every accession with 2 or more coding versions. Bases with a genomic coordinate in only one
of the two versions are not counted.
Position is the decile of the CDS shared by the two versions, 1 being the 5'-most tenth.
**(A)** Only the pairs where some coding bases move and others do not
({{ positional_drift.refseq_partial_pairs | commas }} RefSeq and
{{ positional_drift.ensembl_partial_pairs | commas }} Ensembl pairs,
{{ version_stability.refseq_partial_drift_pct | pct(1) }} and
{{ version_stability.ensembl_partial_drift_pct | pct(1) }} of the pairs compared). Preservation
falls with every decile toward the 3' end, from
{{ positional_drift.refseq_partial_decile1_pct | pct(1) }} to
{{ positional_drift.refseq_partial_decile10_pct | pct(1) }} of coding bases for RefSeq
and from {{ positional_drift.ensembl_partial_decile1_pct | pct(1) }} to
{{ positional_drift.ensembl_partial_decile10_pct | pct(1) }} for Ensembl. **(B)** All
pairs. The curve falls only slightly (RefSeq
{{ positional_drift.refseq_all_decile1_pct | pct(1) }} to
{{ positional_drift.refseq_all_decile10_pct | pct(1) }}; Ensembl
{{ positional_drift.ensembl_all_decile1_pct | pct(1) }} to
{{ positional_drift.ensembl_all_decile10_pct | pct(1) }}), because most pairs that move
move the whole CDS. Made by `compute_version_stability.py` and
`make_positional_figure.py`.

### Figure S2: ClinVar submitted strings matched by year of first submission

![](paper/figures/figure2_submitted_by_year.svg)

**Figure S2. ClinVar submitted strings resolved to ClinVar's coordinate through cdot,
UTA and VVTA, by year of first submission.** The
{{ clinvar_submitted.full_n | commas }} unique submitted pairs are grouped by the year of
their earliest submission, with the years to 2015 as one group (n pairs under each
group). Each bar is the share of a group whose transcript HGVS, exactly as submitted
(no cleaning or version substitution), resolved to ClinVar's GRCh38 coordinate. UTA is
release {{ versions.uta_version }}, and VVTA, VariantValidator's transcript archive,
release {{ versions.vvta_version }}. From 2016 on, UTA is lowest for 2024
({{ clinvar_submitted_by_year.y2024_uta_pct | pct(1) }}) and 2025
({{ clinvar_submitted_by_year.y2025_uta_pct | pct(1) }}), the 2 years that hold the most
pairs.

### Table S7: `clean_hgvs()` operations

The operations, grouped by what they fix. `clean_hgvs()` runs them in a fixed order that
mixes the groups. Each operation makes one kind of change and records an `HGVSFix` when
it changes the string.

- **Stripping**: stray leading characters before the accession (e.g. a `GRCh38.p2` build tag or a
  stray `#`/`:`), all internal and surrounding whitespace and non-printable characters,
  wrapping quotes/backticks, trailing separators, and brackets only when unbalanced
  (balanced parentheses are preserved, since they are valid in uncertain-range and
  gene-symbol notation). Also a trailing protein description
  (`NM_000059.4:c.316+5G>A p.Arg106*` → `NM_000059.4:c.316+5G>A`), and a chromosome name
  in front of its own accession (`chr13 NC_000013.11:g.32316528del` →
  `NC_000013.11:g.32316528del`; a name that does not match the accession is left alone).
- **Structural punctuation**: collapsing a doubled colon, dot, or underscore
  (`NM_000059..4` → `NM_000059.4`); fixing a misplaced colon in the accession prefix;
  normalising a gene symbol wedged between extra colons or stray parentheses so that
  `NM_000059.4:(BRCA2):c.…` and `BRCA2(NM_000059.4)c.…` become the canonical
  `transcript(GENE):c.…`, as does a symbol written before the accession
  (`BRCA2 NM_000059.4:c.68del` → `NM_000059.4(BRCA2):c.68del`); collapsing a doubled kind token (`c.c.` → `c.`); fixing a
  comma or colon used in place of the kind dot, a period used in place of a
  substitution `>`, a semicolon, underscore, or space used in place of the
  reference:allele colon (`NM_000059.4;c.68del` and `BRCA2 c.68del` →
  `NM_000059.4:c.68del` / `BRCA2:c.68del`); and dropping the dangling dot of an
  empty transcript version (`NM_000059.:c.68del` → `NM_000059:c.68del`).
- **Casing and prefixes**: uppercasing nucleotides in substitutions and del/ins/dup
  edits (`c.123delg` → `c.123delG`), lowercasing an uppercased mutation type while
  protecting gene symbols that contain those letters (so `NM_000059.4(INSR):c.…` is
  never corrupted to `insR`), restoring a missing `N` prefix
  (`M_000059.4` → `NM_000059.4`) or transcript underscore,
  and adding a missing `c.`/`g.` kind where the accession type makes it unambiguous.
- **Allele notation**: replacing a typographic dash from a word processor with `-`
  (`c.67–2A>G` → `c.67-2A>G`), and dropping a redundant base count after a ranged
  del/dup (`c.1315_1337dup23` → `c.1315_1337dup`). A count that contradicts the range
  (`c.123_127del3`) is reported as an error and left alone.
- **Reconstruction and gene/transcript cleaning**: a lenient pattern that rebuilds the
  canonical `transcript(gene):kind.variant` shape from a mangled one (inserting a
  missing `:` or `.`, uppercasing the accession prefix and lowercasing the kind letter),
  and a final step that detects and fixes the common clinical mistake of swapping the
  gene symbol and transcript accession (`BRCA2(NM_000059.4):c.…` →
  `NM_000059.4(BRCA2):c.…`), then dropping a genomic accession written in the gene-symbol
  parentheses (`NM_000059.4(NC_000013.11):c.68del` → `NM_000059.4:c.68del`; for a `g.`
  description the transcript is dropped instead).

Restoring a dropped accession prefix needs transcript data, so it is not one of these
operations (Supplementary Methods, HGVS string cleaning).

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
