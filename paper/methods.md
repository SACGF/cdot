# Methods

## Data sources and generation

cdot data collection works via a Snakemake [@Molder2021] pipeline downloading all of the official RefSeq
GFF3 [@OLeary2016] and Ensembl GTF [@Martin2023] releases for GRCh37, GRCh38, and T2T-CHM13v2.0 (T2T) [@Nurk2022]
(Figure 1A; Supplementary Tables S1 and S2). We also produce our own alignments to genome builds or main chromosomes that were never in
the official releases.
We also provide a cdot download which includes all of the historical releases RefSeq or
Ensembl have made for a particular genome build. The merged historical cdot releases are created
using our alignments first, NCBI's archived knownrefseq_alignments files, then official releases chronologically, so official and more
recent releases will overwrite any custom or older alignments with a newer copy, which contains corrections or
new information such as alignment gaps. Updating
a data release involves adding a new GTF/GFF to a YAML file then triggering a workflow on
GitHub.

## JSON format

The JSON format has one entry per transcript version with build-specific alignment data in
a `genome_builds` dictionary keyed by build. The schema remains the same for a single or
multiple build file, except for having more entries in `genome_builds`. We copy tags from the original GFF or GTF, such as MANE
Select, MANE Plus Clinical [@Morales2022; @Wright2023], RefSeq Select, and Ensembl canonical. We include a top-level
`schema_version`, which can be used to check what information it contains and whether it
can be parsed by older clients (Supplementary Table S3).

## String cleaning

For cleaning HGVS strings, we provide a function `clean_hgvs_with_transcripts()`. Calling the function with an
HGVS string returns the repaired string plus a list of fixes applied. Some examples include
whitespace, quoting, double dots (`NM_000059..4`), uppercase, lowercase (`c.123delg`), and
the swapped gene and transcript (`BRCA2(NM_000059.4)` → `NM_000059.4(BRCA2)`) (Supplementary
Table S7). Passing a data provider to `clean_hgvs_with_transcripts()` provides transcripts and can fix
additional errors, such as a dropped accession prefix (`000059.4:c.68del` →
`NM_000059.4:c.68del`). It only does this when exactly one candidate is possible. Another
conversion that requires transcripts and a genome build is converting a gene HGVS string, such as
`BRCA2:c.68_69del`, to a transcript version, by substituting the MANE transcript. All string
modifications return an accompanying `HGVSFix`, which has severity, code, and before/after,
so the user has visibility on what operations were performed. What cannot be fixed is flagged
as an error. The pure string conversion function is exposed as `clean_hgvs()`, which does not
load any data. It is called by `clean_hgvs_with_transcripts()`.

## Version substitution

When the requested transcript version is not available, `clean_hgvs_with_transcripts()` offers the ability to
substitute another version. This can be dangerous, which is why it is off by default. We
quantify the safety of this at scale, and propose checks to
reduce the risk of doing so. The function accepts a parameter `version_fallback`, where the
caller sets the resolution strategy, such as trying higher versions then lower, closest or
the latest. The version substitution safety check ensures the original and substituted transcript versions
have an identical CDS structure, alignment gaps, UTR lengths (UTR variants) and
contig/position on the same genome build (Supplementary Methods). The CDS structure is the
same on every build, so the two versions can be compared even when one of them is not
aligned or not available for the requested genome build. The
string is left unchanged if the version substitution is unsafe, and a `HGVSFix` error is
returned. It is possible to override this to return a changed string and a warning that the
coordinates may have moved.

## Access and client libraries

cdot implements a biocommons HGVS data provider, so it can be swapped in to load the cdot
transcript versions (Figure 1B). We provide 3 providers: `JSONDataProvider`, which loads
the gzipped JSON into memory; `RESTDataProvider`, which makes network calls to cdotlib.org (it
also has a prefetch, which batches them into more efficient calls); and
`EnsemblTarkDataProvider`, which reads from Ensembl's official transcript archive, TARK. We
also provide transcripts to PyHGVS. biocommons uses the `SeqFetcher` interface for sequence
retrieval and provides a SeqRepo implementation. cdot implements a `SeqFetcher`
(`FastaSeqFetcher`) that can load a local FASTA file, which pulls out the exon sequences and
pastes them together to make a transcript. This works perfectly for Ensembl transcripts, which
exactly match the genome, but is not guaranteed to be safe for RefSeq, where the transcript
reference and the genome reference can have gaps and mismatches. cdot data records if
transcript/genome mismatches from the original GTF/GFF or our own splign alignments. `FastaSeqFetcher` gives a warning on
first use of this transcript by default, which can be configured by the user to raise an
error. We also provide
`ChainedSeqFetcher`, which can be configured with other `SeqFetcher`s and take the first that
succeeds. This can be used to prefer SeqRepo sequences when available, and fall back on the
FASTA file.

## Evaluation

Results from this paper that involve public data can be reproduced from a pipeline in this
repository (`paper/scripts`, described in the Supplementary Methods). We used cdot code
version {{ versions.cdot_version }}, data release {{ versions.cdot_data_version }},
biocommons HGVS {{ versions.hgvs_version }}, latest UTA {{ versions.uta_version }} and VVTA {{ versions.vvta_version }} (the version
VariantValidator's production site runs).

For HGVS resolution,
we used ClinVar {{ versions.clinvar_version }} ({{ versions.build }} coordinate version) and the VCV XML as historical
data, which contain the original c.HGVS with the transcript versions provided by labs at
submission time. This is not available in the ClinVar variant summary file which provides a
"preferred name" using current transcript versions. We scored converting c.HGVS (without cleaning or version
substitution) to genomic coordinates against ClinVar's own
genomic coordinate (CHROM/POS/REF/ALT). The HGVS sent from clinical labs into Shariant
({{ historical.n_lines | commas }} unique HGVS strings, with
{{ historical.n_unique_tx | commas }} distinct transcripts, of which {{ historical.n_multi_version | commas }} had more than 1 version) were
also used as a benchmark.

For a performance benchmark, we ran
{{ benchmark.n_pairs | int }} ClinVar pairs through the cdot local JSON, REST and the UTA
local. We did not benchmark VVTA performance as it is the same Postgres database, with some
extra alignments. We ran only {{ benchmark.uta_remote_n | int }} pairs on the public UTA instance
for performance reasons. For the internet servers, the round trip between client and
server takes part of the time, and will vary based on location. The client and cdotlib.org
are in the ARDC Nectar Research Cloud in Adelaide (routed through Cloudflare), while UTA is
in AWS us-west-2. For UTA, {{ benchmark.uta_remote_round_trip_s_per_hgvs | dp(2) }} s of
~{{ benchmark.uta_remote_s_per_hgvs | dp(1) }} s per HGVS
({{ benchmark.uta_remote_round_trip_pct | pct(0) }}) is round trip, so a closer server would
be marginally faster. Even with client and cdot REST server in the same city, the
network round trip to the server accounts for {{ benchmark.cdot_rest_wait_pct | pct(0) }} of the time
({{ benchmark.cdot_rest_wait_ms_per_hgvs | dp(1) }} ms of
{{ benchmark.cdot_rest_ms_per_hgvs | dp(1) }} ms), so individual calls would be much slower
from the other side of the world. Batch requests require fewer network trips, so we estimate
they would only be {{ benchmark.cdot_rest_prefetch_far_slower_pct | pct(0) }} slower. The HGVS engine and sequence source were held consistent between
runs. Benchmarks were taken after an untimed run to warm the OS cache and file systems, with the
SeqRepo file descriptor cache enabled. Biocommons HGVS internally caches transcripts, so this
measures retrieving each transcript once.
The initial JSON load and HGVS resolution timings were recorded separately.

We also called public HGVS resolution REST services: VariantValidator [@Freeman2018], Mutalyzer
[@Lefter2021] and the ClinGen Allele Registry [@Pawliczek2018] on
{{ web_services.vv_service_date }}. To test transcript version support and resolution accuracy,
we sent a random sample of {{ web_services.vv_accuracy_n | commas }} historical ClinVar VCV XML
records (c.HGVS as submitted by the lab) one request at a time, and scored the returned GRCh38
description against ClinVar's genomic coordinate.

To benchmark performance, we timed each of the {{ web_services.vv_n | commas }} requests above,
reporting the median time per request, and sent batches (10 per request for VariantValidator, and
ClinGen as a single bulk request) with {{ benchmark.n_repeats | int }} replicates of a different
{{ web_services.vv_batch_n | int }} pairs each. No pair was sent twice, so cached answers on the
server did not inflate performance. Mutalyzer only returns genomic
coordinates when the input names one, so we provided the contig used by ClinVar (eg
`NC_000007.14(NM_021930.4):c.708A>G`).

We used 2 data
sets to test cleaning functionality: our own private search corpus, which is
{{ cleaning_corpus.corpus_n | commas }} queries, and the
{{ cleaning.inject_sample_size | commas }} unique public ClinVar strings
({{ cleaning.inject_sample_refseq_n | commas }} from RefSeq,
{{ cleaning.inject_sample_ensembl_n | commas }} from Ensembl) with synthetically injected
errors, {{ lovd_comparison.n_cases | commas }} cases in total. The synthetic data
was also run on third-party cleaners LOVD, VariantValidator, and
Mutalyzer. The invalid HGVS from production
searches, used as examples of real-world data cleaning, are private because they contain
clinical information. We have
provided aggregate counts which are included in the repository. We measure only whether the
HGVS could be parsed without error, as there was no correct coordinate to validate against.

We checked transcript version substitution
safety by comparing consecutive versions of {{ version_stability.sample_n | commas }}
transcripts each from both RefSeq and Ensembl GRCh38.
