# Discussion

## D1: Legacy and invalid HGVS strings

Clinical high-throughput sequencing is in its second decade, and many labs have large
historical data sets, with coordinates stored as HGVS. It is important for auditing and data
sharing to be able to resolve these years later. These HGVS strings are almost all valid, but
due to legacy transcript versions, a fraction were previously unresolvable. cdot recovers nearly
all of them (Results R2). Invalid HGVS strings are circulating through labs, being copied
out of reports, or typed by hand. Our private corpus of free-text HGVS strings from production
searches provides real world examples, allowing the quantification of error types, and
benchmark our cleaning function (Results R4).

## D2: Deployment and adoption

HGVS libraries require sources of transcript alignments, and transcript and DNA sequences.
Existing solutions require large, complicated local deployments, or slow internet retrieval
which is often blocked by workplace firewalls. cdot reduces local deployment to a single
transcript file and a genome FASTA most labs already have, or requires no setup at all using
the high-throughput internet resource (cdot REST). cdot has proven useful to the
community, demonstrated by adoption by {{ adoption.n_projects }} projects outside our lab
(GitHub search November 2026). {{ adoption.n_python_projects | number_word | capitalize }} use
Python data providers (including MaveDB [@Rubin2025]). There are
{{ adoption.n_rust_projects }} Rust projects [@Hartmann2026; @HgvsRs; @FerroHgvs] that use the
JSON data, showing usefulness outside Python ecosystem.
The GTF/GFF files are large, highly redundant and difficult to parse, complicated by historical
changes, and differences between RefSeq and Ensembl. cdot handles this complexity and makes the
data available as quick, compact and easy to parse JSON for others to use.

## D3: Other tools that repair HGVS

Other tools exist to repair invalid HGVS strings, the closest being LOVD HGVS checker
[@LovdHgvsChecker]. VariantValidator [@Freeman2018] and Mutalyzer [@Lefter2021] can also repair
some errors, though they are designed more as validators which report, rather than fix errors.
cdot's HGVS repair can be used as a lightweight Python library
where fixes are pure string operations and don't require data or a separate tool. We have tuned
it on our own errors (Results R4) but we hope our errors and fixes identified from our users at
{{ literature.shariant_n_labs }} Australian clinical labs [@ShariantSite] and research users are
somewhat representative of general patterns, so categorising and fixing them should prove useful
for others.

## D4: Limitations

Limitations include some potentially unsafe operations such as version substitution and
genome sequence in place of missing transcript sequence (RefSeq transcript can differ from
genome). Version substitution is off by default, and we warn when a RefSeq transcript is known
to differ from the genome (users can set this to error, and fall back to other sources with
`ChainedSeqFetcher`). Future work includes retrieving transcript sequences, comparing them to
the genome and explicitly handling them.

## D5: An open source project

cdot came from solving our own problem of resolving as many HGVS strings as possible, including
valid strings from legacy data using obsolete transcripts, and invalid strings from user
searches. We have built this into a standalone open source project at
https://github.com/SACGF/cdot released under the MIT licence so that the community can build
upon our efforts.
