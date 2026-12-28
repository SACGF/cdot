# Introduction

Human Genome Variation Society (HGVS) nomenclature is the clinical standard for describing genetic variants [@DenDunnen2016; @Hart2024]. The c. form
uses a transcript version as the reference sequence (`NM_000492.4(CFTR):c.1521_1523del`).
Transcript accessions and sequences are maintained by RefSeq and Ensembl, who align them to
genomes and provide releases as GTF/GFF files. A new transcript version indicates a sequence
change, which may affect coding sequence (CDS) position or where the exons align to a genome. The c. form is
typically the preferred form for reporting variants in clinical genetics as it provides context such as whether the
variant is coding, intronic or in an untranslated region (UTR), and is genome build independent. High-throughput sequencing
is typically mapped to a genome, so conversion between c. and g. coordinates for a
particular build is necessary.

The 2 most popular Python HGVS libraries (code used by other programs to parse HGVS strings and
convert between c. and g. coordinates) by GitHub stars and PyPI downloads are biocommons hgvs [@Wang2018] (actively maintained) and PyHGVS [@PyHGVS] (last updated in 2020). biocommons hgvs abstracts
transcript data retrieval inside the data provider interface, which has become a standard
adopted by a number of other tools, including VariantValidator [@Freeman2018] and
MaveDB [@Rubin2025]. We found {{ adoption.n_interface_implementers }} public GitHub
repositories that implement this interface via a search, so this is a lower bound. PyHGVS does not use this interface, and
provides its own simple data structures.

The default implementation of the biocommons hgvs data provider is the Universal
Transcript Archive (UTA) [@Hart2015], which stores its transcript version alignments in a Postgres
database. Adding new transcripts is a complex manual process that typically only ingests one
new release at a time, so some historical releases are not present.

UTA's use as the default for biocommons hgvs demonstrates it is an excellent resource, though the implementation has a
number of drawbacks. Ensembl transcripts (widely used
in Europe) are stored in UTA without versions, so cannot be safely used for HGVS resolution.
The total number of transcript alignments usable for HGVS resolution is
{{ coverage.uta_count | commas }} ({{ versions.uta_version }}). A drawback of a Postgres database is that setting up a
local instance requires systems administration capability. Many workplaces, clinical labs and
hospitals firewall off all connections other than HTTPS, which means that they are unable
to connect to the public Postgres instance. The protocol for communication with UTA requires
several round trips to perform the conversion, and the performance for the remote public server is
{{ benchmark.uta_remote_s_per_hgvs | dp(1) }} seconds per HGVS string (see Results).

There are many transcript versions which have no official alignments released for a genome
build. RefSeq and Ensembl only provide new transcript version alignments to the current builds,
meaning many older, obsolete transcript versions lack alignments to modern reference genomes. The last
GRCh37 alignments from RefSeq were in {{ sources.refseq_grch37_last_release_year }} and Ensembl
in {{ sources.ensembl_grch37_last_release_year }}. NCBI released
historical alignments (RS_2024_08 and RS_2026_11) and daily knownrefseq_alignments until February 2024,
but they are incomplete. Some RefSeq
transcript versions are also only placed on patch / alt scaffolds where they have the best
alignments, but not to the transcript's locus on the main chromosomal contigs.

Labs may have a need for these missing alignments, for instance to use the same transcript after a
liftover, or resolve historical c.HGVS from one build onto another. A small fraction
({{ clinvar_submitted.n_no_official_alignment | commas }},
{{ clinvar_submitted.no_official_alignment_pct | pct(1) }}) of ClinVar submissions were
against transcript version/genome build combinations with no official release,
so cannot be resolved without them.

VVTA is VariantValidator's extension of UTA with {{ vvta_alignments.total_count | commas }} alignments,
including {{ vvta_alignments.ensembl_grch38_count | commas }} versioned Ensembl GRCh38 transcripts. It is the same
Postgres database and schema, so can be substituted for UTA as a data provider for biocommons hgvs, and has the same
performance and local setup limitations. Of its own alignments,
{{ coverage.vvta_scaffold_only_chrom_count | commas }} were transcript versions
that NCBI only placed on a scaffold which VariantValidator aligned to chromosomes.

Most of the authors work on the Australian Genomics Shariant project [@Tudini2022], the goal of which
is to collect variant classifications from different labs. We
found the most common form that these variants were stored in was HGVS, but they came from
dozens of different systems: multiple commercial and custom systems, as well as spreadsheets.
These records were up to
{{ historical.oldest_classification_years }} years old, and frequently c.HGVS was the only
form available. Thus, resolving historical HGVS was one of the most critical problems in
Shariant.

Users of our systems can enter HGVS strings into a search box to find variants or
classifications. We found these were regularly invalid in ways suggesting they were typed by hand
or had been copy-pasted incorrectly. Mutalyzer, an HGVS validation web application, also
reports errors: from its 26 million unique descriptions submitted over 5 years, only half
were correct, {{ literature.mutalyzer_autocorrect_pct | pct(0) }} had errors that could be fixed,
and {{ literature.mutalyzer_error_pct | pct(0) }} had errors that they could not fix [@Lefter2021].
Errors are also found in curated databases: of over 11,000 variants checked in 3 mutation
databases, 87%, 25% and 38% were error-free [@Wildeman2008].

cdot is a Python library and transcript data resource, split out of the Shariant project,
designed to address this: valid HGVS strings can fail to resolve (transcript versions
unavailable) and many real-world strings are invalid. cdot does not perform its own HGVS
resolution, but instead extends existing libraries, by providing transcript resources or as a
cleaning pre-processor. cdot reads the official GFF or GTF releases from RefSeq and Ensembl as
well as produces additional alignments with splign [@Kapustin2008], then converts them into a
widely supported JSON format. Almost all programming languages have JSON libraries that have been
highly optimized. JSON is also the standard format for transferring data across the internet via
a REST server, which we provide at cdotlib.org. This allows access through most workplace
firewalls, which typically permit web traffic. We provide our cleaning library, which fixes many
common mistakes and returns a record of what fixes were made.

Shariant needed to lift over variant classifications between genome builds then re-generate the
c.HGVS. As not all transcript versions were officially released in all builds, we attempted to
find the nearest transcript version available for that build that had the same exonic structure
and was safe to substitute (opt-in and flagged). We evaluate version substitution safety and our
flag's performance by substituting consecutive versions, and recording whether coordinates change.

We validate and benchmark cdot by comparing it against UTA and VVTA on ClinVar [@Landrum2025] {{ versions.clinvar_version }} VCV XML, which records
the original transcript version that was submitted by the lab at the time, giving a
historical test record. We measure performance in HGVS resolved per second and the
number resolved. To test the HGVS string cleaning and fixes, we take public ClinVar data and then
synthetically modify it to match the problems we found in the invalid HGVS strings from our own
private search corpus, and we compare our fixes to other tools, including LOVD [@LovdHgvsChecker],
VariantValidator and Mutalyzer.