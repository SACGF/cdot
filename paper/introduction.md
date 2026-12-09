# Introduction

HGVS is the clinical standard for describing variants [@DenDunnen2016]. The c. form
(`NM_000492.4:c.1521_1523del`) is typically preferred in clinical genetics because medical
scientists find it easier to reason about. It is often necessary to convert this to genomic
coordinates. To do this, we require the reference transcript to be at a specific version.
These versions of the transcript are aligned to the genome by RefSeq and Ensembl. The exon
coordinates from the transcript genome alignments can be used to convert them to genomic
coordinates.

One of the surprising things we've seen is that HGVS strings are often broken in a way that
suggests that humans have either just typed them out by hand or copy-pasted them
incorrectly. Mutalyzer looked at 26 million descriptions submitted over 5 years and found
only half were correct, {{ literature.mutalyzer_error_pct | pct(0) }} had errors, and it
could only fix {{ literature.mutalyzer_autocorrect_pct | pct(0) }} [@Lefter2021].

The 2 main Python HGVS libraries are biocommons HGVS [@Wang2018] and PyHGVS. Biocommons
abstracts transcript data retrieval inside the data provider interface, which has become a
standard being adopted by a number of other tools, including VariantValidator [@Freeman2018]
and MaveDB [@Rubin2025]. We found
{{ adoption.n_interface_implementers }} by searching public GitHub
repositories, so this is a lower bound. PyHGVS provides its own simple data structures.

The default implementation of the biocommons HGVS data provider is UTA, the Universal
Transcript Archive [@Hart2020]. This works by performing its own transcript to genome
alignments and storing them in a Postgres database.

UTA's popularity demonstrates it is an excellent resource, though the implementation has a
number of drawbacks. Performing its own alignments means that the process is lengthy and
complex, Ensembl (widely used in Europe) is not supported, and many historical RefSeq
transcripts are missing. The total number of transcript alignments is {{ coverage.uta_count | commas }}. A drawback of a Postgres database is that setting up a local instance
requires systems administration capability. Many workplaces, clinical labs and
hospitals firewall off all connections other than HTTPS, which means that they are unable
to connect to the public Postgres instance. The protocol for communication with UTA requires
several round trips to perform the conversion, which means the performance is
{{ benchmark.uta_remote_tps | dp(2) }} HGVS/s (Table 2).

cdot was split out of the Australian Genomics Shariant project [@Tudini2022]. The goal of
Shariant is to collect variant classifications from the different labs across Australia. We
found the most common form that these variants were stored in was HGVS, but they came from
dozens of different systems. There were multiple commercial systems, custom built software
solutions, and also spreadsheets. These records were up to
{{ historical.oldest_classification_years }} years old, and frequently c. HGVS was the only
form available. Thus, resolving historical HGVS was one of the most critical problems in
Shariant.

We also found people entering HGVS strings in the search box, looking for existing classifications.
People were searching using HGVS strings with many subtle and different problems, and we tried to
resolve these to what the users actually intended.

cdot appears to do many things but they are all in service of the central goal of correctly
resolving as many HGVS strings as possible. Valid HGVS strings can fail to resolve (lack of
data) and many real-world strings are invalid. We aim to fix both. We had to solve a number
of problems including cleaning invalid HGVS strings, collecting as many historical
transcript versions as possible, and converting between different genome builds. As not all
transcript versions were available in all builds, we attempted to find the nearest
transcript version available for that build that had the same exonic structure and was safe
to substitute (opt-in and flagged).

cdot does not perform its own HGVS resolution, but instead extends existing libraries, by
providing transcript resources or as a cleaning pre-processor. cdot reads the official GFF
or GTF releases from RefSeq and Ensembl, and then converts them into a widely supported JSON
format that allows us to collect all of the {{ coverage.total_count | commas }} versioned
transcript alignments across GRCh37, GRCh38, and T2T genome builds [@Nurk2022]. Almost all
languages have JSON libraries that have been highly optimized. JSON is also the standard
format for transferring data across the internet via a REST server, which we provide at
cdotlib.org, making it possible to access through most workplace firewalls which allow web
traffic. We provide our cleaning library, which fixes many common mistakes and returns a
record of what fixes were made.

We validate and benchmark cdot by comparing it against UTA on ClinVar VCV XML, which records
the original transcript version that was submitted by the lab at the time, giving a
historical test record. We measure performance in HGVS resolved per second, as well as the
number resolved. To test the HGVS cleaning and fixes, we take public ClinVar data and then
synthetically modify it to match the problems we found in the invalid HGVS strings from our own
private search data, and we compare our fixes to other tools, including LOVD,
VariantValidator and Mutalyzer.