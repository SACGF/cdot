# cdot: fast, versioned RefSeq and Ensembl transcript data for HGVS resolution

# Abstract

**Motivation:**

Clinical labs report variants using HGVS c. strings, which use a transcript version as the
reference sequence. RefSeq/Ensembl create new transcript versions, leading to replacement
over time. For instance,
{{ (100 - coverage.refseq_grch38_latest_pct) | dp(0) }}% of RefSeq GRCh38 transcript versions
are not present in the latest release. A large proportion of historical clinical data is
recorded against legacy transcripts.

Existing transcript resources such as the Universal Transcript Archive (UTA) were
incomplete, and lacking Ensembl transcripts.

Users searching for variants often entered invalid HGVS strings. We could often tell what
they intended, and wanted to redirect them to the correct results.

**Results:**

We introduce cdot, an open source project that complements existing HGVS libraries with the
goal of resolving as many HGVS strings as possible.

We provide {{ (coverage.total_count / 1e6) | dp(1) }}M transcript/genome alignments
({{ coverage.improvement_fold | dp(1) }}x UTA). We validated this by performing
c. HGVS to genomic coordinate conversion against
{{ (clinvar_submitted.full_n / 1e6) | dp(1) }}M historical ClinVar HGVS submissions
({{ clinvar_submitted.version_not_current_pct | pct(1) }} using versions that are no longer
current). cdot matched ClinVar for
{{ clinvar_submitted.cdot_resolved_pct | pct(1) }} vs UTA's
{{ clinvar_submitted.uta_resolved_pct | pct(1) }}.

Data can be loaded from a single gzipped JSON file or via a REST API. cdot REST was
{{ benchmark.cdot_rest_vs_uta_remote_ratio | int }}x faster than the public UTA
database.

Cleaning invalid strings, we were able to improve parsing from
{{ cleaning_corpus.as_submitted_pct | pct(1) }} to {{ cleaning_corpus.after_pct | pct(1) }}.

**Availability and Implementation:**

https://github.com/SACGF/cdot; `pip install cdot`; MIT licence. Data files (JSON.gz) are
published on the GitHub releases page and archived at [Zenodo DOI]; a REST API is served
at cdotlib.org.

**Contact:** [email]

**Supplementary information:** Supplementary data are available at *Bioinformatics*
online.
