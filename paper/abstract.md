# cdot: fast, versioned RefSeq and Ensembl transcript data for HGVS resolution

# Abstract

**Motivation:**

Clinical labs typically report variants using HGVS c. (coding) strings, which use a
transcript version (NM_000492.3) as the reference sequence. RefSeq/Ensembl create new
transcript versions over time, with their releases containing only the current versions,
for instance {{ (100 - coverage.refseq_grch38_latest_pct) | dp(0) }}% of RefSeq GRCh38
transcript versions are not present in the latest release
{{ coverage.refseq_grch38_latest_release }}. Thus over time, a large proportion of
historical clinical data becomes stored against legacy transcripts -
{{ clinvar_submitted.version_not_current_pct | pct(1) }} of historical ClinVar records were
submitted using versions that are no longer current.

Our team works on the Australian Genomics project Shariant, which collects clinical variants
from {{ literature.shariant_n_labs }} Australian clinical labs, including historical data up
to {{ historical.oldest_classification_years }} years old. Often c. HGVS were the only
coordinates available, so resolving legacy HGVS became critical to the project. We found
existing transcript resources such as Universal Transcript Archive (UTA) were incomplete,
holding less than half of RefSeq transcript versions that we could find, and lacking Ensembl.
Local installation was difficult, and using the public server was slow and blocked by our
firewall. We also noticed users searching for HGVS on our site were often using invalid
HGVS.

**Results:**

We introduce cdot, an open source project and data source that complements existing HGVS
libraries in support of the goal of resolving as many HGVS strings as possible: providing
transcript versions, fixing malformed strings and substituting versions.

We provide {{ (coverage.total_count / 1e6) | dp(1) }}M transcript/genome alignments
({{ coverage.improvement_fold | dp(1) }}x UTA) including for T2T-CHM13v2.0 (a first for
Python HGVS libraries). We validated against {{ (clinvar_submitted.full_n / 1e6) | dp(1) }}M
historical ClinVar HGVS submissions. cdot matched ClinVar's coordinate for
{{ clinvar_submitted.cdot_resolved_pct | pct(1) }} vs UTA's
{{ clinvar_submitted.uta_resolved_pct | pct(1) }}.

Data can be loaded from a single gzipped JSON file or via a REST API across the internet.
Our performance was {{ benchmark.cdot_local_tps | int }} HGVS/s from local JSON,
{{ benchmark.cdot_local_vs_uta_local_ratio | dp(0) }}x as fast as local UTA. Over the
internet, cdot REST was {{ benchmark.cdot_rest_vs_uta_remote_ratio | int }}x faster than
public UTA or {{ benchmark.cdot_rest_prefetch_vs_uta_remote_ratio | int | commas }}x using
batch prefetch.

We clean invalid strings, and benchmarked against a private corpus of
{{ cleaning_corpus.corpus_n | commas }} HGVS search strings used in our production systems.
We were able to improve parsing from {{ cleaning_corpus.as_submitted_pct | pct(1) }} to
{{ cleaning_corpus.after_pct | pct(1) }} (rescuing {{ cleaning_corpus.rescued | commas }}
additional strings, {{ cleaning_corpus.rescued_share_pct | pct(0) }} of those that
failed).

To resolve transcript versions unavailable in a build, we allow opt-in version substitution
with structure checks. Of the
{{ (version_safety_validation.n_safe_substitutions / 1e6) | dp(1) }}M substitutions
where the check passed, none changed coordinates.

**Availability and Implementation:**

https://github.com/SACGF/cdot; `pip install cdot`; MIT licence. Data files (JSON.gz) are
published on the GitHub releases page and archived at [Zenodo DOI]; a REST API is served
at cdotlib.org.

**Contact:** [email]

**Supplementary information:** Supplementary data are available at *Bioinformatics*
online.
