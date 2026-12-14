# cdot: resolving as many HGVS strings as possible

# Abstract

**Motivation:**

Clinical labs typically report variants using c.HGVS strings, which use a transcript
version as the reference sequence. A large proportion of historical clinical data is
recorded against legacy transcripts.

Existing transcript resources such as the Universal Transcript Archive (UTA) are
incomplete.

Users of our production systems searching for variants regularly entered invalid HGVS
strings. We could tell what they intended, and wanted to redirect them to the correct results.

**Results:**

We introduce cdot, which complements existing HGVS libraries by providing them with more
transcript versions, and cleaning invalid HGVS strings.

We provide {{ (coverage.total_count / 1e6) | dp(1) }}M transcript/genome alignments
from {{ sources.refseq_grch37_releases + sources.refseq_grch38_releases + sources.refseq_t2t_releases }}
RefSeq GFF3s and
{{ sources.ensembl_grch37_releases + sources.ensembl_grch38_releases + sources.ensembl_t2t_releases }}
Ensembl GTFs, which is {{ coverage.improvement_fold | dp(1) }}x the size of UTA. We validated this against
{{ (clinvar_submitted.full_n / 1e6) | dp(1) }}M historical ClinVar submissions
({{ clinvar_submitted.version_not_current_pct | pct(1) }} using versions no longer current).
cdot matched ClinVar for
{{ clinvar_submitted.cdot_resolved_pct | pct(1) }} vs UTA's
{{ clinvar_submitted.uta_resolved_pct | pct(1) }} and VariantValidator's VVTA
{{ clinvar_submitted.vvta_resolved_pct | pct(1) }}.

cdot REST was {{ benchmark.cdot_rest_vs_uta_remote_ratio | int | commas }}x faster than the public UTA.

After cleaning free text HGVS entered by users in a search box, parsing improved from
{{ cleaning_corpus.as_submitted_pct | pct(1) }} to {{ cleaning_corpus.after_pct | pct(1) }}.

**Availability and Implementation:**

https://github.com/SACGF/cdot; `pip install cdot`; MIT licence. Data files (JSON.gz) are
published under CC0 on the GitHub releases page and archived at [Zenodo DOI]; a REST API is served
at cdotlib.org.

**Contact:** david.lawrence@sa.gov.au

**Supplementary information:** Supplementary data are available at *Bioinformatics*
online.
