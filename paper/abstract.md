# cdot: resolving as many real-world HGVS strings as possible

David M Lawrence^1,2,3,\*^, Emma Tudini^4^, James Andrews^1,2,3^, Thomas Litster^1,2,3^,
Chung Hoow Kok^1,2,3^, Amanda B Spurdle^4^, Hamish S Scott^1,3^

^1^ Department of Genetics and Molecular Pathology, Centre for Cancer Biology, SA Pathology,
Adelaide, SA 5000, Australia\
^2^ Data and Bioinformatics Innovation, Department of Genetics and Molecular Pathology, SA Pathology,
Adelaide, SA 5000, Australia\
^3^ Centre for Cancer Biology, School of Pharmacy and Biomedical Science, College of Health,
Adelaide University, Adelaide, SA 5000, Australia\
^4^ Population Health, QIMR Berghofer Medical Research Institute, Brisbane, QLD 4006, Australia

^\*^ To whom correspondence should be addressed.

# Abstract

**Motivation:**

Clinical labs typically report variants using c.HGVS strings, which use a transcript
version as the reference sequence. Transcripts are replaced over time, leaving a large proportion
of historical clinical data recorded against legacy transcripts.

Existing transcript resources such as the Universal Transcript Archive (UTA) and VariantValidator's VVTA are
incomplete, so valid HGVS strings can fail to resolve.

Many real-world strings are invalid: users of our production systems regularly entered
malformed HGVS strings.

**Results:**

We introduce cdot, a Python library and transcript data resource which complements existing HGVS
libraries by providing them with more transcript versions, and cleaning invalid HGVS strings.

We provide {{ (coverage.total_count / 1e6) | dp(1) }}M transcript/genome alignments
from {{ sources.refseq_grch37_releases + sources.refseq_grch38_releases + sources.refseq_t2t_releases }}
RefSeq GFF3s and
{{ sources.ensembl_grch37_releases + sources.ensembl_grch38_releases + sources.ensembl_t2t_releases }}
Ensembl GTFs, which is {{ coverage.improvement_fold | dp(1) }}x the size of UTA. We validated this against
{{ (clinvar_submitted.full_n / 1e6) | dp(1) }}M historical ClinVar submissions
({{ clinvar_submitted.version_not_current_pct | pct(1) }} using versions no longer current).
cdot matched ClinVar for
{{ clinvar_submitted.cdot_resolved_pct | pct(1) }} vs UTA's
{{ clinvar_submitted.uta_resolved_pct | pct(1) }} and VVTA
{{ clinvar_submitted.vvta_resolved_pct | pct(1) }}.

cdot REST was {{ benchmark.cdot_rest_vs_uta_remote_ratio | int | commas }}x faster than the public UTA.

cdot's automated cleaning of free text HGVS entered by users in a search box improved parsing from
{{ cleaning_corpus.as_submitted_pct | pct(1) }} to {{ cleaning_corpus.after_pct | pct(1) }}.

**Availability and Implementation:**

https://github.com/SACGF/cdot; `pip install cdot`; MIT licence, archived at
https://doi.org/10.5281/zenodo.25705287. Data files (JSON.gz) are published under CC0 on the GitHub
releases page; a REST API is served at cdotlib.org.

**Contact:** david.lawrence@sa.gov.au

**Supplementary information:** Supplementary data are available at *Bioinformatics*
online.
