# Figures

![](paper/figures/figure1.svg)

**Figure 1. cdot architecture and data flow.** **(A)** Data generation: a Snakemake
pipeline merges historical RefSeq GFF3 and Ensembl GTF releases, plus alignments cdot
makes with splign for the versions those files do not place on a chromosome, into JSON.gz
files. These are hosted on GitHub and loaded into
the REST API at cdotlib.org. **(B)** Variant resolution: `clean_hgvs_with_transcripts()` cleans an HGVS
string, then biocommons HGVS resolves it using transcripts from a cdot data provider and
sequences from SeqRepo or a genome FASTA. Opt-in helpers map a gene symbol to its MANE
transcript or substitute a transcript version.

![](paper/figures/figure2_submitted_by_year.svg)

**Figure 2. ClinVar submitted strings matched by cdot, by UTA and by VVTA, by year of
first submission.** VVTA is VariantValidator's transcript archive, release
{{ versions.vvta_version }}. Each bar is the share of the
{{ clinvar_submitted.full_n | commas }} unique submitted pairs whose transcript HGVS,
exactly as submitted, resolved to ClinVar's GRCh38 coordinate, grouped by the year the
pair was first submitted (n pairs under each group). From 2016 on, UTA is lowest for 2024
({{ clinvar_submitted_by_year.y2024_uta_pct | pct(1) }}) and 2025
({{ clinvar_submitted_by_year.y2025_uta_pct | pct(1) }}), the 2 years that hold the most
pairs. The pairs UTA does not match in those years cite older transcript versions: about
three quarters of them a version UTA aligns to GRCh37 but not to GRCh38, and nearly all
of the rest a version UTA does not hold. None cites a version newer than UTA's newest for
that transcript.
