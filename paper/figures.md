# Figures

![](paper/figures/figure1.svg)

**Figure 1. cdot architecture and data flow.** **(A)** The Snakemake pipeline merges RefSeq GFF3
and Ensembl GTF releases, NCBI's archived alignments and our own splign alignments (preferring
official releases). The JSON.gz files are released on GitHub and loaded by the REST server at
cdotlib.org. **(B)** `clean_hgvs_with_transcripts()` pre-processes a string before passing to
biocommons hgvs, which resolves it using transcripts from a cdot data provider (local JSON, REST
or Ensembl TARK) using sequences from SeqRepo or genome FASTA. Opt in cleaning can map a gene
symbol to MANE transcript or perform transcript version substitution.

# References
