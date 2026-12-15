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
