# GitHub release file details

We distribute pre-built `.json.gz` files of transcripts via
[GitHub releases](https://github.com/SACGF/cdot/releases).

The main files contain **every historical transcript** - useful for maximum compatibility when you
want to resolve as many HGVS strings as possible.

The gene symbol associated with a gene (and thus a transcript version) can change between GTFs (i.e.
it is not part of what is frozen in a transcript version). When generating these historical files, we
use the gene/transcript version from the **most recent** GTF.

| Annotation Consortium | Build | File |
|------------------------|-------|------|
| Ensembl | GRCh37 | `cdot-0.2.42.ensembl.GRCh37.json.gz` |
| Ensembl | GRCh38 | `cdot-0.2.42.ensembl.GRCh38.json.gz` |
| Ensembl | T2T-CHM13v2.0 | `cdot-0.2.42.ensembl.T2T-CHM13v2.0.json.gz` |
| Ensembl | All builds | `cdot-0.2.42.all-builds-ensembl-grch37_grch38_t2t-chm13v2.0.json.gz` |
| RefSeq | GRCh37 | `cdot-0.2.42.refseq.GRCh37.json.gz` |
| RefSeq | GRCh38 | `cdot-0.2.42.refseq.GRCh38.json.gz` |
| RefSeq | T2T-CHM13v2.0 | `cdot-0.2.42.refseq.T2T-CHM13v2.0.json.gz` |
| RefSeq | All builds | `cdot-0.2.42.all-builds-refseq-grch37_grch38_t2t-chm13v2.0.json.gz` |

The all-builds file holds GRCh37, GRCh38 and T2T-CHM13v2.0 coordinates in one file, so you only need
it or the per-build files, not both.

RefSeq transcript alignments on RefSeqGenes (`NG_`), and the LRG and genome placements of each `NG_`, are
in a separate file, `cdot-0.2.42.refseqgene.json.gz`. You only need it to map to `NG_` or LRG genomic
coordinates (see [NG_ and LRG](examples_biocommons.md#refseqgene-ng_-and-lrg)), with a RefSeq file above. To find these files for the latest release in code, see
[Finding the latest data programmatically](local_json_files.md#finding-the-latest-data-programmatically).

Because the files above contain the most recent transcript, if you want the transcript versions /
gene symbols to match exactly what was in a release, you need to use `.json.gz` files produced from a
**single GTF/GFF release**. We publish the newest 2 annotation releases of each consortium and genome
build, eg to match the
[release version used in Ensembl VEP](https://asia.ensembl.org/info/docs/tools/vep/script/vep_cache.html#cache_content)
annotation:

| Annotation Consortium | Build | File |
|------------------------|-------|------|
| Ensembl | GRCh37 | `cdot-0.2.42.Homo_sapiens_GRCh37_Ensembl_85.gtf.json.gz` |
| Ensembl | GRCh37 | `cdot-0.2.42.Homo_sapiens_GRCh37_Ensembl_87.gtf.json.gz` |
| Ensembl | GRCh38 | `cdot-0.2.42.Homo_sapiens_GRCh38_Ensembl_115.gtf.json.gz` |
| Ensembl | GRCh38 | `cdot-0.2.42.Homo_sapiens_GRCh38_Ensembl_116.gtf.json.gz` |
| Ensembl | T2T-CHM13v2.0 | `cdot-0.2.42.Homo_sapiens_T2T-CHM13v2.0_Ensembl_2022_06.gtf.json.gz` |
| Ensembl | T2T-CHM13v2.0 | `cdot-0.2.42.Homo_sapiens_T2T-CHM13v2.0_Ensembl_2022_07.gtf.json.gz` |
| RefSeq | GRCh37 | `cdot-0.2.42.Homo_sapiens_GRCh37_RefSeq_105.20220307.gff.json.gz` |
| RefSeq | GRCh37 | `cdot-0.2.42.Homo_sapiens_GRCh37_RS_2024_09.json.gz` |
| RefSeq | GRCh38 | `cdot-0.2.42.Homo_sapiens_GRCh38_RefSeq_RS_2025_08.gff.json.gz` |
| RefSeq | GRCh38 | `cdot-0.2.42.Homo_sapiens_GRCh38_RefSeq_RS_2026_11.gff.json.gz` |
| RefSeq | T2T-CHM13v2.0 | `cdot-0.2.42.Homo_sapiens_T2T-CHM13v2.0_RefSeq_RS_2025_08.gff.json.gz` |
| RefSeq | T2T-CHM13v2.0 | `cdot-0.2.42.Homo_sapiens_T2T-CHM13v2.0_RefSeq_RS_2026_11.gff.json.gz` |

The list of released files comes from
[`cdot_transcripts.yaml`](../generate_transcript_data/cdot_transcripts.yaml), via
[`release_assets.py`](../generate_transcript_data/release_assets.py). Older releases shipped other
single release files (eg data_v0.2.39 has Ensembl 112 to 116 for GRCh38), and used different file names (eg data_v0.2.25 used lowercase builds such as
`cdot-0.2.25.refseq.grch38.json.gz`).

## Annotation releases in the merged files

The annotation releases merged into the files above, from
[`cdot_transcripts.yaml`](../generate_transcript_data/cdot_transcripts.yaml). Newer releases take precedence.

| Annotation Consortium | Build | Releases | Names |
|------------------------|-------|---------:|-------|
| Ensembl | GRCh37 | 3 | 82, 85, 87 |
| Ensembl | GRCh38 | 36 | 81 to 116 |
| Ensembl | T2T-CHM13v2.0 | 2 | 2022_06, 2022_07 |
| RefSeq | GRCh37 | 8 | p5, 103 to 105, 105.20190906, 105.20201022, 105.20220307, RS_2024_09 |
| RefSeq | GRCh38 | 21 | 106 to 109, 109.GCF, 109.20190607, 109.20190905, 109.20191205, 109.20200228, 109.20200522, 109.20200815, 109.20201120, 109.20210226, 109.20210514, 109.20211119, 110, RS_2023_03, RS_2023_10, RS_2024_08, RS_2025_08, RS_2026_11 |
| RefSeq | T2T-CHM13v2.0 | 6 | 110, RS_2023_03, RS_2023_10, RS_2024_08, RS_2025_08, RS_2026_11 |

RefSeq numbered releases with a date are updates of that release, and `RS_` releases are named by year and month.
Ensembl's T2T-CHM13v2.0 annotations are rapid releases, also named by year and month. The RefSeq files also have
NCBI's archived `knownrefseq_alignments` and cdot's own [splign alignments](splign_alignments.md), for versions no
annotation release places on a chromosome.

## See also

- [Using local downloaded JSON.gz files](local_json_files.md)
- [JSON data format reference](json_data_format.md)
