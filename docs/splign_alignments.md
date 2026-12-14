# Aligning transcripts with no chromosome placement (splign)

Maintainers only. Some RefSeq transcript versions have no alignment to a chromosome of a genome build in any
source cdot is built from:

- **Scaffold only.** NCBI's alignments place some retired versions only on a patch or alt locus scaffold
  (`NW_`/`NT_`), so a `c.` HGVS on them can't be converted to a chromosome coordinate.
- **Other build only.** A version annotated on GRCh38 and never on GRCh37, or the other way round.

cdot aligns these itself with NCBI [splign](https://www.ncbi.nlm.nih.gov/sutils/splign/), the aligner UTA
uses. This is done by hand, rarely, outside the data release build: the output is one cdot JSON file per
build, uploaded to a build input release and listed first in the RefSeq sources of
[`cdot_transcripts.yaml`](../generate_transcript_data/cdot_transcripts.yaml) (a `json_url` source). As
it is merged first, a chromosome placement from any annotation or NCBI alignment replaces it, and a later
source that has the version only on a scaffold keeps it as the primary alignment, with the scaffold one in
`alt_alignments`. Alignments cdot made have `aligned_by` (eg `"splign 2.1.0"`) on their genome build.

Some of these versions have an official alignment after all, in NCBI's archived `knownrefseq_alignments`
files (see [NCBI's archived alignments](#ncbi-archived-alignments)), which are merged after the splign files
and replace cdot's own.

## Install

NCBI's prebuilt Linux binaries run as downloaded. Pairwise mode needs no BLAST database or `compart`.

```bash
mkdir splign && cd splign
curl -L -O https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/splign/linux-i64/splign.tar.gz
tar xzf splign.tar.gz
./splign -version  # splign: 2.1.0
```

You also need a genome FASTA for each build with RefSeq contig names (`NC_000001.11`...), indexed with
`samtools faidx`, eg NCBI's `GCF_000001405.39_GRCh38.p13_genomic.fna.gz`,
`GCF_000001405.25_GRCh37.p13_genomic.fna.gz` and `GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz`, and the `build` extra (`pip install -e ".[build]" pysam`).

## Run

Run from the repo root with `PYTHONPATH=.`, giving the merged RefSeq files of the latest data release.
Each step writes to the work directory and the next reads it. `fetch` and `align` skip what is already
done, so can be rerun after a failure.

```bash
WORK=splign_work
generate_transcript_data/splign_alignments.py --work-dir $WORK jobs \
    cdot-0.2.40.refseq.GRCh37.json.gz cdot-0.2.40.refseq.GRCh38.json.gz cdot-0.2.40.refseq.T2T-CHM13v2.0.json.gz
generate_transcript_data/splign_alignments.py --work-dir $WORK fetch
generate_transcript_data/splign_alignments.py --work-dir $WORK align --splign splign/splign \
    --genome-fasta GRCh37=GCF_000001405.25_GRCh37.p13_genomic.fna.gz \
    --genome-fasta GRCh38=GCF_000001405.39_GRCh38.p13_genomic.fna.gz \
    --genome-fasta T2T-CHM13v2.0=GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz
generate_transcript_data/splign_alignments.py --work-dir $WORK to_json \
    cdot-0.2.40.refseq.GRCh37.json.gz cdot-0.2.40.refseq.GRCh38.json.gz cdot-0.2.40.refseq.T2T-CHM13v2.0.json.gz \
    --splign splign/splign --output-dir . \
    --url "https://github.com/SACGF/cdot/releases/download/splign_alignments_2026_12/cdot_splign_alignments.{genome_build}.json.gz"
```

- `jobs` finds the `NM_`/`NR_` versions with no chromosome alignment on each build, and the region of the
  chromosome to look in. For a scaffold-only version, its scaffold alignment projected onto the chromosome
  with NCBI's `all_alt_scaffold_placement.txt` (every patch release, downloaded to the work directory), widened
  by 100 kb plus the difference in length of the scaffold and the region it replaces, as it is approximate. For
  the rest, the chromosome span of the accession's other versions on the build, or the gene's. Versions
  with neither are listed in `<build>/no_locus.tsv`. The region aligned against is that locus with 1 Mb
  either side. A locus inside a pseudoautosomal region (PAR) is also aligned against at its copy on the other
  sex chromosome (GRCh37 and GRCh38 only). T2T-CHM13v2.0 has no patches or alt loci, so has no scaffold-only
  versions.
- `fetch` downloads the transcript sequences and the CDS of each `NM_` from NCBI E-utilities (SeqRepo
  lacks most retired versions). The CDS is NCBI's, as the merged data has the wrong one for some versions
  whose only alignment is partial (eg `NM_014751.4`).
- `align` runs `splign -direction sense -min_hole_len 300` on each, on all cores. About 20 minutes for
  40,000 on 8 cores.
- `to_json` takes the best alignment (most matching bases) that overlaps the locus, and refuses the
  transcript when:
  - nothing aligns at the locus (`not_at_locus`),
  - a second alignment at the locus, other than the PAR copy, has at least 90% of the best one's matching
    bases, eg a paralogue (`ambiguous`),
  - for a scaffold-only version, transcripts of the build overlap its exons on the same strand and none is of
    its gene (accession, GeneID, symbol or HGNC), eg a paralogue when the gene is only on an alt locus
    (`other_gene`),
  - part of the transcript between its ends doesn't align (`unaligned_internal`),
  - an intron with non-canonical splice sites is inside an exon of NCBI's alignment of the version, on
    either build, eg where part of an exon is missing from the genome and splign put the rest elsewhere
    (`split_exon`),
  - less than 95% of the transcript (less any poly-A tail) aligns (`low_coverage`),
  - the CDS ends don't align (`cds_not_aligned`).

  It writes `cdot_splign_alignments.<build>.json.gz` and `<build>/refused.tsv` (with the `no_locus` ones),
  and prints the counts, which are also in the file's `metadata`. The transcript fields (gene, protein...)
  are copied from the merged file of the build, or of the other build when it isn't there, with NCBI's CDS.
  A PAR transcript's chrX alignment is the primary one and its chrY copy is in `alt_alignments`, as in the
  annotations.
  An alignment that isn't perfect gets `genome_mismatch.alignment`, the stats RefSeq gives on its
  `cDNA_match` rows (`num_mismatch`, `gap_count`, `pct_identity_gap`, and `pct_coverage` less any poly-A tail).

## Publish

Upload the two files to a new build input release (eg tag `splign_alignments_2026_12`, the tag in `--url`),
then point the `json_url` of the two `..._RefSeq_splign_...` sources in `cdot_transcripts.yaml` at them.
The next data release merges them.

## Keeping them up to date

A new source can bring versions that have no chromosome alignment. The data release workflow runs
`splign_alignments.py check` on the merged files, which prints a warning (in the "Check splign alignments" step
and the run summary) with the number of these versions that the splign files neither align nor refuse. To
cover them, rerun all the steps above on the merged files of the new release and replace the build input
release. `jobs` ignores the alignments cdot made, so the new files have every version, not only the new ones.

## NCBI archived alignments

Until February 2024 NCBI published alignments of every current known RefSeq transcript to GRCh37 and GRCh38,
updated daily and apart from the annotation releases. The snapshots kept, in
<https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/alignments/ARCHIVE/all/>, have versions no annotation release
places on a chromosome (#345). Each is a source in `cdot_transcripts.yaml`, converted by the build like an
annotation release. They are only `cDNA_match` rows, so each source's `transcript_table_url` is a table of the
gene, codons and protein of every version they align, from NCBI's record of the version (its feature table).
The records of versions do not change, so the table is made once, by hand, with
[`ncbi_alignments.py`](../generate_transcript_data/ncbi_alignments.py), from the downloaded snapshots:

```bash
python3 -m generate_transcript_data.ncbi_alignments --output knownrefseq_transcripts.tsv \
    downloads/gzipped/Homo_sapiens_*_RefSeq_knownrefseq_*.gz
gzip knownrefseq_transcripts.tsv
```

and uploaded to a build input release (tag `ncbi_alignments_2026_12`). A version with no gene in the table
(NCBI has no record of it) is skipped, and so is one whose CDS is outside its alignment.

The snapshot sources are listed after the splign alignments, so these official alignments replace cdot's own,
and before the annotation releases, whose records of a version are more complete. A splign `jobs` run on a
release built with them only aligns the versions they do not place.
