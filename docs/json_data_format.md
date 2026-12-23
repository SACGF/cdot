# cdot JSON data format

> Auto-generated from the typed models in [`cdot/models.py`](../cdot/models.py) by `generate_transcript_data/generate_json_docs.py`. Do not edit by hand.

Generated from cdot **0.3.0**. A machine-readable [JSON Schema](cdot-json-schema.json) is generated alongside this file.

See [Coordinates & exon alignments](coordinates_and_exons.md) for a conceptual walk-through of exon coordinates, exon ordering and the alignment gap strings.

```python
from cdot import models

data = models.load("cdot-0.2.39.refseq.GRCh38.json.gz")
tx = data.transcripts["NM_001637.3"]
print(tx.gene_name, tx.protein)
for build_name, build in tx.genome_builds.items():
    for exon in build.exons:
        print(exon.alt_start, exon.alt_end, exon.cds_start, exon.gap)
```

## Example

One entry of `transcripts`, RUNX1 `NM_001001890.3` ([live version](https://cdotlib.org/transcript/NM_001001890.3)). `alt_alignments` is left out. Each exon is `[alt_start, alt_end, exon_id, cds_start, cds_end, gap]`, see [Exon](#exon).

```json
{
  "biotype": ["mRNA"],
  "description": "RUNX family transcription factor 1, transcript variant 2",
  "gene_name": "RUNX1",
  "gene_version": "861",
  "genome_builds": {
    "GRCh37": {
      "ccds": "CCDS42922.1",
      "cds_end": 36259409,
      "cds_start": 36164431,
      "contig": "NC_000021.8",
      "exons": [
        [36160097, 36164907, 5, 2474, 7283, null],
        [36171597, 36171759, 4, 2312, 2473, null],
        [36206706, 36206898, 3, 2120, 2311, null],
        [36231770, 36231875, 2, 2015, 2119, null],
        [36252853, 36253010, 1, 1858, 2014, null],
        [36259139, 36260996, 0, 1, 1857, null]
      ],
      "note": "isoform AML1b is encoded by transcript variant 2",
      "source": ["BestRefSeq"],
      "start": 36160097,
      "stop": 36260996,
      "strand": "-",
      "url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.25-RS_2024_09/GCF_000001405.25_GRCh37.p13_genomic.gff.gz"
    },
    "GRCh38": {
      "ccds": "CCDS42922.1",
      "cds_end": 34887112,
      "cds_start": 34792134,
      "contig": "NC_000021.9",
      "exons": [
        [34787800, 34792610, 5, 2474, 7283, null],
        [34799300, 34799462, 4, 2312, 2473, null],
        [34834409, 34834601, 3, 2120, 2311, null],
        [34859473, 34859578, 2, 2015, 2119, null],
        [34880556, 34880713, 1, 1858, 2014, null],
        [34886842, 34888699, 0, 1, 1857, null]
      ],
      "note": "isoform AML1b is encoded by transcript variant 2",
      "source": ["BestRefSeq"],
      "start": 34787800,
      "stop": 34888699,
      "strand": "-",
      "url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2026_11/GCF_000001405.40_GRCh38.p14_genomic.gff.gz"
    },
    "T2T-CHM13v2.0": {
      "cds_end": 33269970,
      "cds_start": 33174739,
      "contig": "NC_060945.1",
      "exons": [
        [33170405, 33175215, 5, 2474, 7283, null],
        [33181904, 33182066, 4, 2312, 2473, null],
        [33217004, 33217196, 3, 2120, 2311, null],
        [33242344, 33242449, 2, 2015, 2119, null],
        [33263416, 33263573, 1, 1858, 2014, null],
        [33269700, 33271557, 0, 1, 1857, null]
      ],
      "genome_mismatch": {
        "exceptions": ["annotated by transcript or proteomic data"],
        "transcript": {
          "substitutions": 2
        }
      },
      "note": "isoform AML1b is encoded by transcript variant 2",
      "source": ["BestRefSeq"],
      "start": 33170405,
      "stop": 33271557,
      "strand": "-",
      "url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_009914755.1-RS_2026_11/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz"
    }
  },
  "hgnc": "10471",
  "id": "NM_001001890.3",
  "protein": "NP_001001890.1",
  "start_codon": 1587,
  "stop_codon": 2949
}
```

## CdotData

The top-level contents of a cdot JSON(.gz) file.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `cdot_version` | string | yes |  |
| `genome_builds` | array of string | yes |  |
| `transcripts` | object ([Transcript](#transcript) values) | no | Keyed by transcript accession (e.g. `NM_001637.3`). |
| `genes` | object ([Gene](#gene) values) | no | Keyed by **gene ID** (e.g. RefSeq `80167`), *not* the symbol - the symbol is in each gene's `gene_symbol` field. For UTA-sourced data the gene ID is unknown, so a placeholder symbol is used as the key instead. |
| `refseqgene` | object ([RefSeqGene](#refseqgene) values) | no | `NG_` accession -> RefSeqGene, only in the RefSeqGene file. Data schema >= 0.2.39. |
| `metadata` | object (any values) or null | no | Release provenance (input_files, method, sys.argv, url_counts, ...); freeform, present in merged release files. |

## Transcript

A single transcript and its per-build coordinates.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `id` | string | yes | Transcript accession, e.g. `'NM_001637.3'`. |
| `genome_builds` | object ([GenomeBuild](#genomebuild) values) | yes | Build name (`'GRCh37'` / `'GRCh38'` / `'T2T-CHM13v2.0'`) -> coordinates. |
| `gene_name` | string or null | no |  |
| `gene_version` | string or null | no |  |
| `biotype` | array of string or null | no | Transcript types, as a sorted list. From a GTF/GFF3 this has `'mRNA'` (coding) or `'ncRNA'` (non-coding), plus the source's own type for this transcript: the RefSeq GFF3 row type (eg `'mRNA'`, `'lnc_RNA'`, `'tRNA'`) or the Ensembl transcript biotype (eg `'protein_coding'`, `'retained_intron'`, `'nonsense_mediated_decay'`). Ensembl GFF3 data has both the row type and the biotype. |
| `protein` | string or null | no | Protein accession (coding transcripts only). |
| `start_codon` | integer or null | no | 0-based transcript (cDNA) coordinate of the CDS start (coding only). Together with `stop_codon` this is a half-open interval, so `seq[start_codon:stop_codon]` is the CDS. Passed through unchanged as biocommons `cds_start_i`. |
| `stop_codon` | integer or null | no | 0-based transcript (cDNA) coordinate of the CDS end, exclusive (coding only). Passed through unchanged as biocommons `cds_end_i`. |
| `hgnc` | string or null | no | HGNC ID of the transcript's gene, without the `HGNC:` prefix, eg `'19316'`. Ensembl transcripts get it from GENCODE (Ensembl 97 onwards, GRCh38 only), and in merged files (data schema >= 0.2.39) from the HGNC record of their Ensembl gene. |
| `description` | string or null | no | RefSeq transcript description, the GFF `product` of the transcript row, eg `'actinin alpha 3, transcript variant 1, coding'`. Absent for Ensembl. Data schema >= 0.2.38. |
| `cdot` | string or null | no | cdot version that generated/last touched this transcript record. |
| `source` | array of string or null | no | Annotation source(s) this transcript came from (e.g. `['NCBI']`). |
| `partial` | integer or null | no | Non-zero if the transcript is annotated as partial/incomplete. |
| `fake` | boolean or null | no | `True` for a transcript cdot made up because the annotation has none: the RefSeq mitochondrial genes (`fake-rna-ND1`, `fake-rna-TRNF` etc on `NC_012920.1`), which have no NM_/NR_ accession. It has coordinates (and a protein for the 13 coding genes) but there is no transcript sequence record, so don't write `c.`/`n.` HGVS against it, use `NC_012920.1:m.` instead. The ID has no version. Absent (not `False`) for real transcripts. Data schema >= 0.2.37. |
| `translation` | [Translation](#translation) or null | no | How to translate the CDS where the standard genetic code isn't enough (coding only). The same on every genome build. Absent when the source has nothing to add. Data schema >= 0.2.35. |
| `lrg` | string or null | no | LRG transcript this RefSeq transcript version is, eg `'LRG_1t1'` on `NM_000088.3`. From NCBI `LRG_RefSeqGene`. Data schema >= 0.2.38. |
| `lrg_protein` | string or null | no | LRG protein of `lrg`, eg `'LRG_1p1'`. Data schema >= 0.2.38. |
| `suppressed` | string or null | no | Set when NCBI has suppressed this RefSeq transcript version, to the reason in the RefSeq release catalog's removed-records: `'permanently suppressed'` or `'temporarily suppressed'`. Absent otherwise. Merged RefSeq files only. cdot still returns suppressed transcripts from gene and region queries, leaving it to clients to filter them out. Data schema >= 0.2.39. |

## Translation

How to translate a transcript's CDS (`Transcript.translation`). Data schema >= 0.2.35.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `transl_table` | integer or null | no | NCBI genetic code of the CDS (eg `2` for vertebrate mitochondria), when the source names one (RefSeq `transl_table`). Ensembl GTFs don't name one, so cdot sets `2` for Ensembl transcripts on `NC_012920.1` (mitochondria). Absent means the standard code or unknown. |
| `transl_except` | object (array of integer values) or null | no | Codons that code for another amino acid than `transl_table` says: amino acid (as in the RefSeq `transl_except` attribute) -> codon numbers, 1-based within the CDS, ie the amino acid positions in the protein. `'Sec'` (selenocysteine) comes from RefSeq `transl_except` and Ensembl GTF `Selenocysteine` rows. `'TERM'` marks a stop codon, eg one that the poly(A) tail completes, so the CDS length is not a multiple of 3. `'Other'` is eg stop codon readthrough. Codon 1 is a non-AUG start (eg `'Met'` or `'Leu'`). RefSeq corrections of a codon where the genome differs from the transcript depend on the build, so are in `GenomeBuild.genome_mismatch` instead. |
| `ribosomal_slippage` | array of object (integer values) or null | no | Programmed ribosomal frameshifts in the CDS (RefSeq `exception=ribosomal slippage`, eg PEG10, OAZ1). Each is `{"cds_position": N, "shift": S}`: N is the 1-based position in the CDS (as in c. numbering), S is `-1` (base N is read twice) or `1` (base N is skipped). Translating the CDS needs these applied, so its length is then not a multiple of 3. Does not affect c. to g. mapping. |
| `exceptions` | array of string or null | no | RefSeq CDS `exception` values, verbatim (eg `'ribosomal slippage'`, `'alternative start codon'`, `'unclassified translation discrepancy'`), except `'annotated by transcript or proteomic data'`, which is in `GenomeBuild.genome_mismatch`. Kept so types cdot doesn't interpret are still visible. |

## GenomeBuild

A transcript's coordinates on one genome build (e.g. `GRCh38`). `contig`, `strand`, `exons` and
`cds_start`/`cds_end` are the primary alignment, any others are in `alt_alignments`.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `contig` | string | yes | Chromosome/contig accession, e.g. `'NC_000007.14'`. A chromosome (`NC_`) when the transcript is on one, chrX for a pseudoautosomal transcript. |
| `strand` | string | yes | `'+'` or `'-'`. |
| `exons` | array of [Exon](#exon) | yes |  |
| `url` | string or null | no | Source annotation file the transcript was extracted from. |
| `aligned_by` | string or null | no | Set when cdot made the primary alignment itself, because no source places this transcript version on a chromosome of the build: the aligner and its version, e.g. `'splign 2.1.0'`. `url` is then the file of these alignments. Data schema >= 0.2.41. |
| `cds_start` | integer or null | no | 0-based genomic CDS start on the contig (coding transcripts only). |
| `cds_end` | integer or null | no | 0-based genomic CDS end on the contig (coding transcripts only). |
| `start` | integer or null | no | 0-based genomic start of the transcript on the contig. Data schema >= 0.2.37, `get_span()` works it out from the exons when absent. |
| `stop` | integer or null | no | 0-based genomic end of the transcript on the contig (exclusive). Data schema >= 0.2.37, as `start`. |
| `tag` | string or null | no | Comma-separated tags (e.g. `'MANE_Select,Ensembl_canonical'`), verbatim from the source GTF/GFF. Spelling differs by consortium: RefSeq uses spaces (`'MANE Select'`, `'RefSeq Select'`) while Ensembl uses underscores (`'MANE_Select'`, `'Ensembl_canonical'`), so a raw-JSON consumer must handle both. To rank/compare tags across sources use `cdot.hgvs.gene_hgvs`, which normalises spelling before comparison. |
| `note` | string or null | no |  |
| `other_chroms` | array of string or null | no | Deprecated, use `alt_alignments`. Other contigs this transcript also aligns to (e.g. PAR/alt loci), the contigs of `alt_alignments` other than `contig`. Kept for older readers, and will be removed in the next breaking schema change. |
| `alt_alignments` | object (array of [AltAlignment](#altalignment) values) or null | no | The transcript's other alignments on this build: contig -> alignments on it, in genomic order. These are the chrY copy of a pseudoautosomal (PAR) transcript, alignments to alt loci (`NT_`) and fix/novel patches (`NW_`), and a second copy on a contig (including `contig`). Mostly RefSeq. Absent when there are none. Alignments on a RefSeqGene (`NG_`) are in the RefSeqGene file (`RefSeqGene.transcripts`), and `JSONDataProvider` adds them here, on the transcript's first build. Data schema >= 0.2.37. |
| `source` | string or array of string or null | no | Annotation source (GTF/GFF column 2, e.g. `'BestRefSeq'`); data schema >= 0.2.32. A single string in early 0.2.32 data, a list (e.g. `['BestRefSeq']`) from 0.2.33 on. |
| `ccds` | string or null | no | CCDS id, when present; data schema >= 0.2.33. |
| `transcript_support_level` | string or null | no | Ensembl transcript support level (TSL); data schema >= 0.2.33. |
| `genome_mismatch` | [GenomeMismatch](#genomemismatch) or null | no | Where the source says the transcript differs from this genome; data schema >= 0.2.35. A transcript sequence built from the genome (eg `FastaSeqFetcher`) won't match the real one. |
| `warnings` | object (any values) or null | no | Problems cdot hit converting this transcript from the source annotation on this build, keyed by warning type. Absent when there were none; data schema >= 0.2.35. Types: `'transl_except_unplaced'`: amino acids (eg `['Sec']`) the source gives a translation exception for, but that cdot couldn't place as a codon of the CDS (eg a CDS that starts out of frame), so `transl_except` is missing some or all of their codons. `'ribosomal_slippage_unplaced'`: `True` when the source says the CDS has a ribosomal frameshift, but cdot couldn't find or place it. `'codons_unplaced'`: which of `['start_codon', 'stop_codon']` couldn't be placed on the transcript, so the transcript has a CDS but is missing them. |

## AltAlignment

Another alignment of the transcript on a genome build (`GenomeBuild.alt_alignments`). Has the
alignment fields of `GenomeBuild`, the contig being its key in `alt_alignments`. Data schema >= 0.2.37.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `strand` | string | yes | `'+'` or `'-'`. |
| `exons` | array of [Exon](#exon) | yes |  |
| `cds_start` | integer or null | no | 0-based genomic CDS start on the contig (coding transcripts only). |
| `cds_end` | integer or null | no | 0-based genomic CDS end on the contig (coding transcripts only). |
| `start` | integer or null | no | 0-based genomic start of the alignment on the contig. |
| `stop` | integer or null | no | 0-based genomic end of the alignment on the contig (exclusive). |
| `aligned_by` | string or null | no | As `GenomeBuild.aligned_by`, for this alignment, eg the chrY copy of a PAR transcript cdot aligned. Data schema >= 0.2.41. |
| `genome_mismatch` | [GenomeMismatch](#genomemismatch) or null | no | As `GenomeBuild.genome_mismatch`, for this alignment, without `transl_except`. Data schema >= 0.2.41. |

## GenomeMismatch

Where the source says the transcript differs from this build's genome
(`GenomeBuild.genome_mismatch`). RefSeq only, Ensembl transcripts match the genome. For an alignment cdot
made (`GenomeBuild.aligned_by`) only `alignment` is set.
Data schema >= 0.2.35.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `transl_except` | object (array of integer values) or null | no | Codons RefSeq corrects because this genome differs from the transcript: amino acid -> codon numbers (1-based within the CDS). Needed to translate a transcript built from genome sequence, eg the GRCh37 reference has the ACTN3 R577X stop allele, so `NM_001104.4` has `{'Arg': [577]}` on GRCh37 only. |
| `exceptions` | array of string or null | no | RefSeq `exception` values on the exon/CDS rows, verbatim, eg `'annotated by transcript or proteomic data'`. |
| `transcript` | object (integer or number values) or null | no | How the RefSeq transcript differs from this genome, counted from the RefSeq `Note` ('The RefSeq transcript has 1 substitution, 1 non-frameshifting indel compared to this genomic sequence'): kind -> count, eg `{'substitutions': 1, 'non_frameshifting_indels': 1}`. Kinds are as RefSeq words them, in snake_case plural. `'pct_coverage'` is set when the note says the transcript only partly aligns. Data schema >= 0.2.36. |
| `protein` | object (integer or number values) or null | no | As `transcript`, for the protein ('The RefSeq protein has 1 substitution compared to this genomic sequence'), ie how the protein differs from a translation of the genome. Data schema >= 0.2.36. |
| `alignment` | object (integer or number values) or null | no | Statistics of the transcript's alignment to this genome (RefSeq `cDNA_match` rows, or worked out by cdot for its own alignments), only present when it isn't perfect: `num_mismatch` (substituted bases), `gap_count` (indels), `pct_identity_gap` and `pct_coverage`. Data schema >= 0.2.36. |

## Exon

A single exon alignment.

Serialised in JSON as a positional array, e.g.:

    [36552548, 36552986, 20, 2001, 2440, "M196 I1 M61 I1 M181"]

Coordinates: `alt_start`/`alt_end` are 0-based genomic coordinates on the
contig; `cds_start`/`cds_end` are 1-based transcript (cDNA) coordinates.
`exon_id` is the ordinal of the exon in stranded (transcript) order.

The original positional access (`exon[0]`, tuple unpacking) still works, so
this is a drop-in for the plain list it replaces.

Encoded as a JSON array (positional):

| # | Field | Type | Description |
|---|-------|------|-------------|
| 0 | `alt_start` | integer | 0-based genomic start of the exon on the contig. |
| 1 | `alt_end` | integer | 0-based genomic end of the exon on the contig (exclusive). |
| 2 | `exon_id` | integer | Exon ordinal in stranded (transcript) order, starting at 0. |
| 3 | `cds_start` | integer | 1-based transcript (cDNA) start coordinate of the exon. |
| 4 | `cds_end` | integer | 1-based transcript (cDNA) end coordinate of the exon. |
| 5 | `gap` | string or null | Alignment gap as a cdot 'gap' string (e.g. `'M196 I1 M61'`) or `None` if the exon aligns cleanly. |

## Gene

Gene-level metadata (present when the source provided gene info).

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `gene_symbol` | string or null | no |  |
| `aliases` | string or null | no | Comma separated other symbols for the gene, from NCBI gene (previous symbols and aliases together). |
| `previous_symbols` | array of string or null | no | Symbols HGNC previously approved for the gene (HGNC `prev_symbol`), eg `['LEPRE1']` for `P3H1`. Absent when there are none, or for genes without an HGNC ID. In merged files, data schema >= 0.2.39. |
| `biotype` | string or array of string or null | no |  |
| `description` | string or null | no |  |
| `hgnc` | string or null | no | HGNC ID without the `HGNC:` prefix, eg `'19316'`. In merged files (data schema >= 0.2.39) `gene_symbol` is the current HGNC symbol of this ID. |
| `map_location` | string or null | no |  |
| `summary` | string or null | no |  |
| `url` | string or null | no |  |
| `source` | array of string or null | no |  |
| `transcripts` | array of string or null | no | Transcript accessions belonging to this gene (when provided). |
| `genome_builds` | object (array of [GeneExtent](#geneextent) values) or null | no | Build name -> where the gene is on it: one entry per contig and strand its transcripts are on (eg chrX and chrY for a pseudoautosomal gene), sorted by contig. The union of all alignments (including `alt_alignments`) of the gene's transcripts in this file. Data schema >= 0.2.37. |

## GeneExtent

Where a gene is on one contig and strand (`Gene.genome_builds`). Data schema >= 0.2.37.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `contig` | string | yes |  |
| `strand` | string | yes | `'+'` or `'-'`. |
| `start` | integer | yes | 0-based genomic start, the lowest start of the gene's transcripts on this contig and strand. |
| `stop` | integer | yes | 0-based genomic end (exclusive), the highest end of the gene's transcripts on this contig and strand. |

## RefSeqGene

A RefSeqGene (`NG_`), a genomic reference sequence for a gene (`CdotData.refseqgene`), in the RefSeqGene
file (eg `cdot-0.2.39.refseqgene.json.gz`). Data schema >= 0.2.38.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `lrg` | string or null | no | The LRG with this sequence, eg `'LRG_1'` (LRG genomic coordinates are the same as the `NG_`'s). |
| `genome_builds` | object (array of [RefSeqGenePlacement](#refseqgeneplacement) values) or null | no | Build name -> where the `NG_` is on it (more than one on alt loci and patches). |
| `transcripts` | object (array of [AltAlignment](#altalignment) values) or null | no | Transcript accession -> its alignments on the `NG_`. These don't depend on the genome build. Data schema >= 0.2.39. |

## RefSeqGenePlacement

Where a RefSeqGene (`NG_`) is on a contig of one genome build (`RefSeqGene.genome_builds`). From the
NCBI refseqgene alignments. Data schema >= 0.2.38.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `contig` | string | yes |  |
| `start` | integer | yes | 0-based genomic start on the contig. |
| `stop` | integer | yes | 0-based genomic end on the contig (exclusive). |
| `strand` | string | yes | `'+'` or `'-'`, the strand of the contig the `NG_` is on. |
| `gap` | string or null | no | Alignment gap as a GFF3 Gap string along the contig, eg `'M455067 I1 M289445'` (`I` is `NG_` only bases, `D` contig only), `None` if it aligns without gaps. |

## Source-specific notes

* **Gene map keys.** The top-level `genes` map is keyed by gene ID (e.g. RefSeq `80167`),
  not by gene symbol. The human-readable symbol is stored in each record's `gene_symbol` field.
* **UTA-derived data.** When data is built from UTA (a `url` like
  `postgresql://uta.biocommons.org/uta_20210129`), the gene ID is not available - only the symbol.
  In that case a placeholder symbol is used as the `genes` map key.
* **Coordinate systems.** Genomic coordinates (`alt_start`/`alt_end`, build `cds_start`/`cds_end`,
  `start`/`stop`) are 0-based. Transcript (cDNA) coordinates inside each exon
  (`cds_start`/`cds_end`) are 1-based inclusive. The transcript-level `start_codon`/`stop_codon`
  are 0-based half-open (the UTA/biocommons `cds_start_i`/`cds_end_i` convention), so
  `seq[start_codon:stop_codon]` is the CDS.
* **Transcript coordinates can have holes.** A few RefSeq alignments leave a run of transcript
  bases unaligned, so the next exon's `cds_start` is not `cds_end + 1` of the previous exon. All
  transcript coordinates, exon and codon alike, are positions along the whole transcript, so they
  stay comparable across such a hole. See
  [Coordinates & exon alignments](coordinates_and_exons.md#holes-in-the-transcript-coordinates).
* **Tags are verbatim.** The build `tag` field is passed through unchanged from the source
  GTF/GFF, so MANE/canonical spelling differs by consortium: RefSeq uses spaces (`MANE Select`,
  `RefSeq Select`) while Ensembl uses underscores (`MANE_Select`, `Ensembl_canonical`). A consumer
  reading the raw JSON must handle both spellings. To rank or compare tags across sources, use
  `cdot.hgvs.gene_hgvs`, which normalises spelling (spaces to underscores) before comparison.
