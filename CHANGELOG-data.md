# cdot data changelog

Changes to the transcript data published as GitHub releases (`data_v<version>`), which is
versioned independently of the pip package. The version here is
[`JSON_SCHEMA_VERSION`](generate_transcript_data/json_schema_version.py); it is embedded in every
output filename and becomes the release tag. Clients check compatibility on major/minor only, so a
patch bump is always readable by an existing client.

For changes to the Python library itself see [CHANGELOG.md](CHANGELOG.md). For how a data release
is built and published see [docs/data_release_workflow.md](docs/data_release_workflow.md).

## [unreleased]

## [0.2.42] - 2026-12-22

### Added

- #51 - NCBI's RS_2026_11 historical alignments (GRCh38), alongside RS_2024_08

### Fixed

- #351 - splign no longer refuses a version as `ambiguous` when the newest other version of the accession is placed on the chromosome at the best alignment and not at the close ones (eg CYP21A2 `NM_000500.6`, KIR2DS4 `NM_012314.3`)
- #352 - RefSeq alignments with exon rows only, where the transcript has an indel against the genome that no `cDNA_match` places, are left out, so another source or cdot's splign alignment can place the version. Their exons were numbered end to end, so every exon after the indel was off (eg KIR2DS4 `NM_012314.3` on GRCh37). They are `Curated Genomic` placements that differ from the genome, and rows whose Note counts an indel

## [0.2.41] - 2026-12-15

### Added

- #333 - The data is released under CC0 1.0 (`LICENSE-data`)
- #319 - RefSeq versions no source places on a chromosome are aligned by cdot with splign (`aligned_by`, imperfect ones have `genome_mismatch.alignment`): 657 on GRCh38, 4,737 on GRCh37
- #325 - splign-aligned PAR versions have their chrY copy in `alt_alignments`: 6 on GRCh37, 2 on GRCh38
- #331 - `alt_alignments` have their own `genome_mismatch` (eg `alignment` stats), and `aligned_by` for one cdot made
- #323 - T2T-CHM13v2.0 RefSeq versions no source places are aligned by cdot with splign: 105,927
- #345 - RefSeq alignments from NCBI's archived `knownrefseq_alignments` files (59,505 on GRCh37, 9,531 on GRCh38), which replace cdot's splign alignments of those versions

### Changed

- #332 - UTA is no longer a RefSeq source. The versions only UTA had are aligned by cdot with splign

### Fixed

- #319 - The CDS of GRCh38 versions only on a patch or alt scaffold is NCBI's (eg `NM_014751.4`), not one from a partial alignment
- #322 - The CDS of 601 GRCh38 versions from NCBI's historical alignments is NCBI's (271 on chromosomes)
- #337 - RefSeq versions from the GRCh37 p5, 103, 104 and 105 GFFs and the GRCh38 106, 107 and 108 GFFs have NCBI's alignment, from the GFFs' `match` rows: the transcript coordinates of each exon, unaligned bases and gaps. They were numbered from the first exon without gaps, so `c.` positions after an unaligned base or an indel mapped to the wrong place (eg `NM_000075.2`, whose first base is unaligned)

## [0.2.40] - 2026-12-10

### Changed

- #312 - A release ships the newest 2 annotation releases of each consortium and genome build as single release files. This adds RefSeq GRCh37 `RS_2024_09`, RefSeq GRCh38 `RS_2025_08`, RefSeq T2T `RS_2025_08` and `RS_2026_11`, Ensembl T2T `2022_06` and `2022_07` and Ensembl GRCh37 `85`. Ensembl GRCh38 `112` to `114`, RefSeq GRCh38 `110` and RefSeq GRCh37 `105.20201022` are no longer shipped (earlier releases still have them). The merged and all-builds files are unchanged

### Fixed

- #303 - A transcript on the chromosome in an earlier source and only on a patch or alt locus (`NT_`/`NW_`) in a later one keeps the chromosome alignment as its primary one (eg `NM_207414.2`, which had lost it)

## [0.2.39] - 2026-12-03

### Added

- #266 - Merged RefSeq files mark transcripts NCBI has suppressed, eg `"suppressed": "permanently suppressed"`, from the RefSeq release catalog's removed-records files
- #268 - Gene `previous_symbols`, the symbols HGNC previously approved for the gene (eg `["LEPRE1"]` for `P3H1`), from the HGNC complete set. `aliases` (NCBI, previous symbols and aliases mixed) is unchanged
- #265 - Ensembl GRCh37 patch and haplotype transcripts, from the Ensembl 87 `chr_patch_hapl_scaff` GTF
- #274 - Older `NG_` versions (eg `NG_006669.1`) are placed, from every archived NCBI refseqgene alignments file for the build

### Changed

- #286 - RefSeqGene (`NG_`) alignments and the top level `refseqgene` moved out of the RefSeq files into an optional `cdot-<version>.refseqgene.json.gz`, one alignment per transcript and `NG_`

### Fixed

- #265 - Ensembl patch and haplotype alignments (`NT_`/`NW_`) had chromosome coordinates. They are now in the scaffold's own coordinates, on the scaffold's strand for scaffolds placed in reverse (eg `ENST00000383404.6` on `NT_167248.2` starts at 2,986,391, not 31,720,798). Alignments that run past the end of their scaffold are dropped
- #267 - Merged Ensembl files: transcripts and genes without an HGNC ID get it from their Ensembl gene ID (GENCODE, the source of the rest, has no HGNC IDs before v31, so Ensembl 81-96 and all GRCh37 Ensembl transcripts had none), and gene records have the current HGNC symbol (eg `ENSG00000141076.13` is `UTP4`, not `CIRH1A`). Gene records in merged RefSeq files also use the current HGNC symbol
- #273 - Transcripts are aligned to an `NG_` when an exon with its own gap crosses a gap in the `NG_`'s placement
- #278 - `NG_` alignments no longer have adjacent gaps that cancel out, and use the build with the fewest gaps where the transcript coordinates are the same
- #280 - `NG_` alignments with an insertion and deletion a few bases apart in a repeat, where the transcript and `NG_` bases are the same, are a match
- #291 - Patch and alt locus (`NW_`/`NT_`) alignments were lost when a later source had the transcript without them, and were missing from UTA transcripts. UTA pseudoautosomal transcripts are now included
- #293 - Where builds give different `NG_` alignments for a transcript, the RefSeqGene file has the one covering the most of the transcript, rather than GRCh37's (eg `NM_012309.4` on `NG_042866.1`)

## [0.2.38] - 2026-12-01

### Added

- #260 - RefSeq transcript `description`, the GFF `product` (eg `actinin alpha 3, transcript variant 1, coding`)
- #259 - RefSeq transcript `lrg`/`lrg_protein` (eg `NM_000088.3` is `LRG_1t1`/`LRG_1p1`), from NCBI `LRG_RefSeqGene`
- #259 - RefSeq transcript alignments on RefSeqGenes (`NG_`) in `alt_alignments`, GRCh37 and GRCh38
- #259 - Top level `refseqgene`: each `NG_`'s LRG and where it is on GRCh37/GRCh38

## [0.2.37] - 2026-11-30

### Added

- RefSeq RS_2026_11 (GRCh38 and T2T-CHM13v2.0)
- #145 - Fake transcripts for the 22 mitochondrial tRNA and 2 rRNA genes in RefSeq (`fake-rna-TRNF`, `fake-rna-RNR1` etc, from the GFF `tRNA`/`rRNA` rows), so all 37 MT genes have a RefSeq transcript as they do in Ensembl, not just the 13 coding ones. They are non-coding: `biotype` has `tRNA` or `rRNA`, and there is no `protein`, `start_codon`/`stop_codon` or `cds_start`/`cds_end`. Like the coding fakes, the IDs have no version
- #145 - `"fake": true` on the RefSeq mitochondrial fake transcripts (the 13 existing `fake-rna-ND1` etc and the 24 new ones), at the top level of the transcript next to `id`. These have coordinates but no transcript sequence record, so consumers should refuse to write `c.`/`n.` HGVS against them and use `NC_012920.1:m.` instead. Real transcripts omit the field, so consumers no longer need to match on the `fake-rna-` prefix
- #251 - `alt_alignments` per genome build, the transcript's other alignments (contig -> list of `strand`, `exons`, `cds_start`, `cds_end`): the chrY copy of PAR transcripts, RefSeq alt loci and patches (`NT_`/`NW_`, which were dropped) and a second copy on the same contig. The primary alignment stays where it was (chrX for PAR)
- #251 - RefSeq transcripts that are only on alt loci or patches (`NT_`/`NW_`)
- #246 - Transcript `start`/`stop` per genome build and on each `alt_alignments` entry
- #246 - Gene `genome_builds`: the gene's extent per build, one `{contig, strand, start, stop}` per contig and strand its transcripts are on
- #255 - Ensembl GRCh38 transcripts on patch and haplotype contigs (`CHR_HSCHR...`, from Ensembl 81), about 17,500 transcripts on RefSeq `NT_`/`NW_` contigs

### Changed

- #251 - `other_chroms` is deprecated, use `alt_alignments`. It will be removed in the next breaking schema change

### Fixed

- #251 - A transcript twice on one contig (eg CAPN8 `NM_001143962.1`, in older RefSeq) mixed the two loci, giving the wrong `cds_end` and an unplaced start codon
- #251 - `other_chroms` has contig accessions (eg `NC_000024.9`) rather than chromosome names (`Y`) in Ensembl GRCh37
- #153 - Ensembl transcript `biotype` now has the transcript's own biotype (GTF `transcript_biotype`, or `transcript_type`) rather than its gene's. Eg SCAF4 `ENST00000467731.1` was `["ncRNA", "protein_coding"]` and is now `["ncRNA", "retained_intron"]`, and SOD1 `ENST00000989286.1` is now `["mRNA", "nonsense_mediated_decay"]`. Gene `biotype` still has the gene biotype, and as before also collects the biotypes of its transcripts, so a `protein_coding` gene can now also list eg `retained_intron`. This matches RefSeq, where transcript `biotype` was already the transcript's own type
- #255 - Ensembl transcripts on scaffolds named by GenBank accession (eg `KI270706.1`) have RefSeq contigs (`NT_187361.1`)
- #255 - UCSC contig names (eg `chrY`, `chr1_KI270706v1_random`) in a GTF are converted to RefSeq accessions

## [0.2.36] - 2026-10-06

### Added

- #115 - More in the per build `genome_mismatch`, for RefSeq transcripts that differ from that build's genome. `transcript` and `protein` count the differences RefSeq lists in its `Note` (eg 'The RefSeq transcript has 1 substitution, 1 non-frameshifting indel compared to this genomic sequence' is `{"substitutions": 1, "non_frameshifting_indels": 1}`). `alignment` has the `cDNA_match` statistics `num_mismatch`, `gap_count`, `pct_identity_gap` and `pct_coverage`, and is only present when the alignment isn't perfect

### Fixed

- #138 - `start_codon`/`stop_codon` of RefSeq transcripts with a deletion (`D`) in the alignment `Gap`. The generator didn't count the genome bases of a `D`, so codons after one, or ending right before one, were misplaced or left unplaced. In GRCh38 this changes 28 historical records: 9 had a wrong value and 19 had a `codons_unplaced` warning. Eg `NM_005561.2` had `start_codon` 187, where GenBank CDS 191..1441 gives 190. 3 `transl_except` codons are now placed too (eg `NM_013326.1`). In T2T-CHM13v2.0, 2 more stop codons are placed
- #134 - Ensembl gene `source` now includes the source from the GTF `gene` row (eg `ensembl_havana` alongside `havana`). The generator read the gene version from the wrong attribute on gene rows, so they went into a separate unversioned gene entry that was dropped when releases were merged, losing that value
- #131 - Ensembl coding transcripts on the mitochondrial genome (`NC_012920.1`, eg MT-ND1 `ENST00000361390.2`) now have `translation` with `transl_table` `2`, as RefSeq ones already did. Ensembl GTFs don't name the genetic code, so these had no `translation` and consumers used the standard code

## [0.2.35] - 2026-09-27

### Added

- #131 - `translation` per transcript, how to translate the CDS where the standard genetic code isn't enough. The same on every genome build, and absent when the source has nothing to add. Keys:
  - `transl_table`: the RefSeq genetic code, eg `2` for mitochondrial transcripts
  - `transl_except`: amino acid to codon numbers in the CDS (1-based, ie protein positions), eg `{"Sec": [48]}` for SELENOM. Selenocysteine (`Sec`) comes from RefSeq `transl_except` and Ensembl GTF `Selenocysteine` rows, so a consumer can read UGA as selenocysteine at these codons only. Also stop codons completed by the poly(A) tail (`TERM`), stop codon readthrough (`Other`) and non-AUG starts (codon 1)
  - `ribosomal_slippage` (#76): programmed ribosomal frameshifts (RefSeq `exception=ribosomal slippage`, eg PEG10, OAZ1-3), as `{"cds_position": N, "shift": S}` with N the 1-based CDS position (c. numbering) and S `-1` (base read twice) or `1` (base skipped), eg `[{"cds_position": 205, "shift": 1}]` for OAZ1 `NM_004152.3`. This is why these coding transcripts have a CDS length that isn't a multiple of 3. RefSeq only, Ensembl doesn't annotate the frameshift
  - `exceptions`: the RefSeq CDS `exception` values verbatim, eg `ribosomal slippage`, `alternative start codon`
- #131 - `genome_mismatch` per genome build, where RefSeq says the transcript differs from that build's genome (start of #115). `transl_except` holds the codons RefSeq corrects because the genome differs, eg ACTN3 `NM_001104.4` has `{"Arg": [577]}` on GRCh37 only, as the GRCh37 reference has the R577X stop allele. `exceptions` holds the RefSeq `exception` values, eg `annotated by transcript or proteomic data`. These depend on the build, which is why they aren't in `translation`
- #131 - `warnings` per genome build, for problems cdot hit converting the transcript from the source annotation, keyed by warning type, absent when there were none. `transl_except_unplaced` lists amino acids with a translation exception cdot couldn't place as a codon of the CDS (eg SELENOH `ENST00000528798.1`, whose CDS starts out of frame), `ribosomal_slippage_unplaced` is set when a frameshift couldn't be placed, and `codons_unplaced` lists which of `start_codon`/`stop_codon` couldn't be placed on the transcript

## [0.2.34] - 2026-08-13

### Added

- #51 - RefSeq GRCh38 data now includes NCBI's historical transcript alignments (`RefSeq_historical_alignments`, RS_2024_08 set): alignments of replaced and suppressed NM_/NR_ versions, many of which never appeared in any annotation release cdot ingests. They are merged at the lowest priority above UTA, so a transcript version from any official annotation release is unchanged. Note some historical alignments are partial: a few transcript bases at the ends (eg an unaligned poly-A tail) or occasionally the first bases do not align to the genome, and the stored exon cDNA coordinates reflect that, so positions in an unaligned region cannot be projected

### Fixed

- #123 - `start_codon`/`stop_codon` are now positions along the whole transcript, so they agree with the exon `cds_start`/`cds_end`. A few RefSeq alignments leave a run of transcript bases unaligned between two exons (58 multi-exon GRCh38 records, eg `NM_033517.1`), and the generator collapsed those out of the codon positions but not out of the exon coordinates, so the CDS was reported short and its last codons were rejected as outside CDS bounds. Also corrects the documented convention: the codon fields are 0-based half-open (the biocommons `cds_start_i`/`cds_end_i` they are passed through as), not 1-based
- #95 - The genomic `cds_start`/`cds_end` of UTA-sourced minus-strand transcripts were both 1 too high (a 0-based/1-based conversion error in the UTA import; plus-strand transcripts were unaffected). These fields are only used by the PyHGVS integration, so biocommons HGVS resolution was never affected. The UTA import also no longer requires the SACGF PyHGVS fork: when the pipeline ran with standard pyhgvs installed instead, every coding UTA transcript failed conversion and was silently skipped, which is why release 0.2.33 has only 3,954 UTA-sourced GRCh37 records (all non-coding) against 46,659 in 0.2.28. Coding UTA transcripts are restored here, and the pipeline's UTA fetch now fails loudly instead of keeping a truncated download

## [0.2.33] - 2026-06-26

### Added

- Store `ccds` and `transcript_support_level`

## [0.2.32] - 2025-10-08

### Added

- `source` (GTF column #2) added to the genome build data

## [0.2.31] - 2025-08-18

### Added

- `metadata` added (generation method and source urls)

## [0.2.30] - 2025-07-29

### Added

- Ensembl GRCh37 has canonical transcripts added from outside the GTFs

## [0.2.29] - 2025-07-18

### Added

- Ensembl now has HGNC added from outside the GTFs

<!-- Data releases before 0.2.29 were not separately recorded; see the git history of
     generate_transcript_data/ for those. -->

[unreleased]: https://github.com/SACGF/cdot/compare/data_v0.2.42...HEAD
[0.2.42]: https://github.com/SACGF/cdot/compare/data_v0.2.41...data_v0.2.42
[0.2.41]: https://github.com/SACGF/cdot/compare/data_v0.2.40...data_v0.2.41
[0.2.40]: https://github.com/SACGF/cdot/compare/data_v0.2.39...data_v0.2.40
[0.2.39]: https://github.com/SACGF/cdot/compare/data_v0.2.38...data_v0.2.39
[0.2.38]: https://github.com/SACGF/cdot/compare/data_v0.2.37...data_v0.2.38
[0.2.37]: https://github.com/SACGF/cdot/compare/data_v0.2.36...data_v0.2.37
[0.2.36]: https://github.com/SACGF/cdot/compare/data_v0.2.35...data_v0.2.36
[0.2.35]: https://github.com/SACGF/cdot/compare/data_v0.2.34...data_v0.2.35
[0.2.34]: https://github.com/SACGF/cdot/compare/data_v0.2.33...data_v0.2.34
[0.2.33]: https://github.com/SACGF/cdot/compare/data_v0.2.32...data_v0.2.33
[0.2.32]: https://github.com/SACGF/cdot/compare/data_v0.2.31...data_v0.2.32
[0.2.31]: https://github.com/SACGF/cdot/compare/data_v0.2.30...data_v0.2.31
[0.2.30]: https://github.com/SACGF/cdot/compare/data_v0.2.29...data_v0.2.30
[0.2.29]: https://github.com/SACGF/cdot/releases/tag/data_v0.2.29
