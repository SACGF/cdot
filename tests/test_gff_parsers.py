
import argparse
import gzip
import json
import os
import tempfile
from inspect import getsourcefile
import unittest
from generate_transcript_data.cdot_json import add_gencode_hgnc, combine_builds, write_cdot_json
from generate_transcript_data.annotation_consortium import RefSeq, detect_annotation_consortium
from generate_transcript_data.gff_parser import GTFParser, GFF3Parser, read_genbank_cds
from generate_transcript_data.transcript_builder import TranscriptBuilder, AlignmentFeatures
from generate_transcript_data.transcript_coordinates import get_transcript_range_start, get_transcript_range_end, \
    transcript_position_to_genomic


class Test(unittest.TestCase):
    this_file_dir = os.path.dirname(os.path.abspath(getsourcefile(lambda: 0)))
    test_data_dir = os.path.join(this_file_dir, "test_data")
    ENSEMBL_104_GTF_FILENAME = os.path.join(test_data_dir, "ensembl_test.GRCh38.104.gtf")
    ENSEMBL_111_GTF_FILENAME = os.path.join(test_data_dir, "ensembl_test.GRCh38.111.gtf")
    # Older RefSeq, before Genbank => GenBank changed
    REFSEQ_GFF3_FILENAME_2021 = os.path.join(test_data_dir, "refseq_test.GRCh38.p13_genomic.109.20210514.gff")
    # Newer RefSeq, before Genbank => GenBank changed
    REFSEQ_GFF3_FILENAME_2023 = os.path.join(test_data_dir, "refseq_test.GRCh38.p14_genomic.RS_2023_03.gff")
    # Synthetic - alignment leaves a hole in the transcript coordinates (issue #123)
    REFSEQ_GFF3_FILENAME_COORDINATE_HOLE = os.path.join(test_data_dir,
                                                        "refseq_test.transcript_coordinate_hole.gff")
    # NCBI historical alignments (issue #51) - annotation + alignments files concatenated (annotation first).
    # Contains ACADM NM_000016.2/.3, gapped NM_000028.1 and NM_000066.1, partial-start NM_002521.1,
    # plus an alignment-only NM_001005277.1 (annotation deliberately omitted) to exercise skip_missing_parents
    REFSEQ_GFF3_FILENAME_HISTORICAL = os.path.join(test_data_dir, "refseq_test.historical_RS_2024_08.gff")
    # NCBI historical: MTSS1 NM_014751.4 aligns from transcript base 993, so its CDS rows start there, and
    # SGSH NM_000199.1 has no CDS rows. The GenBank records give their CDS (issue #322)
    REFSEQ_GFF3_FILENAME_HISTORICAL_PARTIAL_CDS = os.path.join(test_data_dir,
                                                               "refseq_test.historical_RS_2024_08.partial_cds.gff")
    GENBANK_HISTORICAL_PARTIAL_CDS = os.path.join(test_data_dir, "refseq_test.historical_RS_2024_08.partial_cds.gbff")
    REFSEQ_GFF3_FILENAME_GRCH37_MT = os.path.join(test_data_dir, "refseq_grch37_mt.gff")
    REFSEQ_GFF3_FILENAME_GRCH38_MT = os.path.join(test_data_dir, "refseq_grch38.p14_mt.gff")
    REFSEQ_GFF3_FILENAME_GRCH37_103_MT = os.path.join(test_data_dir, "refseq_grch37_103_mt.gff")
    # SELENOM (- strand, selenocysteine codon in exon 2) from RefSeq 110 and Ensembl 108
    REFSEQ_GFF3_FILENAME_SELENOPROTEIN = os.path.join(test_data_dir, "refseq_test.selenoprotein.gff")
    ENSEMBL_108_GTF_FILENAME_SELENOPROTEIN = os.path.join(test_data_dir,
                                                          "ensembl_test.GRCh38.108.selenoprotein.gtf")
    # GPX4 (+ strand) and SELENOP (- strand, 10 selenocysteines) from RefSeq RS_2024_08
    REFSEQ_GFF3_FILENAME_SELENOPROTEIN_RS_2024_08 = os.path.join(test_data_dir,
                                                                 "refseq_test.RS_2024_08.selenoprotein.gff")
    # GPX4 (+ strand) and SELENOH ENST00000528798 (cds_start_NF, CDS out of frame) from Ensembl 115
    ENSEMBL_115_GTF_FILENAME_SELENOPROTEIN = os.path.join(test_data_dir,
                                                          "ensembl_test.GRCh38.115.selenoprotein.gtf")
    # PEG10 (-1 frameshift), OAZ1 (+1) and OAZ2 (+1, - strand) from RefSeq RS_2025_08
    REFSEQ_GFF3_FILENAME_RIBOSOMAL_SLIPPAGE = os.path.join(test_data_dir,
                                                           "refseq_test.RS_2025_08.ribosomal_slippage.gff")
    # ACTN3: the GRCh37 reference has the R577X stop allele, which RefSeq corrects on GRCh37 only
    REFSEQ_GFF3_FILENAME_GRCH37_ACTN3 = os.path.join(test_data_dir, "refseq_test.GRCh37.105.20220307.ACTN3.gff")
    REFSEQ_GFF3_FILENAME_GRCH38_ACTN3 = os.path.join(test_data_dir, "refseq_test.RS_2025_08.ACTN3.gff")
    UCSC_GTF_FILENAME = os.path.join(test_data_dir, "hg19_chrY_300kb_genes.gtf")
    # Synthetic: PAR gene on X and Y, CDS starting before the first exon, gene on an NT_ scaffold
    REFSEQ_GFF3_FILENAME_PAR = os.path.join(test_data_dir, "refseq_test.par_and_unplaced_codon.gff")
    # Synthetic: Ensembl GRCh37 GTF with a PAR gene repeated on Y under the same IDs
    ENSEMBL_87_GTF_FILENAME_PAR = os.path.join(test_data_dir, "ensembl_test.GRCh37.87.par.gtf")
    # Ensembl GFF3 (chrMT up to the first CDS). CDS rows have the protein version from release 114
    ENSEMBL_115_GFF3_FILENAME = os.path.join(test_data_dir, "ensembl_test.GRCh38.115.MT.gff3")
    # MT-ND1 (stop codon completed by the poly(A) tail), MT-TI (tRNA), MT-ATP8 and MT-ND6 (- strand)
    ENSEMBL_115_GTF_FILENAME_MT = os.path.join(test_data_dir, "ensembl_test.GRCh38.115.MT.gtf")
    FAKE_URL = "http://fake.url"

    # RefSeq has no transcript accessions on MT so cdot makes fake ones for all 37 genes (issues #72, #145)
    FAKE_MT_TRANSCRIPTS = [
        "fake-rna-ATP6", "fake-rna-ATP8", "fake-rna-COX1", "fake-rna-COX2", "fake-rna-COX3", "fake-rna-CYTB",
        "fake-rna-ND1", "fake-rna-ND2", "fake-rna-ND3", "fake-rna-ND4", "fake-rna-ND4L", "fake-rna-ND5", "fake-rna-ND6"
    ]
    FAKE_MT_RRNA_TRANSCRIPTS = ["fake-rna-RNR1", "fake-rna-RNR2"]
    FAKE_MT_TRNA_TRANSCRIPTS = [
        "fake-rna-TRNA", "fake-rna-TRNC", "fake-rna-TRND", "fake-rna-TRNE", "fake-rna-TRNF", "fake-rna-TRNG",
        "fake-rna-TRNH", "fake-rna-TRNI", "fake-rna-TRNK", "fake-rna-TRNL1", "fake-rna-TRNL2", "fake-rna-TRNM",
        "fake-rna-TRNN", "fake-rna-TRNP", "fake-rna-TRNQ", "fake-rna-TRNR", "fake-rna-TRNS1", "fake-rna-TRNS2",
        "fake-rna-TRNT", "fake-rna-TRNV", "fake-rna-TRNW", "fake-rna-TRNY",
    ]

    def _test_exon_length(self, transcripts, genome_build, transcript_id, expected_length):
        transcript = transcripts[transcript_id]
        exons = transcript["genome_builds"][genome_build]["exons"]
        length = sum([exon[1] - exon[0] for exon in exons])
        self.assertEqual(expected_length, length, "%s exons sum" % transcript_id)

    def test_ucsc_gtf(self):
        genome_build = "GRCh37"
        parser = GTFParser(self.UCSC_GTF_FILENAME, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        self._test_exon_length(transcripts, genome_build, "NM_013239", 2426)

    def test_ensembl_gtf(self):
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_104_GTF_FILENAME, genome_build, self.FAKE_URL)
        genes, transcripts = parser.get_genes_and_transcripts()
        self._test_exon_length(transcripts, genome_build, "ENST00000357654.9", 7088)

        # Ensure that geneID was inserted with a version
        expected_gene_version = "ENSG00000012048.23"

        transcript = transcripts["ENST00000357654.9"]
        transcript_gene_version = transcript["gene_version"]
        self.assertEqual(expected_gene_version, transcript_gene_version, "Transcript gene has version")

        self.assertTrue(expected_gene_version in genes, f"{expected_gene_version=} in genes")

        protein = transcript.get("protein")
        self.assertEqual(protein, "ENSP00000350283.3")

    def test_ensembl_gff3(self):
        """ Ensembl GFF3 CDS rows have the protein version in 'version' from release 114
            @see https://github.com/SACGF/cdot/issues/135 """
        parser = GFF3Parser(self.ENSEMBL_115_GFF3_FILENAME, "GRCh38", self.FAKE_URL)
        genes, transcripts = parser.get_genes_and_transcripts()
        self.assertEqual(transcripts["ENST00000361390.2"].get("protein"), "ENSP00000354687.2")
        # Gene version is read off ncRNA_gene rows too, not just 'gene'
        self.assertEqual(transcripts["ENST00000387365.1"]["gene_version"], "ENSG00000210100.1")
        self.assertIn("ENSG00000210100.1", genes)

    def test_ensembl_gff3_before_114_not_supported(self):
        """ Ensembl GFF3 CDS rows before release 114 have protein_id but no version.
            The error must say so rather than just 'missing version' @see https://github.com/SACGF/cdot/issues/101 """
        with open(self.ENSEMBL_115_GFF3_FILENAME) as f:
            gff3 = f.read().replace("protein_id=ENSP00000354687;version=2", "protein_id=ENSP00000354687")
        with tempfile.NamedTemporaryFile("w", suffix=".gff3") as f:
            f.write(gff3)
            f.flush()
            parser = GFF3Parser(f.name, "GRCh38", self.FAKE_URL)
            with self.assertRaisesRegex(ValueError, "Ensembl GFF3 files before release 114"):
                parser.get_genes_and_transcripts()

    def test_refseq_gff3_2021(self):
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_2021, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        self._test_exon_length(transcripts, genome_build, "NM_007294.4", 7088)

        transcript = transcripts["NM_015120.4"]
        protein = transcript.get("protein")
        self.assertEqual(protein, "NP_055935.4")

    def test_refseq_gff3_2023(self):
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_2023, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        self._test_exon_length(transcripts, genome_build, "NM_007294.4", 7088)

        transcript = transcripts["NM_015120.4"]
        protein = transcript.get("protein")
        self.assertEqual(protein, "NP_055935.4")

    def test_refseq_gff3_historical(self):
        """ NCBI historical transcript alignments, issue #51 """
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_HISTORICAL, genome_build, self.FAKE_URL,
                            skip_missing_parents=True)
        _, transcripts = parser.get_genes_and_transcripts()

        # The alignment-only transcript is skipped, everything else is kept
        self.assertEqual(sorted(transcripts),
                         ["NM_000016.2", "NM_000016.3", "NM_000028.1", "NM_000066.1", "NM_002521.1"])
        self.assertEqual(parser.skipped_features_no_parents["cDNA_match"], 1)

        # Two historical versions of the same transcript, each with its own alignment
        # (in 2023 a data-generation bug meant every exon appeared twice - guard against that)
        self._test_exon_length(transcripts, genome_build, "NM_000016.2", 2192)
        self._test_exon_length(transcripts, genome_build, "NM_000016.3", 2423)
        for accession in ["NM_000016.2", "NM_000016.3"]:
            exons = transcripts[accession]["genome_builds"][genome_build]["exons"]
            exon_coords = [(e[0], e[1]) for e in exons]
            self.assertEqual(len(exon_coords), len(set(exon_coords)), f"{accession} has duplicated exons")

        # Alignment gaps come through from the cDNA_match Gap attribute
        agl = transcripts["NM_000028.1"]["genome_builds"][genome_build]
        gaps = [e[5] for e in agl["exons"] if e[5]]
        self.assertEqual(gaps, ["M148 D1 M35 D2 M371 I2 M1135 D1 M794"])

        # CDS from the annotation file combined with alignment coordinates
        acadm = transcripts["NM_000016.3"]
        self.assertEqual(acadm["gene_name"], "ACADM")
        self.assertEqual(acadm["start_codon"], 430)
        self.assertEqual(acadm["stop_codon"], 1696)

        # Partial alignment: the transcript's first base doesn't align, cDNA coordinates start at 2
        nppb = transcripts["NM_002521.1"]["genome_builds"][genome_build]
        last_exon = nppb["exons"][-1]  # - strand, so first transcript exon is last in genomic order
        self.assertEqual(last_exon[3], 2, "NM_002521.1 alignment starts at base 2 of the transcript")

        # Without skip_missing_parents the alignment-only transcript is an error
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_HISTORICAL, genome_build, self.FAKE_URL)
        with self.assertRaises(ValueError):
            parser.get_genes_and_transcripts()

    def test_refseq_gff3_historical_genbank_cds(self):
        """ Codons from the GenBank CDS rather than the CDS rows clipped to the alignment, issue #322 """
        # The pseudo CDS of NM_001012240.1 has no protein_id
        self.assertEqual(read_genbank_cds(self.GENBANK_HISTORICAL_PARTIAL_CDS),
                         {"NM_014751.4": (534, 2802, "NP_055566.3"),
                          "NM_000199.1": (12, 1521, "NP_000190.1"),
                          "NM_001012240.1": (421, 778, "NP_001012240.1")})

        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_HISTORICAL_PARTIAL_CDS, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        self.assertEqual(transcripts["NM_014751.4"]["start_codon"], 992)
        self.assertNotIn("start_codon", transcripts["NM_000199.1"])

        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_HISTORICAL_PARTIAL_CDS, genome_build, self.FAKE_URL,
                            genbank_cds=self.GENBANK_HISTORICAL_PARTIAL_CDS)
        _, transcripts = parser.get_genes_and_transcripts()
        mtss1 = transcripts["NM_014751.4"]
        self.assertEqual((mtss1["start_codon"], mtss1["stop_codon"]), (534, 2802))
        # Genomic CDS stays within the alignment
        build_data = mtss1["genome_builds"][genome_build]
        self.assertEqual((build_data["cds_start"], build_data["cds_end"]), (87941, 103488))
        sgsh = transcripts["NM_000199.1"]
        self.assertEqual((sgsh["start_codon"], sgsh["stop_codon"], sgsh["protein"]), (12, 1521, "NP_000190.1"))
        self.assertNotIn("ncRNA", sgsh["biotype"])

    def test_exons_in_genomic_order(self):
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_104_GTF_FILENAME, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["ENST00000357654.9"]
        exons = transcript["genome_builds"][genome_build]["exons"]
        first_exon = exons[0]
        last_exon = exons[-1]
        self.assertGreater(last_exon[0], first_exon[0])

        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_2021, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["NM_007294.4"]
        self.assertEqual(transcript.get("hgnc"), "1100", f"{transcript} has HGNC:1100")
        exons = transcript["genome_builds"][genome_build]["exons"]
        first_exon = exons[0]
        last_exon = exons[-1]
        self.assertGreater(last_exon[0], first_exon[0])

        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_2023, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["NM_007294.4"]
        self.assertEqual(transcript.get("hgnc"), "1100", f"{transcript} has HGNC:1100")
        exons = transcript["genome_builds"][genome_build]["exons"]
        first_exon = exons[0]
        last_exon = exons[-1]
        self.assertGreater(last_exon[0], first_exon[0])

    def test_ensembl_gtf_tags(self):
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_111_GTF_FILENAME, genome_build, self.FAKE_URL)
        genes, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["ENST00000641515.2"]
        tag = transcript["genome_builds"][genome_build].get("tag")
        self.assertIn("MANE_Select", tag)

    def test_chrom_contig_conversion(self):
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_111_GTF_FILENAME, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["ENST00000641515.2"]
        contig = transcript["genome_builds"][genome_build].get("contig")
        self.assertEqual(contig, "NC_000001.11")

    def test_ncrna_gene(self):
        """ We were incorrectly missing ncRNA gene info @see https://github.com/SACGF/cdot/issues/72 """
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_111_GTF_FILENAME, genome_build, self.FAKE_URL)
        genes, transcripts = parser.get_genes_and_transcripts()
        gene = genes["ENSG00000210156.1"]
        gene_symbol = gene["gene_symbol"]
        self.assertEqual(gene_symbol, "MT-TK")

    def _test_mito(self, filename, genome_build):
        parser = GFF3Parser(filename, genome_build, self.FAKE_URL)
        genes, transcripts = parser.get_genes_and_transcripts()

        all_fakes = self.FAKE_MT_TRANSCRIPTS + self.FAKE_MT_RRNA_TRANSCRIPTS + self.FAKE_MT_TRNA_TRANSCRIPTS
        self.assertEqual(sorted(transcripts), sorted(all_fakes))  # All 37 MT genes, nothing else
        for transcript_accession in all_fakes:
            transcript = transcripts[transcript_accession]
            self.assertIs(transcript["fake"], True, transcript_accession)
            self.assertEqual(transcript["genome_builds"][genome_build]["contig"], "NC_012920.1")

        transcript = transcripts["fake-rna-ATP6"]
        exons = transcript["genome_builds"][genome_build]["exons"]
        first_exon = exons[0]
        self.assertEqual(first_exon[0], 8526)
        self.assertEqual(first_exon[1], 9207)

        # tRNA/rRNA: coordinates from the tRNA/rRNA + exon rows, not coding (issue #145)
        for transcript_accession, biotype in [("fake-rna-TRNF", "tRNA"), ("fake-rna-RNR1", "rRNA")]:
            transcript = transcripts[transcript_accession]
            self.assertEqual(transcript["biotype"], {"ncRNA", biotype})
            for key in ["protein", "start_codon", "stop_codon", "translation"]:
                self.assertNotIn(key, transcript, transcript_accession)
            self.assertNotIn("cds_start", transcript["genome_builds"][genome_build], transcript_accession)
        trnf_exons = transcripts["fake-rna-TRNF"]["genome_builds"][genome_build]["exons"]
        self.assertEqual(trnf_exons, [(576, 647, 0, 1, 71, None)])  # GFF tRNA 577..647
        rnr1_exons = transcripts["fake-rna-RNR1"]["genome_builds"][genome_build]["exons"]
        self.assertEqual(rnr1_exons, [(647, 1601, 0, 1, 954, None)])  # GFF rRNA 648..1601
        self.assertEqual(transcripts["fake-rna-TRNF"]["gene_version"], "4558")
        self.assertEqual(genes["4558"]["gene_symbol"], "TRNF")
        return transcripts

    def test_real_transcripts_not_fake(self):
        """ Only the RefSeq mito fakes get "fake", real transcripts omit it (issue #145) """
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_GRCH38_ACTN3, "GRCh38", self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        self.assertTrue(transcripts)
        for transcript_accession, transcript in transcripts.items():
            self.assertNotIn("fake", transcript, transcript_accession)

    def test_refseq_description(self):
        """ RefSeq transcript description from the GFF product, URL-decoded (#260) """
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_GRCH37_ACTN3, "GRCh37", self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        self.assertEqual(transcripts["NM_001104.4"]["description"], "actinin alpha 3, transcript variant 1, coding")

    def test_mito_mrna(self):
        """ Need to make fake MT transcripts for RefSeq @see https://github.com/SACGF/cdot/issues/72 """
        transcripts = self._test_mito(self.REFSEQ_GFF3_FILENAME_GRCH38_MT, "GRCh38")
        self.assertEqual(transcripts["fake-rna-ATP6"]["protein"], "YP_003024031.1")

    def test_mito_no_mrna(self):
        """ Need to make fake MT transcripts for RefSeq @see https://github.com/SACGF/cdot/issues/72 """
        self._test_mito(self.REFSEQ_GFF3_FILENAME_GRCH37_MT, "GRCh37")

    def test_mito_numbered_ids(self):
        """ Older RefSeq GFFs (GRCh37 103) have numbered MT IDs and tRNA rows with no Parent: no fakes """
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_GRCH37_103_MT, "GRCh37", self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        self.assertEqual(transcripts, {})

    def test_mito_transl_except_and_transl_table(self):
        """ RefSeq MT CDS rows carry transl_table=2, and transl_except=(...,aa:TERM) where the stop
            codon is completed by the poly(A) tail """
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_GRCH38_MT, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        for transcript_accession in self.FAKE_MT_TRANSCRIPTS:
            self.assertEqual(transcripts[transcript_accession]["translation"]["transl_table"], 2, transcript_accession)

        # ND1: CDS of 956 bases, the last 2 bases (TA) of the stop codon are in the genome
        nd1 = transcripts["fake-rna-ND1"]
        self.assertEqual(nd1["stop_codon"] - nd1["start_codon"], 956)
        self.assertEqual(nd1["translation"]["transl_except"], {"TERM": [319]})
        # ATP8 has a complete stop codon
        self.assertNotIn("transl_except", transcripts["fake-rna-ATP8"]["translation"])

    def test_ensembl_gtf_mito_transl_table(self):
        """ Ensembl GTFs don't name the genetic code, so coding transcripts on MT get the vertebrate
            mitochondrial code, as RefSeq writes on its MT CDS rows """
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_115_GTF_FILENAME_MT, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        for transcript_accession in ["ENST00000361390.2", "ENST00000361851.1", "ENST00000361681.2"]:
            transcript = transcripts[transcript_accession]
            self.assertEqual(transcript["genome_builds"][genome_build]["contig"], "NC_012920.1")
            self.assertEqual(transcript["translation"], {"transl_table": 2}, transcript_accession)
        self.assertNotIn("translation", transcripts["ENST00000387365.1"])  # MT-TI, a tRNA

    def test_refseq_gff3_selenocysteine(self):
        """ RefSeq names the selenocysteine codon in transl_except on every CDS row """
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_SELENOPROTEIN, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["NM_080430.4"]
        self.assertEqual(transcript["translation"], {"transl_except": {"Sec": [48]}})  # no transl_table on nuclear CDS

    def test_ensembl_gtf_selenocysteine(self):
        """ Ensembl GTF writes the selenocysteine codon as a 'Selenocysteine' row """
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_108_GTF_FILENAME_SELENOPROTEIN, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["ENST00000400299.6"]
        self.assertEqual(transcript["translation"], {"transl_except": {"Sec": [48]}})
        # The Selenocysteine row must not change the transcript, exons or CDS
        exons = transcript["genome_builds"][genome_build]["exons"]
        self.assertEqual(len(exons), 5)
        self.assertEqual(transcript["stop_codon"] - transcript["start_codon"], 438)
        self.assertNotIn("warnings", transcript["genome_builds"][genome_build])

    def test_refseq_gff3_selenocysteine_plus_strand_and_multiple(self):
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_SELENOPROTEIN_RS_2024_08, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        # GPX4 U73
        gpx4 = transcripts["NM_002085.5"]
        self.assertEqual(gpx4["genome_builds"][genome_build]["strand"], "+")
        self.assertEqual(gpx4["translation"]["transl_except"], {"Sec": [73]})
        # SELENOP, as in UniProt P49908
        selenop = transcripts["NM_005410.4"]
        self.assertEqual(selenop["translation"]["transl_except"], {"Sec": [59, 300, 318, 330, 345, 352, 367, 369, 376, 378]})
        for transcript in (gpx4, selenop):
            self.assertNotIn("warnings", transcript["genome_builds"][genome_build])

    def test_ensembl_gtf_selenocysteine_plus_strand(self):
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_115_GTF_FILENAME_SELENOPROTEIN, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        gpx4 = transcripts["ENST00000354171.13"]
        self.assertEqual(gpx4["translation"]["transl_except"], {"Sec": [73]})
        self.assertNotIn("warnings", gpx4["genome_builds"][genome_build])

    def test_ensembl_gtf_selenocysteine_unplaced(self):
        """ SELENOH ENST00000528798 is cds_start_NF, and its CDS starts out of frame, so the
            selenocysteine can't be given a codon number. It must be flagged, not silently dropped """
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_115_GTF_FILENAME_SELENOPROTEIN, genome_build, self.FAKE_URL)
        with self.assertLogs(level="WARNING"):
            _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["ENST00000528798.1"]
        self.assertNotIn("translation", transcript)
        self.assertEqual(transcript["genome_builds"][genome_build]["warnings"], {"transl_except_unplaced": ["Sec"]})

    def test_ensembl_gtf_selenocysteine_split_across_exons(self):
        """ A codon split across exons would be a Selenocysteine row per exon (not seen in real data yet).
            GPX4 codon 60 spans exons 2/3, the 2nd piece is mid-codon but must not be flagged unplaced """
        with open(self.ENSEMBL_115_GTF_FILENAME_SELENOPROTEIN) as f:
            lines = f.readlines()
        sec_line = next(line for line in lines if "\tSelenocysteine\t1105403\t1105405\t" in line)
        split_lines = [sec_line.replace("\t1105403\t1105405\t", "\t1105279\t1105280\t"),
                       sec_line.replace("\t1105403\t1105405\t", "\t1105366\t1105366\t")]
        lines = [line for line in lines if line is not sec_line] + split_lines

        genome_build = "GRCh38"
        with tempfile.NamedTemporaryFile("w", suffix=".gtf") as f:
            f.writelines(lines)
            f.flush()
            parser = GTFParser(f.name, genome_build, self.FAKE_URL)
            _, transcripts = parser.get_genes_and_transcripts()
        gpx4 = transcripts["ENST00000354171.13"]
        self.assertEqual(gpx4["translation"]["transl_except"], {"Sec": [60]})
        self.assertNotIn("warnings", gpx4["genome_builds"][genome_build])

    def test_refseq_gff3_ribosomal_slippage(self):
        """ RefSeq splits the CDS at a ribosomal frameshift: rows overlapping by a base is -1 (base read
            twice), a 1 base gap is +1 (base skipped) @see https://github.com/SACGF/cdot/issues/76 """
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_RIBOSOMAL_SLIPPAGE, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        # (cds_position, shift, protein length incl stop codon)
        expected = {
            "NM_015068.3": (957, -1, 709),  # PEG10
            "NM_004152.3": (205, 1, 229),  # OAZ1, skips the U of UGA at codon 69
            "NM_002537.3": (97, 1, 190),  # OAZ2, - strand
        }
        for transcript_accession, (cds_position, shift, num_codons) in expected.items():
            transcript = transcripts[transcript_accession]
            self.assertEqual(transcript["translation"]["ribosomal_slippage"],
                             [{"cds_position": cds_position, "shift": shift}],
                             transcript_accession)
            self.assertEqual(transcript["translation"]["exceptions"], ["ribosomal slippage"])
            self.assertNotIn("warnings", transcript["genome_builds"][genome_build])
            # Applying the shift gives a whole number of codons
            translated_length = transcript["stop_codon"] - transcript["start_codon"] - shift
            self.assertEqual(translated_length, num_codons * 3, transcript_accession)

    def test_refseq_gff3_ribosomal_slippage_unplaced(self):
        """ A slippage exception where the CDS rows don't show where must be flagged """
        with open(self.REFSEQ_GFF3_FILENAME_RIBOSOMAL_SLIPPAGE) as f:
            lines = f.readlines()
        # Move PEG10's 2nd CDS row off the overlap
        lines = [line.replace("\t94664513\t94665682\t", "\t94664520\t94665682\t") for line in lines]

        genome_build = "GRCh38"
        with tempfile.NamedTemporaryFile("w", suffix=".gff") as f:
            f.writelines(lines)
            f.flush()
            parser = GFF3Parser(f.name, genome_build, self.FAKE_URL)
            with self.assertLogs(level="WARNING"):
                _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["NM_015068.3"]
        self.assertNotIn("ribosomal_slippage", transcript["translation"])
        self.assertEqual(transcript["genome_builds"][genome_build]["warnings"], {"ribosomal_slippage_unplaced": True})

    def test_refseq_genome_mismatch_per_build(self):
        """ RefSeq transl_except that correct a genome codon depend on the build, so go in genome_builds,
            and must stay with their build when builds are combined """
        transcript_accession = "NM_001104.4"
        builds = {"GRCh37": self.REFSEQ_GFF3_FILENAME_GRCH37_ACTN3, "GRCh38": self.REFSEQ_GFF3_FILENAME_GRCH38_ACTN3}
        with tempfile.TemporaryDirectory() as temp_dir:
            args = {"output": os.path.join(temp_dir, "combined.json.gz"), "refseqgene_repeat_gaps": None,
                    "refseqgene_repeat_gaps_output": None, "lrg_refseqgene": None, "refseqgene_output": None,
                    "grch37_refseqgene_alignments": None, "grch38_refseqgene_alignments": None,
                    "t2t_chm13v2_refseqgene_alignments": None}
            for genome_build, filename in builds.items():
                _, transcripts = GFF3Parser(filename, genome_build, self.FAKE_URL).get_genes_and_transcripts()
                transcript = transcripts[transcript_accession]
                self.assertNotIn("translation", transcript)
                build_data = transcript["genome_builds"][genome_build]
                if genome_build == "GRCh37":
                    self.assertEqual(build_data["genome_mismatch"],
                                     {"transl_except": {"Arg": [577]},
                                      "exceptions": ["annotated by transcript or proteomic data"],
                                      "transcript": {"substitutions": 1},
                                      "protein": {"substitutions": 1}})
                else:
                    self.assertNotIn("genome_mismatch", build_data)
                args[genome_build.lower()] = os.path.join(temp_dir, f"{genome_build}.json.gz")
                write_cdot_json(args[genome_build.lower()], "test", [], {}, transcripts, [genome_build])
            args["t2t_chm13v2"] = os.path.join(temp_dir, "T2T.json.gz")
            write_cdot_json(args["t2t_chm13v2"], "test", [], {}, {}, ["T2T-CHM13v2.0"])

            combine_builds(argparse.Namespace(**args))
            with gzip.open(args["output"]) as f:
                combined = json.load(f)["transcripts"][transcript_accession]["genome_builds"]
        self.assertEqual(combined["GRCh37"]["genome_mismatch"]["transl_except"], {"Arg": [577]})
        self.assertNotIn("genome_mismatch", combined["GRCh38"])

    def test_refseq_genome_mismatch_note(self):
        """ #115 - RefSeq Note counts of how the transcript/protein differ from the genome """
        parse = RefSeq._parse_genome_mismatch_note
        self.assertEqual(parse("The RefSeq transcript has 1 substitution%2C 1 non-frameshifting indel "
                               "compared to this genomic sequence"),
                         {"transcript": {"substitutions": 1, "non_frameshifting_indels": 1}})
        self.assertEqual(parse("The RefSeq transcript has 5 substitutions, 5 non-frameshifting indels "
                               "compared to this genomic sequence"),
                         {"transcript": {"substitutions": 5, "non_frameshifting_indels": 5}})
        self.assertEqual(parse("The RefSeq transcript has 2 substitutions, 1 frameshift and aligns at 99% "
                               "coverage compared to this genomic sequence"),
                         {"transcript": {"substitutions": 2, "frameshifts": 1, "pct_coverage": 99}})
        # Other sentences around it, and the protein
        self.assertEqual(parse("isoform 1 is encoded by transcript variant 1%3B The RefSeq protein has "
                               "1 non-frameshifting indel compared to this genomic sequence"),
                         {"protein": {"non_frameshifting_indels": 1}})
        self.assertEqual(parse("isoform 1 is encoded by transcript variant 1"), {})
        with self.assertLogs(level="WARNING"):
            self.assertEqual(parse("The RefSeq transcript has 1 substitution, something odd compared to "
                                   "this genomic sequence"),
                             {"transcript": {"substitutions": 1}})

    def test_refseq_genome_mismatch_note_and_alignment(self):
        """ #115 - Note counts and the cDNA_match alignment stats go in the build's genome_mismatch """
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_HISTORICAL, "GRCh38", self.FAKE_URL, skip_missing_parents=True)
        _, transcripts = parser.get_genes_and_transcripts()
        genome_mismatch = transcripts["NM_000066.1"]["genome_builds"]["GRCh38"]["genome_mismatch"]
        self.assertEqual(genome_mismatch["transcript"], {"substitutions": 1, "non_frameshifting_indels": 1})
        self.assertEqual(genome_mismatch["alignment"], {"num_mismatch": 1, "gap_count": 1,
                                                        "pct_identity_gap": 99.8998, "pct_coverage": 100})

    def test_refseq_genome_mismatch_alignment_only_when_imperfect(self):
        """ #115 - cDNA_match rows of a perfect alignment don't add genome_mismatch """
        class Feature:
            def __init__(self, **attr):
                self.attr = attr

        builder = TranscriptBuilder("GRCh38", self.FAKE_URL, {})
        perfect = {"num_mismatch": "0", "gap_count": "0", "pct_identity_gap": "100", "pct_coverage": "100"}
        alignment = AlignmentFeatures("NC_000013.11", "+", 0, 100)
        RefSeq()._add_alignment_stats(alignment, Feature(**perfect), builder)
        self.assertEqual(alignment.genome_mismatch, {})

        substitution = {**perfect, "num_mismatch": "1", "pct_identity_gap": "99.9"}
        RefSeq()._add_alignment_stats(alignment, Feature(**substitution), builder)
        self.assertEqual(alignment.genome_mismatch["alignment"],
                         {"num_mismatch": 1, "gap_count": 0, "pct_identity_gap": 99.9, "pct_coverage": 100})

    def test_transcript_position_across_coordinate_hole(self):
        """ A few RefSeq alignments leave a run of transcript bases unaligned between two exons, so
            the exon transcript coordinates have a hole in them. Codon positions must stay in whole
            transcript coordinates rather than collapsing the hole out.
            @see https://github.com/SACGF/cdot/issues/123 """
        # (alt_start, alt_end, exon_id, cds_start, cds_end, gap) - stranded order.
        # Exon 1 ends at transcript 200, exon 2 picks up at 231, so 30 bases align nowhere.
        exons = [
            (1_000, 1_100, 0, 1, 100, None),
            (2_000, 2_100, 1, 101, 200, None),
            (3_000, 3_100, 2, 231, 330, None),
        ]
        # A CDS from 10 bases into exon 1 to 50 bases into the exon that follows the hole
        self.assertEqual(get_transcript_range_start(True, exons, 1_010, 3_050), 10)
        self.assertEqual(get_transcript_range_end(True, exons, 1_010, 3_050), 280)
        # Exons before the hole are unaffected
        self.assertEqual(get_transcript_range_end(True, exons, 1_010, 2_050), 150)

        # Same again on the minus strand (exons in stranded order, so genomic order is reversed)
        rev_exons = [
            (3_000, 3_100, 0, 1, 100, None),
            (2_000, 2_100, 1, 101, 200, None),
            (1_000, 1_100, 2, 231, 330, None),
        ]
        self.assertEqual(get_transcript_range_start(False, rev_exons, 1_050, 3_090), 10)
        self.assertEqual(get_transcript_range_end(False, rev_exons, 1_050, 3_090), 280)
        self.assertEqual(get_transcript_range_end(False, rev_exons, 2_050, 3_090), 150)

    def test_transcript_position_after_gap_deletion(self):
        """ A Gap 'D' is genomic bases the transcript doesn't have, so they count towards the position
            in the exon. Otherwise the base after a D can't be placed, and gaps after the coordinate are
            applied too, eg the start codon of historical NM_005561.2 (CDS 191..1441) came out as 187 """
        # transcript 1-10 = genomic 1000-1009, genomic 1010-1011 aren't in the transcript,
        # transcript 11-15 = genomic 1012-1016, transcript 16-18 aren't in the genome, 19-28 = genomic 1017-1026
        exons = [(1_000, 1_027, 0, 1, 28, "M10 D2 M5 I3 M10")]

        def base_position(forward_strand, base):
            return get_transcript_range_start(forward_strand, exons, base, base + 1)

        self.assertEqual(base_position(True, 1_012), 10)  # 1st base after the D
        self.assertEqual(base_position(True, 1_015), 13)  # before the I
        self.assertEqual(base_position(True, 1_017), 18)  # after the I
        # Minus strand: the Gap is in transcript order, so transcript 1-10 = genomic 1026-1017,
        # genomic 1016-1015 aren't in the transcript, transcript 11-15 = genomic 1014-1010, 19-28 = 1009-1000
        self.assertEqual(base_position(False, 1_014), 10)  # 1st base after the D
        self.assertEqual(base_position(False, 1_011), 13)  # before the I
        self.assertEqual(base_position(False, 1_009), 18)  # after the I

    def test_transcript_position_end_before_gap_deletion(self):
        """ A range (eg the stop codon) can end right before a D, so its genomic end is the D's first
            base. The end is placed by the range's last base, which is before the D. Eg historical
            NM_014040.1 (CDS 148..504) had stop_codon 503 rather than 504 """
        # Same exon as above: genomic 1010-1011 aren't in the transcript
        exons = [(1_000, 1_027, 0, 1, 28, "M10 D2 M5 I3 M10")]
        self.assertEqual(get_transcript_range_end(True, exons, 1_000, 1_010), 10)
        self.assertEqual(get_transcript_range_end(False, exons, 1_017, 1_027), 10)  # D is genomic 1015-1016
        # A range after the D starts at its first aligned base
        self.assertEqual(get_transcript_range_start(True, exons, 1_012, 1_020), 10)
        # A range whose first or last base is in the D has no transcript position for it
        with self.assertRaises(ValueError):
            get_transcript_range_start(True, exons, 1_010, 1_020)
        with self.assertRaises(ValueError):
            get_transcript_range_end(True, exons, 1_000, 1_011)

    def test_transcript_range_at_gap_insertion(self):
        """ A Gap 'I' is transcript bases the genome doesn't have. A genomic boundary against them could
            be before or after them in the transcript; the range's base next to the boundary decides,
            so a range ending there excludes them and a range starting there begins after them """
        # transcript 1-10 = genomic 1000-1009, transcript 11-13 aren't in the genome, 14-23 = genomic 1010-1019
        exons = [(1_000, 1_020, 0, 1, 23, "M10 I3 M10")]
        self.assertEqual(get_transcript_range_end(True, exons, 1_000, 1_010), 10)
        self.assertEqual(get_transcript_range_start(True, exons, 1_010, 1_020), 13)
        # Minus strand: transcript 1-10 = genomic 1019-1010, 14-23 = genomic 1009-1000
        self.assertEqual(get_transcript_range_end(False, exons, 1_010, 1_020), 10)
        self.assertEqual(get_transcript_range_start(False, exons, 1_000, 1_010), 13)

    def test_transcript_range_both_strands(self):
        """ A genomic range is 0-based half-open in genomic order on both strands. Its transcript start is
            the position of its first base in transcript direction, its transcript end the position after
            its last, so on the minus strand the start comes from the range's genomic end """
        # Two exons, stranded order, each 100 bases
        plus_exons = [(1_000, 1_100, 0, 1, 100, None), (2_000, 2_100, 1, 101, 200, None)]
        minus_exons = [(2_000, 2_100, 0, 1, 100, None), (1_000, 1_100, 1, 101, 200, None)]

        # The whole transcript
        self.assertEqual(get_transcript_range_start(True, plus_exons, 1_000, 2_100), 0)
        self.assertEqual(get_transcript_range_end(True, plus_exons, 1_000, 2_100), 200)
        self.assertEqual(get_transcript_range_start(False, minus_exons, 1_000, 2_100), 0)
        self.assertEqual(get_transcript_range_end(False, minus_exons, 1_000, 2_100), 200)

        # A CDS from 10 bases into the first exon to 50 bases into the second, in transcript direction
        self.assertEqual(get_transcript_range_start(True, plus_exons, 1_010, 2_050), 10)
        self.assertEqual(get_transcript_range_end(True, plus_exons, 1_010, 2_050), 150)
        self.assertEqual(get_transcript_range_start(False, minus_exons, 1_050, 2_090), 10)
        self.assertEqual(get_transcript_range_end(False, minus_exons, 1_050, 2_090), 150)

        # A range ending at an exon's end is in that exon, as is one starting at an exon's start
        self.assertEqual(get_transcript_range_end(True, plus_exons, 1_050, 1_100), 100)
        self.assertEqual(get_transcript_range_start(True, plus_exons, 2_000, 2_050), 100)
        self.assertEqual(get_transcript_range_end(False, minus_exons, 2_000, 2_050), 100)
        self.assertEqual(get_transcript_range_start(False, minus_exons, 1_050, 1_100), 100)

        # Round trip every base through transcript_position_to_genomic and its one base range back
        for strand, exons in (("+", plus_exons), ("-", minus_exons)):
            for transcript_position in range(200):
                base = transcript_position_to_genomic(strand, exons, transcript_position)
                self.assertEqual(get_transcript_range_start(strand == "+", exons, base, base + 1),
                                 transcript_position, f"{strand} strand position {transcript_position}")
                self.assertEqual(get_transcript_range_end(strand == "+", exons, base, base + 1),
                                 transcript_position + 1, f"{strand} strand position {transcript_position}")

        # A base in an intron has no transcript position, in particular an exon's half-open end
        for base in (999, 1_100, 1_999, 2_100):
            for forward_strand, exons in ((True, plus_exons), (False, minus_exons)):
                with self.assertRaises(ValueError):
                    get_transcript_range_start(forward_strand, exons, base, base + 1)
                with self.assertRaises(ValueError):
                    get_transcript_range_end(forward_strand, exons, base, base + 1)

    def test_transcript_range_abutting_exons(self):
        """ At a junction of abutting exons, a range ending there is in the first exon and a range starting
            there is in the next. The two differ when the transcript coordinates have a hole at the junction """
        plus_exons = [(1_000, 1_100, 0, 1, 100, None), (1_100, 1_200, 1, 131, 230, None)]
        self.assertEqual(get_transcript_range_end(True, plus_exons, 1_050, 1_100), 100)
        self.assertEqual(get_transcript_range_start(True, plus_exons, 1_100, 1_150), 130)
        minus_exons = [(1_100, 1_200, 0, 1, 100, None), (1_000, 1_100, 1, 131, 230, None)]
        self.assertEqual(get_transcript_range_end(False, minus_exons, 1_100, 1_150), 100)
        self.assertEqual(get_transcript_range_start(False, minus_exons, 1_050, 1_100), 130)

    def test_codon_positions_across_coordinate_hole(self):
        """ End to end version of the above: the codon positions the parser writes out must be in
            the same coordinate system as the exon cds_start/cds_end.
            @see https://github.com/SACGF/cdot/issues/123 """
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_COORDINATE_HOLE, genome_build, self.FAKE_URL)
        _, transcripts = parser.get_genes_and_transcripts()
        transcript = transcripts["NM_000123.1"]

        exons = transcript["genome_builds"][genome_build]["exons"]
        self.assertEqual([tuple(e[3:5]) for e in exons], [(1, 100), (101, 200), (231, 330)])

        # CDS runs from genomic 1010 (10 bases into exon 1) to 3050 (50 bases into exon 3)
        self.assertEqual(transcript["start_codon"], 10)
        self.assertEqual(transcript["stop_codon"], 280)

    def test_ensembl_hgnc_injection(self):
        """ Test that GENCODE HGNC metadata is properly injected into Ensembl GTF transcripts and genes.
            @see https://github.com/SACGF/cdot/issues/97 """
        genome_build = "GRCh38"
        parser = GTFParser(self.ENSEMBL_111_GTF_FILENAME, genome_build, self.FAKE_URL)
        genes, transcripts = parser.get_genes_and_transcripts()

        # Verify no HGNC present before injection
        self.assertIsNone(transcripts["ENST00000641515.2"].get("hgnc"))
        self.assertIsNone(transcripts["ENST00000387421.1"].get("hgnc"))

        # Create a minimal GENCODE HGNC metadata file matching the two transcripts in the test GTF
        # OR4F5 = HGNC:14825, MT-TK = HGNC:7489 (confirmed from gencode.v45.metadata.HGNC.gz)
        hgnc_content = (
            "ENST00000641515.2\tOR4F5\tHGNC:14825\n"
            "ENST00000387421.1\tMT-TK\tHGNC:7489\n"
        )
        with tempfile.NamedTemporaryFile(suffix=".gz", delete=False) as tmp:
            tmp_path = tmp.name
        try:
            with gzip.open(tmp_path, "wt") as f:
                f.write(hgnc_content)
            add_gencode_hgnc(tmp_path, genes, transcripts)
        finally:
            os.unlink(tmp_path)

        # HGNC injected into transcripts
        self.assertEqual(transcripts["ENST00000641515.2"]["hgnc"], "14825")
        self.assertEqual(transcripts["ENST00000387421.1"]["hgnc"], "7489")

        # HGNC injected into the gene entries (looked up via each transcript's gene_version key)
        gene_version_or4f5 = transcripts["ENST00000641515.2"]["gene_version"]
        gene_version_mttk = transcripts["ENST00000387421.1"]["gene_version"]
        self.assertEqual(genes[gene_version_or4f5]["hgnc"], "14825")
        self.assertEqual(genes[gene_version_mttk]["hgnc"], "7489")

    def test_refseq_gff3_other_chroms(self):
        """ RefSeq annotates the Y copy of a PAR transcript under the same accession. The transcript keeps
            the X coordinates, and the Y alignment goes in alt_alignments """
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_PAR, genome_build, self.FAKE_URL)
        with self.assertLogs(level="WARNING"):  # The UNPL start codon
            genes, transcripts = parser.get_genes_and_transcripts()
        build_data = transcripts["NM_900001.1"]["genome_builds"][genome_build]
        self.assertEqual(build_data["contig"], "NC_000023.11")
        self.assertEqual(build_data["other_chroms"], {"NC_000024.10"})
        self.assertEqual([(e[0], e[1]) for e in build_data["exons"]], [(1000, 1100), (2000, 2100), (3000, 3100)])
        [y_alignment] = build_data["alt_alignments"]["NC_000024.10"]
        self.assertEqual([(e[0], e[1]) for e in y_alignment["exons"]], [(5000, 5100), (6000, 6100), (7000, 7100)])
        self.assertEqual((y_alignment["cds_start"], y_alignment["cds_end"]), (5050, 7030))
        self.assertEqual(transcripts["NM_900001.1"]["protein"], "NP_900001.1")
        self.assertEqual(transcripts["NM_900001.1"]["start_codon"], 50)
        self.assertEqual(list(genes), ["90001", "90002", "90003"])  # One gene for both copies

    def test_gtf_other_chroms(self):
        """ Ensembl GRCh37 GTFs repeat PAR genes on Y with the same gene/transcript IDs """
        genome_build = "GRCh37"
        parser = GTFParser(self.ENSEMBL_87_GTF_FILENAME_PAR, genome_build, self.FAKE_URL)
        genes, transcripts = parser.get_genes_and_transcripts()
        self.assertEqual(list(genes), ["ENSG00000900001.1"])
        transcript = transcripts["ENST00000900001.1"]
        build_data = transcript["genome_builds"][genome_build]
        self.assertEqual(build_data["contig"], "NC_000023.10")
        self.assertEqual(build_data["other_chroms"], {"NC_000024.9"})
        self.assertEqual([(e[0], e[1]) for e in build_data["exons"]], [(60000, 60100), (61000, 62000)])
        [y_alignment] = build_data["alt_alignments"]["NC_000024.9"]
        self.assertEqual([(e[0], e[1]) for e in y_alignment["exons"]], [(10000, 10100), (11000, 12000)])
        self.assertEqual(transcript["start_codon"], 50)
        self.assertEqual(transcript["stop_codon"], 600)

    def test_codons_unplaced_warning(self):
        """ A CDS that starts before the first exon has no start codon transcript position """
        genome_build = "GRCh38"
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_PAR, genome_build, self.FAKE_URL)
        with self.assertLogs(level="WARNING") as logs:
            _, transcripts = parser.get_genes_and_transcripts()
        self.assertTrue(any("Couldn't set start_codon transcript position" in msg for msg in logs.output))
        transcript = transcripts["NM_900002.1"]
        build_data = transcript["genome_builds"][genome_build]
        self.assertNotIn("start_codon", transcript)
        self.assertEqual(transcript["stop_codon"], 150)
        self.assertEqual(build_data["warnings"], {"codons_unplaced": ["start_codon"]})
        # The genomic CDS range is still known
        self.assertEqual((build_data["cds_start"], build_data["cds_end"]), (9950, 11050))
        self.assertIn("mRNA", transcript["biotype"])

    def test_discard_contigs_with_underscores(self):
        """ RefSeq alt locus / scaffold accessions (eg NT_187361.1) are kept, other contig names with an
            underscore that don't convert to one are dropped unless discard_contigs_with_underscores=False """
        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_PAR, "GRCh38", self.FAKE_URL)
        with self.assertLogs(level="WARNING"):
            genes, transcripts = parser.get_genes_and_transcripts()
        self.assertEqual(dict(parser.discarded_contigs), {})
        self.assertEqual(genes["90003"]["gene_symbol"], "SCAF")
        build_data = transcripts["NR_900003.1"]["genome_builds"]["GRCh38"]
        self.assertEqual(build_data["contig"], "NT_187361.1")
        self.assertEqual(build_data["strand"], "-")
        self.assertEqual([(e[0], e[1]) for e in build_data["exons"]], [(500, 600), (800, 1000)])

        with open(self.REFSEQ_GFF3_FILENAME_PAR) as f:
            gff = f.read().replace("NT_187361.1", "unknown_scaffold_1")
        with tempfile.NamedTemporaryFile("w", suffix=".gff") as f:
            f.write(gff)
            f.flush()
            for discard, expected_discarded in [(True, {"unknown_scaffold_1": 4}), (False, {})]:
                parser = GFF3Parser(f.name, "GRCh38", self.FAKE_URL, discard_contigs_with_underscores=discard)
                with self.assertLogs(level="WARNING"):
                    _, transcripts = parser.get_genes_and_transcripts()
                self.assertEqual(dict(parser.discarded_contigs), expected_discarded)
                self.assertEqual("NR_900003.1" in transcripts, not discard)

    def test_no_contig_conversion(self):
        """ Genome builds without a bioutils assembly can only be used with no_contig_conversion, which
            leaves contig names as they are in the file """
        genome_build = "CustomBuild"
        with self.assertRaisesRegex(FileNotFoundError, "doesn't have an assembly in biocommons bioutils"):
            GFF3Parser(self.REFSEQ_GFF3_FILENAME_PAR, genome_build, self.FAKE_URL)

        parser = GFF3Parser(self.REFSEQ_GFF3_FILENAME_PAR, genome_build, self.FAKE_URL, no_contig_conversion=True)
        with self.assertLogs(level="WARNING"):
            _, transcripts = parser.get_genes_and_transcripts()
        build_data = transcripts["NM_900001.1"]["genome_builds"][genome_build]
        self.assertEqual(build_data["contig"], "X")
        self.assertEqual(build_data["other_chroms"], {"Y"})  # Not converted either

    def test_gtf_row_without_gene_id(self):
        """ Every GTF row needs a gene_id, the error names the row """
        with open(self.ENSEMBL_111_GTF_FILENAME) as f:
            lines = f.read().splitlines()
        exon_line = next(line for line in lines if "\texon\t" in line)
        lines.append(exon_line.replace('gene_id "ENSG00000186092"; ', ""))
        with tempfile.NamedTemporaryFile("w", suffix=".gtf") as f:
            f.write("\n".join(lines) + "\n")
            f.flush()
            parser = GTFParser(f.name, "GRCh38", self.FAKE_URL)
            with self.assertRaisesRegex(ValueError, r"GTF row has no gene_id: 1\thavana\texon\t65419") as cm:
                parser.get_genes_and_transcripts()
        self.assertIn('transcript_id "ENST00000641515"', str(cm.exception))


class TestDetectAnnotationConsortium(unittest.TestCase):
    def _detect(self, lines) -> str:
        with tempfile.NamedTemporaryFile("w", suffix=".gff") as f:
            f.write("\n".join(lines) + "\n")
            f.flush()
            return detect_annotation_consortium(f.name)

    def test_refseq(self):
        self.assertEqual(self._detect([
            "##gff-version 3",
            "NC_000017.11\tBestRefSeq\tgene\t43044295\t43170245\t.\t-\t.\tID=gene-BRCA1;Dbxref=GeneID:672;Name=BRCA1",
        ]), "refseq")

    def test_ensembl(self):
        self.assertEqual(self._detect([
            "#!genome-build GRCh38",
            '17\tensembl_havana\tgene\t43044295\t43170245\t.\t-\t.\tgene_id "ENSG00000012048"; gene_version "23";',
        ]), "ensembl")

    def test_generic(self):
        self.assertEqual(self._detect([
            'chrY\thg19_refGene\texon\t150855\t150981\t.\t-\t.\tgene_id "NM_013239"; transcript_id "NM_013239";',
        ]), "generic")

    def test_ensembl_and_geneid_on_one_line(self):
        """ Ensembl GTFs can carry RefSeq cross references (db_xref "GeneID:672"), the ENS accession wins """
        self.assertEqual(self._detect([
            '17\tensembl_havana\tgene\t43044295\t43170245\t.\t-\t.\t'
            'gene_id "ENSG00000012048"; gene_version "23"; db_xref "GeneID:672";',
        ]), "ensembl")

    def test_comments_skipped(self):
        """ Header comments mentioning the other consortium don't count """
        self.assertEqual(self._detect([
            "# converted from Ensembl ENSG00000012048",
            "NC_000017.11\tBestRefSeq\tgene\t43044295\t43170245\t.\t-\t.\tID=gene-BRCA1;Dbxref=GeneID:672",
        ]), "refseq")


class TestRefSeqMatchRows(unittest.TestCase):
    """ Old RefSeq GFFs have NCBI's alignment of a transcript in match rows (#337) """
    PRB3_GFF = os.path.join(os.path.dirname(os.path.abspath(getsourcefile(lambda: 0))), "test_data",
                            "refseq_test.GRCh37.103.PRB3.gff3")
    MATCH_ROW = "NC_000012.11\tRefSeq\tmatch\t{start}\t{end}\t.\t-\t.\tID=99;Target={target} 1 100 +\n"

    def _parse(self, lines):
        with tempfile.NamedTemporaryFile("w", suffix=".gff3") as f:
            f.writelines(lines)
            f.flush()
            parser = GFF3Parser(f.name, "GRCh37", "http://fake.url")
            _genes, transcripts = parser.get_genes_and_transcripts()
        return parser, transcripts["NM_006249.4"]["genome_builds"]["GRCh37"]

    def test_match_rows_used(self):
        with open(self.PRB3_GFF) as f:
            lines = f.readlines()
        lines += [self.MATCH_ROW.format(start=1000, end=1099, target="NM_006249.4"),  # Away from the transcript
                  self.MATCH_ROW.format(start=11418857, end=11418956, target="NM_999999.1"),  # Not annotated
                  self.MATCH_ROW.format(start=11418857, end=11418956, target="NG_000001.1")]  # Not a transcript
        parser, build = self._parse(lines)
        self.assertIn((11420108, 11420407, 3, 688, 985, "M73 D1 M225"), build["exons"])
        self.assertEqual(parser.skipped_match_rows, {"no_overlapping_alignment": 1, "transcript_not_annotated": 1})

    def test_cdna_match_rows_win(self):
        """ An alignment with cDNA_match rows doesn't use match rows """
        with open(self.PRB3_GFF) as f:
            lines = f.readlines()
        # NCBI's alignment as one cDNA_match row of a perfect alignment of the first exon
        lines.append("NC_000012.11\tRefSeq\tcDNA_match\t11422540\t11422641\t.\t-\t.\tID=1;Target=NM_006249.4 1 102 +\n")
        parser, build = self._parse(lines)
        self.assertEqual(build["exons"], [(11422539, 11422641, 0, 1, 102, None)])
        self.assertEqual(parser.skipped_match_rows, {"has_cdna_match": 5})


class TestRefSeqUnknownGaps(unittest.TestCase):
    """ #352 - Exon rows can't number a transcript that has an indel against the genome, so an alignment with no
        cDNA_match/match rows to place the gap is discarded. KIR2DS4 NM_012314.3 in GRCh37 annotation 105 """
    EXCEPTION = "exception=annotated by transcript or proteomic data;"
    GENE = "{contig}\t{source}\tgene\t{start}\t{end}\t.\t+\t.\tID=gene-{contig};Name=KIR2DS4;" \
           "Dbxref=GeneID:3809,HGNC:6336;gbkey=Gene;gene=KIR2DS4\n"
    MRNA = "{contig}\t{source}\tmRNA\t{start}\t{end}\t.\t+\t.\tID=rna-{contig};Parent=gene-{contig};" \
           "Name=NM_012314.3;Dbxref=GeneID:3809,Genbank:NM_012314.3,HGNC:6336;{attrs}gbkey=mRNA;gene=KIR2DS4;" \
           "transcript_id=NM_012314.3\n"
    EXON = "{contig}\t{source}\texon\t{start}\t{end}\t.\t+\t.\tID=exon-{contig}-{n};Parent=rna-{contig};" \
           "Dbxref=GeneID:3809,Genbank:NM_012314.3,HGNC:6336;{attrs}gbkey=mRNA;gene=KIR2DS4;" \
           "transcript_id=NM_012314.3\n"
    CDNA_MATCH = "{contig}\tRefSeq\tcDNA_match\t{start}\t{end}\t.\t+\t.\tID=match-{contig};" \
                 "Target=NM_012314.3 {target_start} {target_end} +;Gap={gap}\n"

    def _placement(self, contig, source, offset, attrs="", cdna_match=False):
        """ The first 2 exons, 80 and 36 bases """
        exons = [(offset + 1, offset + 80), (offset + 2361, offset + 2396)]
        rows = [self.GENE.format(contig=contig, source=source, start=exons[0][0], end=exons[-1][1]),
                self.MRNA.format(contig=contig, source=source, start=exons[0][0], end=exons[-1][1], attrs=attrs)]
        rows += [self.EXON.format(contig=contig, source=source, start=start, end=end, n=n, attrs=attrs)
                 for n, (start, end) in enumerate(exons, start=1)]
        if cdna_match:
            rows += [self.CDNA_MATCH.format(contig=contig, start=exons[0][0], end=exons[0][1], target_start=1,
                                            target_end=80, gap="M80"),
                     self.CDNA_MATCH.format(contig=contig, start=exons[1][0], end=exons[1][1], target_start=81,
                                            target_end=138, gap="M30 I22 M6")]
        return rows

    def _parse(self, lines):
        with tempfile.NamedTemporaryFile("w", suffix=".gff3") as f:
            f.write("##gff-version 3\n")
            f.writelines(lines)
            f.flush()
            parser = GFF3Parser(f.name, "GRCh37", "http://fake.url", annotation_consortium="refseq")
            _genes, transcripts = parser.get_genes_and_transcripts()
        return parser, transcripts

    def test_curated_genomic_mismatch_discarded(self):
        """ The chromosome placement is from the curated genomic record, the alt locus one aligns the transcript
            (it only has substitutions) """
        substitutions = "Note=The RefSeq transcript has 39 substitutions compared to this genomic sequence;"
        lines = self._placement("NC_000019.9", "Curated Genomic", 55344173, self.EXCEPTION) + \
            self._placement("NW_003571055.1", "BestRefSeq", 450957, substitutions + self.EXCEPTION)
        parser, transcripts = self._parse(lines)
        build = transcripts["NM_012314.3"]["genome_builds"]["GRCh37"]
        self.assertEqual(build["contig"], "NW_003571055.1")
        self.assertNotIn("alt_alignments", build)
        self.assertEqual(parser.unknown_gaps_alignments, {"curated_genomic_mismatch": 1})

    def test_curated_genomic_kept(self):
        """ Kept with cDNA_match rows to place the gap, or no exception (the transcript matches the genome) """
        for attrs, cdna_match in [(self.EXCEPTION, True), ("", False)]:
            with self.subTest(attrs=attrs, cdna_match=cdna_match):
                lines = self._placement("NC_000019.9", "Curated Genomic", 55344173, attrs, cdna_match)
                parser, transcripts = self._parse(lines)
                build = transcripts["NM_012314.3"]["genome_builds"]["GRCh37"]
                self.assertEqual(build["contig"], "NC_000019.9")
                self.assertEqual(build["exons"][-1][4], 138 if cdna_match else 116)
                self.assertFalse(parser.unknown_gaps_alignments)

    def test_curated_genomic_cds_exception_kept(self):
        """ KIR2DL4 NM_001080772.1 has the exception on its CDS rows only, and matches the genome """
        filename = os.path.join(Test.test_data_dir, "refseq_test.GRCh37.105.KIR.gff3")
        _genes, transcripts = GFF3Parser(filename, "GRCh37", "http://fake.url").get_genes_and_transcripts()
        build = transcripts["NM_001080772.1"]["genome_builds"]["GRCh37"]
        self.assertEqual(build["contig"], "NC_000019.9")
        self.assertIn("genome_mismatch", build)

    def test_indel_without_cdna_match_discarded(self):
        """ The Note counts an indel, but no row says where it is. The transcript had no other alignment """
        indel = "Note=The RefSeq transcript has 1 indel compared to this genomic sequence;"
        parser, transcripts = self._parse(self._placement("NW_003571056.1", "BestRefSeq", 812596,
                                                          indel + self.EXCEPTION))
        self.assertNotIn("NM_012314.3", transcripts)
        self.assertEqual(parser.unknown_gaps_alignments, {"indel_without_cdna_match": 1})

    def test_indel_with_cdna_match_kept(self):
        indel = "Note=The RefSeq transcript has 1 indel compared to this genomic sequence;"
        parser, transcripts = self._parse(self._placement("NW_003571056.1", "BestRefSeq", 812596,
                                                          indel + self.EXCEPTION, cdna_match=True))
        build = transcripts["NM_012314.3"]["genome_builds"]["GRCh37"]
        self.assertEqual(build["exons"][-1][4], 138)
        self.assertFalse(parser.unknown_gaps_alignments)
