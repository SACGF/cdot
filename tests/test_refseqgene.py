""" #259 - RefSeqGene (NG_) alignments and LRG names """
import gzip
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import hgvs.parser
from hgvs.exceptions import HGVSDataNotAvailableError
from hgvs.variantmapper import VariantMapper

from cdot.hgvs.dataproviders import JSONDataProvider, RESTDataProvider
from generate_transcript_data.json_schema_version import JSON_SCHEMA_VERSION
from generate_transcript_data.refseqgene import add_lrg, add_refseqgene, get_refseqgene_alignment, \
    move_refseqgene_alignments, read_lrg_refseqgene, read_refseqgene_alignments, read_refseqgene_placements, read_repeat_gaps, resolve_refseqgene_repeat_gaps, \
    use_least_gapped_refseqgene_alignments, write_repeat_gaps

TEST_DATA_DIR = os.path.join(os.path.dirname(__file__), "test_data")
GOLDEN_DIR = os.path.join(TEST_DATA_DIR, "gff_parser_golden")
LRG_REFSEQGENE = os.path.join(TEST_DATA_DIR, "refseqgene", "LRG_RefSeqGene")
ALIGNMENTS = os.path.join(TEST_DATA_DIR, "refseqgene", "GRCh38_refseqgene_alignments.gff3")
GOLDENS = ["refseq_test.GRCh38.p14_genomic.RS_2023_03.gff.json", "refseq_test.RS_2025_08.ribosomal_slippage.gff.json"]
REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CDOT_JSON = os.path.join(REPO_DIR, "generate_transcript_data", "cdot_json.py")

BRCA1 = "NM_007294.4"  # On NG_005905.2, which is on the - strand of chr17 with gaps
BRCA1_NG = "NG_005905.2"
PEG10 = "NM_015068.3"  # LRG_1097t3
PEG10_NG = "NG_011340.1"
CHR7 = "NC_000007.14"


def _load_transcripts():
    transcripts = {}
    genes = {}
    for golden in GOLDENS:
        with open(os.path.join(GOLDEN_DIR, golden)) as f:
            data = json.load(f)
        transcripts.update(data["transcripts"])
        genes.update(data["genes"])
    return transcripts, genes


def _make_cdot_data():
    """ (main file, RefSeqGene file) data """
    transcripts, genes = _load_transcripts()
    add_lrg(transcripts, LRG_REFSEQGENE)
    refseqgene = add_refseqgene(transcripts, {"GRCh38": [ALIGNMENTS]}, LRG_REFSEQGENE)
    move_refseqgene_alignments(transcripts, refseqgene)
    main = {"cdot_version": JSON_SCHEMA_VERSION, "genome_builds": ["GRCh38"], "transcripts": transcripts,
            "genes": genes}
    refseqgene_file = {"cdot_version": JSON_SCHEMA_VERSION, "genome_builds": ["GRCh38"], "transcripts": {},
                       "refseqgene": refseqgene}
    return main, refseqgene_file


def _json_files(*data):
    return [io.BytesIO(json.dumps(d).encode()) for d in data]


class TestRefSeqGeneData(unittest.TestCase):
    def test_read_lrg_refseqgene(self):
        transcript_lrg, refseqgene_lrg = read_lrg_refseqgene(LRG_REFSEQGENE)
        self.assertEqual(transcript_lrg[PEG10], {"lrg": "LRG_1097t3", "lrg_protein": "LRG_1097p3"})
        self.assertEqual(transcript_lrg["NM_007294.3"], {"lrg": "LRG_292t1", "lrg_protein": "LRG_292p1"})
        self.assertNotIn(BRCA1, transcript_lrg)  # Aligned to the LRG, not one of its transcripts
        # UGT1A1 rows list 3 NG_s for LRG_733, its own is the one with its transcript
        self.assertEqual({ng: lrg for ng, lrg in refseqgene_lrg.items() if lrg == "LRG_733"},
                         {"NG_033238.1": "LRG_733"})

    def test_add_refseqgene(self):
        data, refseqgene_data = _make_cdot_data()
        brca1_refseqgene = refseqgene_data["refseqgene"][BRCA1_NG]
        self.assertEqual(brca1_refseqgene["lrg"], "LRG_292")
        self.assertEqual(brca1_refseqgene["genome_builds"],
                         {"GRCh38": [{"contig": "NC_000017.11", "start": 43024294, "stop": 43217981,
                                      "strand": "-", "gap": "M177885 I1 M344 D1 M2289 I2 M13168"}]})
        peg10 = data["transcripts"][PEG10]
        self.assertEqual((peg10["lrg"], peg10["lrg_protein"]), ("LRG_1097t3", "LRG_1097p3"))

        # BRCA1 is on the - strand of chr17, and so on the + strand of the NG_ (checked against the sequences)
        build_data = data["transcripts"][BRCA1]["genome_builds"]["GRCh38"]
        self.assertNotIn("alt_alignments", build_data)  # #286 - NG_ alignments are only in the RefSeqGene file
        [ng_alignment] = brca1_refseqgene["transcripts"][BRCA1]
        self.assertEqual(ng_alignment["strand"], "+")
        self.assertEqual(ng_alignment["exons"][0], [92619, 92713, 0, 1, 94, None])
        self.assertEqual(ng_alignment["exons"][-1], [172181, 173689, 22, 5581, 7088, None])
        self.assertEqual((ng_alignment["cds_start"], ng_alignment["cds_end"]), (93887, 172306))
        self.assertEqual((ng_alignment["start"], ng_alignment["stop"]), (92619, 173689))
        self.assertEqual(len(ng_alignment["exons"]), len(build_data["exons"]))

        # Not inside a placement
        self.assertFalse(any("NM_015120.4" in rsg.get("transcripts", {})
                             for rsg in refseqgene_data["refseqgene"].values()))


    def test_move_refseqgene_alignments(self):
        """ #286 - NG_ alignments go to the RefSeqGene, other contigs stay. #293 - from the build whose alignment
            covers the most transcript bases, then has the fewest gapped bases, ties to the newest build """
        def ng_alignment(gap, transcript_end=100):
            return [{"strand": "+", "exons": [[100, 200, 0, 1, transcript_end, gap]]}]

        contig_alignment = [{"strand": "+", "exons": [[0, 100, 0, 1, 100, None]]}]
        grch38_tie = ng_alignment(None)
        transcripts = {"NM_000001.1": {"genome_builds": {
            "GRCh37": {"alt_alignments": {"NG_000001.1": ng_alignment("M50 I1 M49"), "NT_187361.1": contig_alignment,
                                          "NG_000003.1": ng_alignment("M50 I1 M49"),
                                          "NG_000004.1": ng_alignment(None)}},
            "GRCh38": {"alt_alignments": {"NG_000001.1": ng_alignment(None), "NG_000002.1": ng_alignment(None),
                                          "NG_000003.1": ng_alignment(None, transcript_end=60),
                                          "NG_000004.1": grch38_tie}},
        }}}
        refseqgene = {"NG_000001.1": {"lrg": "LRG_1"}}
        move_refseqgene_alignments(transcripts, refseqgene)
        self.assertEqual(refseqgene, {
            "NG_000001.1": {"lrg": "LRG_1", "transcripts": {"NM_000001.1": ng_alignment(None)}},  # Fewer gaps
            "NG_000002.1": {"transcripts": {"NM_000001.1": ng_alignment(None)}},
            "NG_000003.1": {"transcripts": {"NM_000001.1": ng_alignment("M50 I1 M49")}},  # More transcript bases
            "NG_000004.1": {"transcripts": {"NM_000001.1": ng_alignment(None)}},
        })
        # Tie goes to the newest build
        self.assertIs(refseqgene["NG_000004.1"]["transcripts"]["NM_000001.1"], grch38_tie)
        self.assertEqual(transcripts["NM_000001.1"]["genome_builds"],
                         {"GRCh37": {"alt_alignments": {"NT_187361.1": contig_alignment}}, "GRCh38": {}})

    def test_exon_across_refseqgene_gap(self):
        """ The NG_ gap becomes the exon's gap, in transcript order (checked against real cases eg PTEN) """
        with tempfile.NamedTemporaryFile("w", suffix=".gff3") as f:
            # chr 1000-1999 is NG_ 1-1000 (- strand), with 2 contig only bases then 1 NG_ only base
            f.write("NC_000001.11\tRefSeq\tmatch\t1001\t2000\t.\t+\t.\t"
                    "ID=1;Target=NG_000001.1 1 999 -;Gap=M500 D2 M300 I1 M198\n")
            f.flush()
            [placement] = read_refseqgene_alignments(f.name)
        alignment = {"strand": "+", "exons": [[1100, 1200, 0, 1, 100, None], [1450, 1850, 1, 101, 500, None]],
                     "cds_start": 1150, "cds_end": 1800}
        ng_alignment = get_refseqgene_alignment(placement, alignment)
        self.assertEqual(ng_alignment["strand"], "-")
        self.assertEqual(ng_alignment["exons"], [[150, 549, 1, 101, 500, "M50 I2 M300 D1 M48"],
                                                 [799, 899, 0, 1, 100, None]])
        self.assertEqual((ng_alignment["cds_start"], ng_alignment["cds_end"]), (201, 849))

    @staticmethod
    def _read_placement(target_strand):
        """ chr 1000-1999 on NG_ 1-995, 5 contig only bases at 1500-1504 """
        with tempfile.NamedTemporaryFile("w", suffix=".gff3") as f:
            f.write("NC_000001.11\tRefSeq\tmatch\t1001\t2000\t.\t+\t.\t"
                    f"ID=1;Target=NG_000001.1 1 995 {target_strand};Gap=M500 D5 M495\n")
            f.flush()
            [placement] = read_refseqgene_alignments(f.name)
        return placement

    def test_gapped_exon_across_refseqgene_gap(self):
        """ #273 - An exon with its own gap across an NG_ gap gets the two composed. Exon A (1100-1200, 1 transcript
            only base) is in a gapless part, exon B (1400-1600, 5 genome only bases at 1492-1496) is across the NG_
            gap. Gaps are in transcript order, so on the - strand they are reversed """
        alignments = {
            "+": [[1100, 1200, 0, 1, 101, "M40 I1 M60"], [1400, 1600, 1, 102, 296, "M92 D5 M103"]],
            "-": [[1400, 1600, 0, 1, 195, "M103 D5 M92"], [1100, 1200, 1, 196, 296, "M60 I1 M40"]],
        }
        expected_gap_b = {"+": "M92 D5 M3 I5 M95", "-": "M95 I5 M3 D5 M92"}
        expected_range_a = {"+": [100, 200], "-": [795, 895]}  # By placement strand
        for transcript_strand, exons in alignments.items():
            for placement_strand in ["+", "-"]:
                ng_alignment = get_refseqgene_alignment(self._read_placement(placement_strand),
                                                        {"strand": transcript_strand, "exons": exons})
                exon_a, exon_b = exons if transcript_strand == "+" else exons[::-1]
                expected = sorted([[*expected_range_a[placement_strand], *exon_a[2:]],
                                   [400, 595, *exon_b[2:5], expected_gap_b[transcript_strand]]])
                self.assertEqual(ng_alignment["exons"], expected, f"{transcript_strand=} {placement_strand=}")
                expected_strand = "+" if transcript_strand == placement_strand else "-"
                self.assertEqual(ng_alignment["strand"], expected_strand)

    def test_cancelling_gaps(self):
        """ #278 - A transcript only base next to an NG_ only base is a match """
        with tempfile.NamedTemporaryFile("w", suffix=".gff3") as f:
            f.write("NC_000001.11\tRefSeq\tmatch\t1001\t2000\t.\t+\t.\t"
                    "ID=1;Target=NG_000001.1 1 1001 +;Gap=M550 I1 M450\n")
            f.flush()
            [placement] = read_refseqgene_alignments(f.name)
        alignment = {"strand": "+", "exons": [[1500, 1600, 0, 1, 101, "M50 I1 M50"]]}
        ng_alignment = get_refseqgene_alignment(placement, alignment)
        self.assertEqual(ng_alignment["exons"], [[500, 601, 0, 1, 101, None]])

    def test_use_least_gapped_refseqgene_alignments(self):
        """ #278 - Every build gets the NG_ alignment with the fewest gapped bases, ties go to the newest build """
        def ng_alignment(gap):
            return [{"strand": "+", "exons": [[100, 200, 0, 1, 100, gap]]}]

        contig_alignment = [{"contig": "NT_187361.1", "exons": [[0, 100, 0, 1, 100, "M50 I1 M49"]]}]
        genome_builds = {
            "GRCh37": {"alt_alignments": {"NG_000001.1": ng_alignment("M50 I1 M3 D1 M46"),
                                          "NG_000002.1": ng_alignment("M50 I1 M49"),
                                          "NT_187361.1": contig_alignment}},
            "GRCh38": {"alt_alignments": {"NG_000001.1": ng_alignment(None),
                                          "NG_000002.1": ng_alignment("M50 D1 M50")}},
            "T2T-CHM13v2.0": {},
        }
        use_least_gapped_refseqgene_alignments(genome_builds)
        for build in ["GRCh37", "GRCh38"]:
            alt_alignments = genome_builds[build]["alt_alignments"]
            self.assertEqual(alt_alignments["NG_000001.1"], ng_alignment(None))
            self.assertEqual(alt_alignments["NG_000002.1"], ng_alignment("M50 D1 M50"))
        self.assertEqual(genome_builds["GRCh37"]["alt_alignments"]["NT_187361.1"], contig_alignment)
        self.assertEqual(genome_builds["T2T-CHM13v2.0"], {})

    def test_least_gapped_needs_same_transcript_coordinates(self):
        """ #284 - An NG_ alignment is only replaced by one with the same transcript coordinates """
        grch37 = [{"strand": "+", "exons": [[100, 200, 0, 1, 101, "M50 I1 M50"], [300, 400, 1, 102, 201, None]]}]
        grch38 = [{"strand": "+", "exons": [[100, 200, 0, 1, 100, None], [300, 400, 1, 101, 200, None]]}]
        genome_builds = {"GRCh37": {"alt_alignments": {"NG_000001.1": grch37}},
                         "GRCh38": {"alt_alignments": {"NG_000001.1": grch38}}}
        use_least_gapped_refseqgene_alignments(genome_builds)
        self.assertIs(genome_builds["GRCh37"]["alt_alignments"]["NG_000001.1"], grch37)
        self.assertIs(genome_builds["GRCh38"]["alt_alignments"]["NG_000001.1"], grch38)

    def _resolve_repeat_gaps(self, strand, gap, transcript_sequence, ng_sequence, comparisons=None):
        """ An NG_ alignment of a 1 exon transcript on NG_000001.1 bases 100-112 """
        exon = [100, 112, 0, 1, len(transcript_sequence), gap]
        transcripts = {"NM_000001.1": {"genome_builds": {"GRCh38": {"alt_alignments": {
            "NG_000001.1": [{"strand": strand, "exons": [exon]}]}}}}}
        sequences = {"NM_000001.1": transcript_sequence, "NG_000001.1": "N" * 100 + ng_sequence}

        def fetch_sequence(accession, start, end):
            return sequences[accession][start:end]

        resolve_refseqgene_repeat_gaps(transcripts, {} if comparisons is None else comparisons, fetch_sequence)
        return exon[5]

    def test_repeat_gaps(self):
        """ #280 - I n M k D n is a match where the transcript and NG_ have the same bases over it """
        gap = "M2 I2 M3 D2 M3 I1 M2"
        transcript = "TT" + "CACAG" + "GGG" + "T" + "AA"
        self.assertEqual(self._resolve_repeat_gaps("+", gap, transcript, "TT" + "CACAG" + "GGGAA"), "M10 I1 M2")
        self.assertEqual(self._resolve_repeat_gaps("+", gap, transcript, "TT" + "CATAG" + "GGGAA"), gap)

    def test_repeat_gaps_minus_strand(self):
        """ #280 - Transcript on the - strand of the NG_, D first """
        transcript = "TT" + "CACAG" + "GGGAA"
        ng_sequence = "TTCCC" + "CTGTG" + "AA"  # Reverse complement of transcript
        self.assertIsNone(self._resolve_repeat_gaps("-", "M2 D2 M3 I2 M5", transcript, ng_sequence))

    def test_stored_repeat_gaps(self):
        """ #280 - Stored comparisons are used without fetching, new ones are added and written """
        comparisons = {}
        transcript = "TT" + "CACAG" + "GGGAA"
        self._resolve_repeat_gaps("+", "M2 I2 M3 D2 M5", transcript, "TT" + "CACAG" + "GGGAA", comparisons)
        key = (("NM_000001.1", 2, 7), ("NG_000001.1", 102, 107), "+")
        self.assertEqual(comparisons, {key: True})
        with tempfile.TemporaryDirectory() as tmp_dir:
            filename = os.path.join(tmp_dir, "repeat_gaps.tsv.gz")
            self.assertEqual(read_repeat_gaps(filename), {})
            write_repeat_gaps(filename, comparisons)
            stored = read_repeat_gaps(filename)
        self.assertEqual(stored, comparisons)
        # Stored result wins over the (different) sequence, no fetch
        self.assertIsNone(self._resolve_repeat_gaps("+", "M2 I2 M3 D2 M5", "", "", stored))

    def test_read_refseqgene_placements(self):
        """ #274 - Files are listed oldest first, each NG_ version's placements are from the newest file with it """
        rows = {
            "old": [("NC_000001.11", 1001, 2000, "NG_000001.1"), ("NC_000001.11", 5001, 6000, "NG_000002.1"),
                    ("NT_187361.1", 101, 1100, "NG_000002.1")],
            "new": [("NC_000001.11", 1101, 2100, "NG_000001.1")],
        }
        filenames = []
        with tempfile.TemporaryDirectory() as tmp_dir:
            for name, file_rows in rows.items():
                filenames.append(filename := os.path.join(tmp_dir, f"{name}.gff3"))
                with open(filename, "w") as f:
                    for contig, start, end, refseqgene in file_rows:
                        f.write(f"{contig}\tRefSeq\tmatch\t{start}\t{end}\t.\t+\t.\t"
                                f"ID=1;Target={refseqgene} 1 1000 +\n")
            placements = read_refseqgene_placements(filenames)
        self.assertEqual([(p.contig, p.start) for p in placements["NG_000001.1"]], [("NC_000001.11", 1100)])
        self.assertEqual([(p.contig, p.start) for p in placements["NG_000002.1"]],
                         [("NC_000001.11", 5000), ("NT_187361.1", 100)])

    def test_exon_edge_in_refseqgene_gap(self):
        """ #273 - Transcript bases at the end of an exon that aren't on the NG_ are left out of the exon """
        placement = self._read_placement("+")
        for strand, expected_cds in [("+", [4, 98]), ("-", [1, 95])]:
            ng_alignment = get_refseqgene_alignment(placement, {"strand": strand,
                                                                "exons": [[1502, 1600, 0, 1, 98, None]]})
            self.assertEqual(ng_alignment["exons"], [[500, 595, 0, *expected_cds, None]])
        # Nothing on the NG_
        self.assertIsNone(get_refseqgene_alignment(placement, {"strand": "+", "exons": [[1501, 1504, 0, 1, 3, None]]}))


class TestRefSeqGeneMerge(unittest.TestCase):
    def setUp(self):
        self.tmp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp_dir.cleanup()

    def _path(self, filename):
        return os.path.join(self.tmp_dir.name, filename)

    def _run(self, *args):
        subprocess.run([sys.executable, CDOT_JSON, *args], env=dict(os.environ, PYTHONPATH=REPO_DIR),
                       check=True, capture_output=True)

    def test_merge_historical_and_combine_builds(self):
        transcripts, genes = _load_transcripts()
        input_filename = self._path("input.json.gz")
        with gzip.open(input_filename, "wt") as f:
            json.dump({"genome_builds": ["GRCh38"], "transcripts": transcripts, "genes": genes}, f)
        merged_filename = self._path("merged.json.gz")
        self._run("merge_historical", input_filename, "--genome-build=GRCh38", "--lrg-refseqgene", LRG_REFSEQGENE,
                  "--output", merged_filename)
        combined_filename = self._path("combined.json.gz")
        refseqgene_filename = self._path("refseqgene.json.gz")
        self._run("combine_builds", f"--grch38={merged_filename}", "--grch38-refseqgene-alignments", ALIGNMENTS,
                  "--lrg-refseqgene", LRG_REFSEQGENE, "--refseqgene-output", refseqgene_filename,
                  "--output", combined_filename)

        # #286 - The main files have the LRG names, but no RefSeqGene data
        for filename in [merged_filename, combined_filename]:
            with gzip.open(filename) as f:
                data = json.load(f)
            self.assertNotIn("refseqgene", data)
            self.assertEqual(data["transcripts"][PEG10]["lrg"], "LRG_1097t3")
            self.assertNotIn("NG_", json.dumps(data["transcripts"]) + json.dumps(data["genes"]))

        with gzip.open(refseqgene_filename) as f:
            refseqgene_data = json.load(f)
        self.assertEqual(refseqgene_data["genome_builds"], ["GRCh38"])
        self.assertEqual(refseqgene_data["transcripts"], {})
        self.assertEqual(refseqgene_data["refseqgene"][PEG10_NG]["lrg"], "LRG_1097")
        self.assertIn(BRCA1, refseqgene_data["refseqgene"][BRCA1_NG]["transcripts"])

        for filenames in [[combined_filename, refseqgene_filename], [refseqgene_filename, combined_filename]]:
            hdp = JSONDataProvider(filenames)
            self.assertEqual(len(hdp.get_tx_exons(BRCA1, "LRG_292", "splign")), 23)


class TestRefSeqGeneDataProvider(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.hdp = JSONDataProvider(_json_files(*_make_cdot_data()))

    def test_lrg_transcript(self):
        self.assertEqual(self.hdp.get_transcript("LRG_1097t3")["id"], PEG10)
        self.assertEqual(self.hdp.get_tx_exons("LRG_1097t3", CHR7, "splign"),
                         [dict(e, tx_ac="LRG_1097t3") for e in self.hdp.get_tx_exons(PEG10, CHR7, "splign")])
        self.assertEqual(self.hdp.get_tx_info("LRG_1097t3", CHR7, "splign")["tx_ac"], "LRG_1097t3")
        self.assertEqual(self.hdp.get_pro_ac_for_tx_ac("LRG_1097t3"), "LRG_1097p3")
        self.assertEqual(self.hdp.get_pro_ac_for_tx_ac(PEG10), "NP_055883.2")

    def test_get_seq(self):
        """ LRG sequences are fetched by their RefSeq accession """
        seqfetcher = mock.Mock()
        hdp = JSONDataProvider(_json_files(*_make_cdot_data()), seqfetcher=seqfetcher)
        hdp.get_seq("LRG_1097t3")
        seqfetcher.fetch_seq.assert_called_with(PEG10, None, None)
        hdp.get_seq("LRG_292", 0, 10)
        seqfetcher.fetch_seq.assert_called_with(BRCA1_NG, 0, 10)

    def test_refseqgene_contig(self):
        exons = self.hdp.get_tx_exons(BRCA1, BRCA1_NG, "splign")
        self.assertEqual({e["alt_strand"] for e in exons}, {1})
        # LRG genomic coordinates are the NG_'s
        self.assertEqual([e["alt_start_i"] for e in self.hdp.get_tx_exons(BRCA1, "LRG_292", "splign")],
                         [e["alt_start_i"] for e in exons])
        self.assertEqual([mo["alt_ac"] for mo in self.hdp.get_tx_mapping_options(PEG10)], [CHR7, PEG10_NG])
        [tx] = self.hdp.get_tx_for_region(PEG10_NG, "splign", 6000, 6100)
        self.assertEqual((tx["tx_ac"], tx["alt_ac"], tx["start_i"], tx["end_i"]), (PEG10, PEG10_NG, 5000, 18371))
        [tx] = self.hdp.get_tx_for_region("LRG_1097", "splign", 6000, 6100)
        self.assertEqual(tx["alt_ac"], "LRG_1097")

    def test_file_order(self):
        """ #287 - The RefSeqGene file can come before the transcripts """
        main, refseqgene_data = _make_cdot_data()
        hdp = JSONDataProvider(_json_files(refseqgene_data, main))
        for tx_ac, alt_ac in [(BRCA1, BRCA1_NG), (BRCA1, "LRG_292"), (PEG10, PEG10_NG)]:
            self.assertEqual(hdp.get_tx_exons(tx_ac, alt_ac, "splign"), self.hdp.get_tx_exons(tx_ac, alt_ac, "splign"))
        self.assertEqual(hdp.get_tx_mapping_options(PEG10), self.hdp.get_tx_mapping_options(PEG10))
        self.assertEqual(hdp.get_tx_for_region(PEG10_NG, "splign", 6000, 6100),
                         self.hdp.get_tx_for_region(PEG10_NG, "splign", 6000, 6100))
        self.assertEqual(list(hdp.assembly_maps), ["GRCh38"])

    def test_without_refseqgene_file(self):
        """ #287 - NG_ and LRG contigs aren't available without the RefSeqGene file """
        main, _refseqgene_data = _make_cdot_data()
        hdp = JSONDataProvider(_json_files(main))
        for alt_ac in [BRCA1_NG, "LRG_292"]:
            with self.assertRaises(HGVSDataNotAvailableError):
                hdp.get_tx_exons(BRCA1, alt_ac, "splign")
        self.assertEqual([mo["alt_ac"] for mo in hdp.get_tx_mapping_options(PEG10)], [CHR7])
        self.assertEqual(hdp.get_tx_info("LRG_1097t3", CHR7, "splign")["tx_ac"], "LRG_1097t3")

    def test_c_to_g(self):
        """ The same c. maps to the genome and to the NG_ at the same base (checked against the sequences) """
        hp = hgvs.parser.Parser()
        vm = VariantMapper(self.hdp, replace_reference=False, prevalidation_level=None)
        for c_hgvs, contig, expected in [
            ("LRG_1097t3:c.100G>A", CHR7, "NC_000007.14:g.94663656G>A"),
            ("LRG_1097t3:c.100G>A", PEG10_NG, "NG_011340.1:g.12332G>A"),
            ("NM_007294.4:c.100C>T", "NC_000017.11", "NC_000017.11:g.43115760G>A"),
            ("NM_007294.4:c.100C>T", "LRG_292", "LRG_292:g.102224C>T"),
        ]:
            self.assertEqual(str(vm.c_to_g(hp.parse_hgvs_variant(c_hgvs), contig)), expected)


class TestRefSeqGeneRESTDataProvider(unittest.TestCase):
    """ #263 - Serves the URLs a cdot REST server would, from the same data """
    def setUp(self):
        data, refseqgene_data = _make_cdot_data()
        transcripts = data["transcripts"]
        transcripts["LRG_1097t3"] = transcripts[PEG10]
        # The server merges the RefSeqGene file into the transcripts, as JSONDataProvider does
        for ng, rsg in refseqgene_data["refseqgene"].items():
            for transcript_accession, alignments in rsg.pop("transcripts", {}).items():
                build_data = transcripts[transcript_accession]["genome_builds"]["GRCh38"]
                build_data.setdefault("alt_alignments", {})[ng] = alignments
        refseqgene = {ng: dict(rsg, accession=ng) for ng, rsg in refseqgene_data["refseqgene"].items()}
        refseqgene.update({rsg["lrg"]: rsg for rsg in list(refseqgene.values())})
        urls = {f"/transcript/{ac}": transcript for ac, transcript in transcripts.items()}
        urls.update({f"/refseqgene/{ac}": rsg for ac, rsg in refseqgene.items()})
        urls["/capabilities"] = self.capabilities = {"features": ["lrg"], "data_version": "0.2.38"}

        self.seqfetcher = mock.Mock()
        self.hdp = RESTDataProvider(url="https://example.org", seqfetcher=self.seqfetcher)
        self.requested = []

        def _get_from_url(url):
            self.requested.append(url)
            return urls.get(url.removeprefix(self.hdp.url))

        self.hdp._get_from_url = _get_from_url

    def test_lrg_transcript(self):
        self.assertEqual(self.hdp.get_tx_info("LRG_1097t3", CHR7, "splign")["tx_ac"], "LRG_1097t3")
        self.assertEqual(self.hdp.get_pro_ac_for_tx_ac("LRG_1097t3"), "LRG_1097p3")

    def test_lrg_contig(self):
        exons = self.hdp.get_tx_exons(BRCA1, BRCA1_NG, "splign")
        self.assertEqual([e["alt_start_i"] for e in self.hdp.get_tx_exons(BRCA1, "LRG_292", "splign")],
                         [e["alt_start_i"] for e in exons])
        self.hdp.get_seq("LRG_292", 0, 10)
        self.seqfetcher.fetch_seq.assert_called_with(BRCA1_NG, 0, 10)
        hp = hgvs.parser.Parser()
        vm = VariantMapper(self.hdp, replace_reference=False, prevalidation_level=None)
        var_g = vm.c_to_g(hp.parse_hgvs_variant("NM_007294.4:c.100C>T"), "LRG_292")
        self.assertEqual(str(var_g), "LRG_292:g.102224C>T")

    def test_unknown_lrg_cached(self):
        self.assertIsNone(self.hdp._get_refseqgene_for_lrg("LRG_999999"))
        self.assertIsNone(self.hdp._get_refseqgene_for_lrg("LRG_999999"))
        self.assertEqual(self.requested.count("https://example.org/refseqgene/LRG_999999"), 1)

    def test_server_without_lrg(self):
        """ A clear error, rather than the LRG looking like it doesn't exist """
        for capabilities in [{}, {"features": [], "data_version": "0.2.38"}, {"features": ["lrg"], "data_version": "0.2.37"}]:
            self.capabilities.clear()
            self.capabilities.update(capabilities)
            self.hdp.__dict__.pop("capabilities", None)  # reset lazy
            with self.assertRaisesRegex(HGVSDataNotAvailableError, "does not support LRGs"):
                self.hdp.get_tx_info("LRG_1097t3", CHR7, "splign")
            with self.assertRaisesRegex(HGVSDataNotAvailableError, "does not support LRGs"):
                self.hdp.get_tx_exons(BRCA1, "LRG_292", "splign")
        self.assertIsNotNone(self.hdp.get_tx_info(PEG10, CHR7, "splign"))  # Non-LRG unaffected
