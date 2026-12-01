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
from generate_transcript_data.refseqgene import add_refseqgene, get_refseqgene_alignment, read_lrg_refseqgene, \
    read_refseqgene_alignments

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
    transcripts, genes = _load_transcripts()
    refseqgene = add_refseqgene(transcripts, "GRCh38", LRG_REFSEQGENE, ALIGNMENTS)
    return {"cdot_version": JSON_SCHEMA_VERSION, "genome_builds": ["GRCh38"],
            "transcripts": transcripts, "genes": genes, "refseqgene": refseqgene}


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
        data = _make_cdot_data()
        self.assertEqual(data["refseqgene"][BRCA1_NG], {
            "lrg": "LRG_292",
            "genome_builds": {"GRCh38": [{"contig": "NC_000017.11", "start": 43024294, "stop": 43217981,
                                          "strand": "-", "gap": "M177885 I1 M344 D1 M2289 I2 M13168"}]},
        })
        peg10 = data["transcripts"][PEG10]
        self.assertEqual((peg10["lrg"], peg10["lrg_protein"]), ("LRG_1097t3", "LRG_1097p3"))

        # BRCA1 is on the - strand of chr17, and so on the + strand of the NG_ (checked against the sequences)
        build_data = data["transcripts"][BRCA1]["genome_builds"]["GRCh38"]
        [ng_alignment] = build_data["alt_alignments"][BRCA1_NG]
        self.assertEqual(ng_alignment["strand"], "+")
        self.assertEqual(ng_alignment["exons"][0], [92619, 92713, 0, 1, 94, None])
        self.assertEqual(ng_alignment["exons"][-1], [172181, 173689, 22, 5581, 7088, None])
        self.assertEqual((ng_alignment["cds_start"], ng_alignment["cds_end"]), (93887, 172306))
        self.assertEqual((ng_alignment["start"], ng_alignment["stop"]), (92619, 173689))
        self.assertEqual(len(ng_alignment["exons"]), len(build_data["exons"]))

        # Not inside a placement
        self.assertNotIn("alt_alignments", data["transcripts"]["NM_015120.4"]["genome_builds"]["GRCh38"])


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
        # An exon with its own gap across an NG_ gap is not converted
        alignment["exons"][1][5] = "M10 I1 M389"
        self.assertIsNone(get_refseqgene_alignment(placement, alignment))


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
                  "--refseqgene-alignments", ALIGNMENTS, "--output", merged_filename)
        combined_filename = self._path("combined.json.gz")
        self._run("combine_builds", f"--grch38={merged_filename}", "--output", combined_filename)

        for filename in [merged_filename, combined_filename]:
            with gzip.open(filename) as f:
                data = json.load(f)
            self.assertEqual(data["refseqgene"][PEG10_NG]["lrg"], "LRG_1097")
            self.assertEqual(data["transcripts"][PEG10]["lrg"], "LRG_1097t3")
            self.assertIn(BRCA1_NG, data["transcripts"][BRCA1]["genome_builds"]["GRCh38"]["alt_alignments"])


class TestRefSeqGeneDataProvider(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.hdp = JSONDataProvider([io.BytesIO(json.dumps(_make_cdot_data()).encode())])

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
        hdp = JSONDataProvider([io.BytesIO(json.dumps(_make_cdot_data()).encode())], seqfetcher=seqfetcher)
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
        data = _make_cdot_data()
        transcripts = data["transcripts"]
        transcripts["LRG_1097t3"] = transcripts[PEG10]
        refseqgene = {ng: dict(rsg, accession=ng) for ng, rsg in data["refseqgene"].items()}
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
