""" #251 - A transcript with more than one alignment on a build (PAR chrY, alt loci, twice on one contig) """
import io
import json
import os
import unittest

from hgvs.exceptions import HGVSDataNotAvailableError

from cdot import models
from cdot.hgvs.dataproviders import JSONDataProvider
from generate_transcript_data.cdot_json import get_gene_extents
from generate_transcript_data.json_schema_version import JSON_SCHEMA_VERSION

GOLDEN_DIR = os.path.join(os.path.dirname(__file__), "test_data", "gff_parser_golden")
CHRX, CHRY, CHR1 = "NC_000023.11", "NC_000024.10", "NC_000001.11"
PARX = "NM_900001.1"  # Synthetic, on X and Y
CAPN8 = "NM_001143962.1"  # Twice on chr1: 223541608-223558167 (primary) and 223609152-223665734


def _make_provider(goldens=("refseq_test.par_and_unplaced_codon.gff.json", "refseq_test.GRCh38.106.CAPN8.gff.json")):
    """ JSONDataProvider for GRCh38 golden parser outputs """
    transcripts = {}
    genes = {}
    for golden in goldens:
        with open(os.path.join(GOLDEN_DIR, golden)) as f:
            data = json.load(f)
        transcripts.update(data["transcripts"])
        genes.update(data["genes"])
    cdot_data = {"cdot_version": JSON_SCHEMA_VERSION, "genome_builds": ["GRCh38"],
                 "transcripts": transcripts, "genes": genes}
    return JSONDataProvider([io.BytesIO(json.dumps(cdot_data).encode())])


class TestAltAlignments(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.hdp = _make_provider()

    def test_get_tx_exons(self):
        x_exons = self.hdp.get_tx_exons(PARX, CHRX, "splign")
        self.assertEqual([e["alt_start_i"] for e in x_exons], [1000, 2000, 3000])
        y_exons = self.hdp.get_tx_exons(PARX, CHRY, "splign")
        self.assertEqual([e["alt_start_i"] for e in y_exons], [5000, 6000, 7000])
        self.assertEqual({e["alt_ac"] for e in y_exons}, {CHRY})
        self.assertEqual([e["tx_start_i"] for e in y_exons], [e["tx_start_i"] for e in x_exons])
        with self.assertRaises(HGVSDataNotAvailableError):
            self.hdp.get_tx_exons(PARX, CHR1, "splign")

    def test_get_tx_exons_twice_on_contig(self):
        """ Only the primary alignment can be asked for on its contig """
        exons = self.hdp.get_tx_exons(CAPN8, CHR1, "splign")
        self.assertEqual(exons[0]["alt_start_i"], 223541608)

    def test_get_tx_exons_alt_locus(self):
        exons = self.hdp.get_tx_exons("NR_900003.1", "NT_187361.1", "splign")
        self.assertEqual([e["alt_start_i"] for e in exons], [500, 800])

    def test_get_tx_info(self):
        self.assertEqual(self.hdp.get_tx_info(PARX, CHRY, "splign")["alt_ac"], CHRY)
        with self.assertRaises(HGVSDataNotAvailableError):
            self.hdp.get_tx_info(PARX, CHR1, "splign")

    def test_get_tx_mapping_options(self):
        self.assertEqual([mo["alt_ac"] for mo in self.hdp.get_tx_mapping_options(PARX)], [CHRX, CHRY])
        self.assertEqual([mo["alt_ac"] for mo in self.hdp.get_tx_mapping_options(CAPN8)], [CHR1])

    def test_get_tx_for_gene(self):
        self.assertEqual([tx["alt_ac"] for tx in self.hdp.get_tx_for_gene("PARX")], [CHRX, CHRY])
        self.assertEqual([tx["alt_ac"] for tx in self.hdp.get_tx_for_gene("CAPN8")], [CHR1])

    def test_get_tx_for_region(self):
        [tx] = self.hdp.get_tx_for_region(CHRY, "splign", 6000, 6050)
        self.assertEqual((tx["tx_ac"], tx["start_i"], tx["end_i"]), (PARX, 5000, 7100))
        self.assertEqual(self.hdp.get_tx_for_region(CHRY, "splign", 1000, 1100), [])

    def test_get_tx_for_region_twice_on_contig(self):
        """ The region query reports the copy that overlaps """
        [tx] = self.hdp.get_tx_for_region(CHR1, "splign", 223620000, 223620100)
        self.assertEqual((tx["tx_ac"], tx["start_i"], tx["end_i"]), (CAPN8, 223609152, 223665734))
        txs = self.hdp.get_tx_for_region(CHR1, "splign", 223550000, 223610000)
        self.assertEqual([(tx["start_i"], tx["end_i"]) for tx in txs],
                         [(223541608, 223558167), (223609152, 223665734)])

    def test_get_gene_extents(self):
        """ #246 - one extent per contig, including alt_alignments, a gene twice on a contig gets one """
        extents = get_gene_extents(self.hdp.transcripts)
        self.assertEqual(extents["90001"]["GRCh38"], [
            {"contig": CHRX, "strand": "+", "start": 1000, "stop": 3100},
            {"contig": CHRY, "strand": "+", "start": 5000, "stop": 7100}])
        self.assertEqual(extents["388743"]["GRCh38"], [
            {"contig": CHR1, "strand": "-", "start": 223541608, "stop": 223665734}])

    def test_get_span_without_start_stop(self):
        """ #246 - files without start/stop use the exons """
        alignment = {"strand": "+", "exons": [[100, 200, 0, 1, 100, None], [300, 400, 1, 101, 200, None]]}
        self.assertEqual(models.get_span(alignment), (100, 400))
        self.assertEqual(models.get_span(alignment | {"start": 90, "stop": 410}), (90, 410))


if __name__ == "__main__":
    unittest.main()
