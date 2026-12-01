""" #255 - Ensembl scaffold (GenBank accession) and patch ('CHR_' name) contigs are converted to RefSeq
    #265 - Ensembl patch coordinates (chromosome-like) are converted to scaffold coordinates """
import unittest

from hgvs.exceptions import HGVSDataNotAvailableError

from generate_transcript_data.alt_scaffold_placement import get_ensembl_patch_placements
from tests.test_alt_alignments import _make_provider


class TestEnsemblScaffolds(unittest.TestCase):
    def test_get_tx_exons(self):
        hdp = _make_provider(["ensembl_test.GRCh38.116.scaffolds.gtf.json"])
        for tx_ac, alt_ac, alt_strand in [("ENST00000900002.1", "NT_187361.1", 1),  # KI270706.1
                                          ("ENST00000900003.1", "NT_187515.1", 1),  # CHR_HSCHR1_1_CTG3
                                          ("ENST00000900004.1", "NT_187690.1", -1)]:  # CHR_HSCHR3_7_CTG3, reversed
            exons = hdp.get_tx_exons(tx_ac, alt_ac, "splign")
            self.assertEqual(sorted(e["alt_start_i"] for e in exons), [1000, 2000])
            self.assertEqual({e["alt_strand"] for e in exons}, {alt_strand})

    def test_off_scaffold_alignment_discarded(self):
        hdp = _make_provider(["ensembl_test.GRCh38.116.scaffolds.gtf.json"])
        with self.assertRaises(HGVSDataNotAvailableError):
            hdp.get_tx_info("ENST00000900005.1", "NT_187515.1", "splign")


class TestScaffoldPlacement(unittest.TestCase):
    def test_forward(self):
        placement = get_ensembl_patch_placements("GRCh38")["CHR_HSCHR6_MHC_QBL_CTG1"]
        self.assertEqual(placement.accession, "NT_167248.2")
        # 1-based chr6 28,734,408 (parent_start) is base 1 of the scaffold
        self.assertEqual(placement.to_scaffold(28734407, 28734410, "-"), (0, 3, "-"))

    def test_reverse(self):
        placement = get_ensembl_patch_placements("GRCh38")["CHR_HSCHR3_7_CTG3"]
        self.assertEqual(placement.accession, "NT_187690.1")
        # parent_start is the last base of the scaffold, on the other strand
        start, end, strand = placement.to_scaffold(195629503, 195629504, "+")
        self.assertEqual((start, end, strand), (placement.length - 1, placement.length, "-"))
        self.assertTrue(placement.contains(start, end))
        self.assertFalse(placement.contains(start, end + 1))

    def test_grch37(self):
        placement = get_ensembl_patch_placements("GRCh37")["CHR_HSCHR6_MHC_COX_CTG1"]
        self.assertEqual(placement.accession, "NT_113891.2")

    def test_no_placement_file(self):
        self.assertEqual(get_ensembl_patch_placements("T2T-CHM13v2.0"), {})
