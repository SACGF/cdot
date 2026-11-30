""" #255 - Ensembl scaffold (GenBank accession) and patch ('CHR_' name) contigs are converted to RefSeq """
import unittest

from tests.test_alt_alignments import _make_provider


class TestEnsemblScaffolds(unittest.TestCase):
    def test_get_tx_exons(self):
        hdp = _make_provider(["ensembl_test.GRCh38.116.scaffolds.gtf.json"])
        for tx_ac, alt_ac in [("ENST00000900002.1", "NT_187361.1"),  # KI270706.1
                              ("ENST00000900003.1", "NT_187515.1")]:  # CHR_HSCHR1_1_CTG3
            exons = hdp.get_tx_exons(tx_ac, alt_ac, "splign")
            self.assertEqual([e["alt_start_i"] for e in exons], [1000, 2000])
