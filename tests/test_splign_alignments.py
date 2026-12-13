import os
import unittest
from inspect import getsourcefile

from generate_transcript_data.splign_alignments import read_splign, choose_alignment, build_alignment, \
    alignment_stats

THIS_FILE_DIR = os.path.dirname(os.path.abspath(getsourcefile(lambda: 0)))
SPLIGN_FILENAME = os.path.join(THIS_FILE_DIR, "test_data", "splign", "NM_002983.1__NC_000017.11.splign")


class TestSplignAlignments(unittest.TestCase):
    """ NM_002983.1 (CCL3) aligns to CCL3 and, less well, to a paralogue about 107kb away """

    def setUp(self):
        contig, compartments = read_splign(SPLIGN_FILENAME)
        self.compartments_by_contig = {contig: compartments}

    def _choose(self, locus_start, locus_end):
        job = {"contig": "NC_000017.11", "locus_start": locus_start, "locus_end": locus_end}
        return choose_alignment([job], self.compartments_by_contig, 776)

    def test_alignment_at_locus(self):
        contig, compartment = self._choose(36080000, 36100000)
        self.assertEqual(contig, "NC_000017.11")
        # VariantValidator's splign alignment (UTA CIGAR 75=1X55=1I33=1D322=1D1=1X15= on the last exon)
        expected = {"strand": "-", "start": 36088258, "stop": 36090141,
                    "exons": [[36088258, 36088762, 2, 272, 776, "M131 D1 M33 I1 M322 I1 M17"],
                              [36089182, 36089297, 1, 157, 271, None],
                              [36089985, 36090141, 0, 1, 156, None]]}
        self.assertEqual(build_alignment(compartment), expected)
        # 2 substitutions and 3 indels on the last exon
        expected_stats = {"num_mismatch": 2, "gap_count": 3, "pct_identity_gap": 99.3565, "pct_coverage": 100}
        self.assertEqual(alignment_stats(compartment, 776), expected_stats)

    def test_paralogue_at_locus_is_ambiguous(self):
        with self.assertRaises(ValueError) as cm:
            self._choose(36080000, 36200000)
        self.assertEqual(cm.exception.args[0], "ambiguous")

    def test_nothing_at_locus(self):
        with self.assertRaises(ValueError) as cm:
            self._choose(30000000, 30100000)
        self.assertEqual(cm.exception.args[0], "not_at_locus")
