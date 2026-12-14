import gzip
import io
import json
import os
import tempfile
import unittest
from argparse import Namespace
from contextlib import redirect_stdout
from inspect import getsourcefile

from intervaltree import IntervalTree

from generate_transcript_data.splign_alignments import read_splign, choose_alignment, build_alignment, \
    alignment_stats, check_split_exons, check, read_cdot_alignments, par_copy, find_par_copy, Compartment, \
    SplignExon, bad_bases, ungapped_alignment_score, find_unplaced, _realign

THIS_FILE_DIR = os.path.dirname(os.path.abspath(getsourcefile(lambda: 0)))
SPLIGN_FILENAME = os.path.join(THIS_FILE_DIR, "test_data", "splign", "NM_002983.1__NC_000017.11.splign")


class TestSplignAlignments(unittest.TestCase):
    """ NM_002983.1 (CCL3) aligns to CCL3 and, less well, to a paralogue about 107kb away """

    def setUp(self):
        contig, compartments = read_splign(SPLIGN_FILENAME)
        self.compartments_by_contig = {contig: compartments}

    def _choose(self, locus_start, locus_end, gene_id=None, transcripts_by_contig=None):
        job = {"contig": "NC_000017.11", "locus_start": locus_start, "locus_end": locus_end}
        return choose_alignment([job], self.compartments_by_contig, 776, gene_id, transcripts_by_contig)

    @staticmethod
    def _transcripts_by_contig(gene_name, strand):
        # An exon overlapping CCL3's first exon
        tree = IntervalTree()
        tree.addi(36089900, 36090200, ({("gene_name", gene_name)}, strand, ((36089900, 36090200),)))
        return {"NC_000017.11": tree}

    def test_other_gene_at_alignment(self):
        with self.assertRaises(ValueError) as cm:
            self._choose(36080000, 36100000, {("gene_name", "CCL3")}, self._transcripts_by_contig("CCL3L3", "-"))
        self.assertEqual(cm.exception.args, ("other_gene", "CCL3L3"))

    def test_same_gene_or_other_strand_at_alignment(self):
        for gene_name, strand in [("CCL3", "-"), ("CCL3L3", "+")]:
            contig, _ = self._choose(36080000, 36100000, {("gene_name", "CCL3")},
                                     self._transcripts_by_contig(gene_name, strand))
            self.assertEqual(contig, "NC_000017.11")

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
        self.assertEqual(bad_bases(compartment, 776), 5)

    def test_paralogue_at_locus_is_ambiguous(self):
        with self.assertRaises(ValueError) as cm:
            self._choose(36080000, 36200000)
        self.assertEqual(cm.exception.args[0], "ambiguous")

    def test_nothing_at_locus(self):
        with self.assertRaises(ValueError) as cm:
            self._choose(30000000, 30100000)
        self.assertEqual(cm.exception.args[0], "not_at_locus")

    def test_split_exon(self):
        _, compartment = self._choose(36080000, 36100000)
        # CCL3's introns are canonical, so even an NCBI alignment with one exon doesn't refuse it
        check_split_exons(compartment, [[0, 0, 0, 1, 776, None]])
        compartment.exons[1].donor = "TT"
        check_split_exons(compartment, [[0, 0, 0, 1, 271, None], [0, 0, 1, 272, 776, None]])
        with self.assertRaises(ValueError) as cm:
            check_split_exons(compartment, [[0, 0, 0, 1, 776, None]])
        self.assertEqual(cm.exception.args[0], "split_exon")


class TestPseudoautosomal(unittest.TestCase):
    """ SHOX NM_000451.3 exon 1, GRCh37 chrX 585078-585337 and its chrY copy 535078-535337 """

    def test_par_copy(self):
        self.assertEqual(par_copy("NC_000023.10", 585078, 585337), ("NC_000024.9", 535078, 535337))
        self.assertEqual(par_copy("NC_000024.9", 535078, 535337), ("NC_000023.10", 585078, 585337))
        # XG crosses the end of PAR1, so has no chrY copy
        self.assertIsNone(par_copy("NC_000023.10", 2670092, 2734541))

    def test_chrx_primary_chry_copy(self):
        def compartment(start):
            return Compartment([SplignExon(1, 259, start, start + 259, "+", [("M", 259)])], [])

        chr_x, chr_y = compartment(585078), compartment(535078)
        compartments_by_contig = {"NC_000024.9": [chr_y], "NC_000023.10": [chr_x]}
        jobs = [{"contig": contig, "locus_start": c.start, "locus_end": c.end}
                for contig, (c,) in compartments_by_contig.items()]
        # The same sequence on both isn't ambiguous
        contig, best = choose_alignment(jobs, compartments_by_contig, 259)
        self.assertEqual((contig, best), ("NC_000023.10", chr_x))
        self.assertEqual(find_par_copy(contig, best, compartments_by_contig), ("NC_000024.9", chr_y))


class TestUngappedAlignmentScore(unittest.TestCase):
    GENOME = "ACGTACGTACGGA"

    def _score(self, sequence, strand="+", poly_a_length=0):
        alignment = {"strand": strand, "exons": [[0, 4, 0, 1, 4, None], [7, 13, 1, 5, 10, None]]}
        return ungapped_alignment_score("c", alignment, lambda contig, start, end: self.GENOME[start:end], sequence,
                                        poly_a_length)

    def test_substitution(self):
        # The exons place ACGT + TACGGA
        bad, stats = self._score("ACGTTACGCA")
        self.assertEqual(bad, 1)
        self.assertEqual(stats, {"num_mismatch": 1, "gap_count": 0, "pct_identity_gap": 90, "pct_coverage": 100})
        self.assertEqual(self._score("ACGTTACGGA"), (0, None))

    def test_unaligned_first_base(self):
        # An ungapped alignment of a transcript with an extra first base is wrong from there on
        bad, _stats = self._score("GACGTTACGG")
        self.assertEqual(bad, 8)

    def test_poly_a_and_minus_strand(self):
        # Reverse complements of ACGT and TACGGA, then a poly-A tail the exons don't cover
        self.assertEqual(self._score("ACGTTCCGTAAAAA", "-", poly_a_length=4), (0, None))
        bad, stats = self._score("ACGTTCCGTAAAAA", "-")
        self.assertEqual(bad, 4)
        self.assertEqual(stats["pct_coverage"], 71.4286)


class TestRealign(unittest.TestCase):
    GENOME = "ACGTACGTACGGA"
    SEQUENCE = "ACGTTACGCA"  # NCBI's ungapped exons place ACGT + TACGGA: 1 mismatch

    def _build_data(self, exons=None, exceptions=("mismatches in transcription",)):
        exons = exons or [[0, 4, 0, 1, 4, None], [7, 13, 1, 5, 10, None]]
        return {"contig": "NC_000001.10", "strand": "+", "exons": exons, "cds_start": 1, "cds_end": 12,
                "genome_mismatch": {"exceptions": list(exceptions), "transl_except": {"Lys": [2]}}}

    def _realign(self, build_data, ops):
        compartment = Compartment([SplignExon(1, 10, 0, 10, "+", ops)], [])
        return _realign(build_data, compartment, self.SEQUENCE, lambda contig, start, end: self.GENOME[start:end])

    def test_closer(self):
        alt_alignments = self._realign(self._build_data(), [("M", 10)])
        stats = {"num_mismatch": 1, "gap_count": 0, "pct_identity_gap": 90, "pct_coverage": 100}
        expected = {"strand": "+", "exons": [[0, 4, 0, 1, 4, None], [7, 13, 1, 5, 10, None]], "cds_start": 1,
                    "cds_end": 12, "start": 0, "stop": 13,
                    "genome_mismatch": {"exceptions": ["mismatches in transcription"], "alignment": stats}}
        self.assertEqual(alt_alignments, {"NC_000001.10": [expected]})

    def test_not_closer(self):
        with self.assertRaises(ValueError) as cm:
            self._realign(self._build_data(), [("M", 4), ("R", 1), ("M", 5)])
        self.assertEqual(cm.exception.args, ("not_closer", "splign 1 bad bases, source 1"))

    def test_no_ungapped(self):
        for build_data in [self._build_data(exceptions=()),
                           self._build_data(exons=[[0, 4, 0, 1, 4, None], [7, 13, 1, 5, 10, "M3 I1 M2"]])]:
            with self.assertRaises(ValueError) as cm:
                self._realign(build_data, [("M", 10)])
            self.assertEqual(cm.exception.args[0], "no_ungapped")


class TestCheck(unittest.TestCase):
    @staticmethod
    def _write(directory, name, genome_build, transcripts, metadata=None):
        def build(contig, extra=None):
            return {"genome_builds": {genome_build: {"contig": contig, "exons": [[100, 200, 0, 1, 100, None]],
                                                     **(extra or {})}}}
        data = {"genome_builds": [genome_build], "genes": {}, "metadata": metadata or {},
                "transcripts": {t: build(*args) for t, args in transcripts.items()}}
        filename = os.path.join(directory, name)
        with gzip.open(filename, "wt") as f:
            json.dump(data, f)
        return filename

    def test_check(self):
        with tempfile.TemporaryDirectory() as d:
            grch37 = self._write(d, "37.json.gz", "GRCh37", {
                "NM_000001.1": ("NC_000001.10",), "NM_000002.1": ("NC_000001.10",), "NM_000004.1": ("NC_000001.10",),
                # Ungapped, with a genome_mismatch exception: may have lost its gaps
                "NM_000006.1": ("NC_000001.10", {"genome_mismatch": {"exceptions": ["mismatches in transcription"]}})})
            grch38 = self._write(d, "38.json.gz", "GRCh38", {
                "NM_000001.1": ("NC_000001.11",),
                "NM_000002.1": ("NC_000001.11", {"aligned_by": "splign 2.1.0"}),  # splign aligned it
                "NM_000003.1": ("NW_025791784.1",),  # splign refused it
                "NM_000005.1": ("NW_025791784.1",),  # new since the splign file was made
                # Not a job: only GRCh37 is realigned
                "NM_000006.1": ("NC_000001.11", {"genome_mismatch": {"exceptions": ["mismatches in transcription"]}}),
            })
            splign = self._write(d, "splign.json.gz", "GRCh38", {"NM_000002.1": ("NC_000001.11",)},
                                 metadata={"refused": {"NM_000003.1": "ambiguous"}})
            # Alignments cdot made are left out, so jobs gives them to splign again
            _genome_build, transcripts, _genes = read_cdot_alignments(grch38)
            self.assertEqual(sorted(transcripts), ["NM_000001.1", "NM_000003.1", "NM_000005.1", "NM_000006.1"])
            output = io.StringIO()
            with redirect_stdout(output):
                check(Namespace(cdot_json=[grch37, grch38], splign_json=[splign]))
            transcripts_by_build = {b: read_cdot_alignments(f)[1] for b, f in [("GRCh37", grch37), ("GRCh38", grch38)]}
            unplaced = {t: kind for t, kind, *_ in find_unplaced("GRCh37", transcripts_by_build)}
        self.assertEqual(unplaced, {"NM_000003.1": "other_build", "NM_000005.1": "other_build", "NM_000006.1": "ungapped"})
        self.assertIn("GRCh38: 2 transcript versions", output.getvalue())
        self.assertIn("{'other_build': 1, 'scaffold': 1}, eg NM_000004.1, NM_000005.1.", output.getvalue())
