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
    alignment_stats, check_split_exons, check, read_cdot_alignments, par_copy, find_par_copy, Compartment, SplignExon, \
    _splign_filename, newest_other_version

THIS_FILE_DIR = os.path.dirname(os.path.abspath(getsourcefile(lambda: 0)))
SPLIGN_FILENAME = os.path.join(THIS_FILE_DIR, "test_data", "splign", "NM_002983.1__NC_000017.11.splign")


class TestSplignAlignments(unittest.TestCase):
    """ NM_002983.1 (CCL3) aligns to CCL3 and, less well, to a paralogue about 107kb away """

    def setUp(self):
        contig, compartments = read_splign(SPLIGN_FILENAME)
        self.compartments_by_contig = {contig: compartments}

    def _choose(self, locus_start, locus_end, gene_id=None, transcripts_by_contig=None, other_versions=(), wide=None):
        job = {"contig": "NC_000017.11", "locus_start": locus_start, "locus_end": locus_end,
               "wide_start": locus_start, "wide_end": locus_end} | (wide or {})
        return choose_alignment([job], self.compartments_by_contig, 776, gene_id, transcripts_by_contig,
                                other_versions)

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

    def test_paralogue_at_locus_is_ambiguous(self):
        with self.assertRaises(ValueError) as cm:
            self._choose(36080000, 36200000)
        self.assertEqual(cm.exception.args[0], "ambiguous")

    def test_wide_locus_only_when_nothing_at_locus(self):
        ccl3 = (36088258, 36090141)
        _, compartment = self._choose(36080000, 36100000, wide={"wide_end": 36200000})  # The paralogue is in it
        self.assertEqual((compartment.start, compartment.end), ccl3)
        _, compartment = self._choose(36000000, 36000100, wide={"wide_end": 36100000})
        self.assertEqual((compartment.start, compartment.end), ccl3)

    def test_other_version_resolves_ambiguous(self):
        """ #351 - Another version placed at the best alignment (CCL3) and not at the paralogue's """
        _, compartment = self._choose(36080000, 36200000, other_versions=[("NC_000017.11", 36088300, 36090100)])
        self.assertEqual((compartment.start, compartment.end), (36088258, 36090141))

    def test_other_version_doesnt_resolve_ambiguous(self):
        """ At the paralogue, at both (eg a span over them), on another contig, or none placed """
        for other_versions in [[("NC_000017.11", 36194900, 36196700)],
                               [("NC_000017.11", 36088300, 36196700)],
                               [("NC_000017.11", 36088300, 36090100), ("NC_000017.11", 36194900, 36196700)],
                               [("NC_000001.11", 36088300, 36090100)],
                               []]:
            with self.subTest(other_versions=other_versions):
                with self.assertRaises(ValueError) as cm:
                    self._choose(36080000, 36200000, other_versions=other_versions)
                self.assertEqual(cm.exception.args[0], "ambiguous")

    def test_newest_other_version(self):
        """ CYP21A2: NM_000500.1 is on the CYP21A1P copy, later versions on CYP21A2 """
        placements = {"NM_000500": [("NM_000500.1", [("NC_000006.12", 32005688, 32008399)]),
                                    ("NM_000500.10", [("NC_000006.12", 32038414, 32041644)]),
                                    ("NM_000500.9", [("NC_000006.12", 32038414, 32041644)])]}
        self.assertEqual(newest_other_version(placements, "NM_000500.6"), [("NC_000006.12", 32038414, 32041644)])
        self.assertEqual(newest_other_version(placements, "NM_000500.10"), [("NC_000006.12", 32038414, 32041644)])
        self.assertEqual(newest_other_version(placements, "NM_000059.3"), [])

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
        jobs = [{"contig": contig, "locus_start": c.start, "locus_end": c.end, "wide_start": c.start, "wide_end": c.end}
                for contig, (c,) in compartments_by_contig.items()]
        # The same sequence on both isn't ambiguous
        contig, best = choose_alignment(jobs, compartments_by_contig, 259)
        self.assertEqual((contig, best), ("NC_000023.10", chr_x))
        self.assertEqual(find_par_copy(contig, best, compartments_by_contig), ("NC_000024.9", chr_y))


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

    def test_splign_filename_has_region(self):
        job = {"transcript": "NM_002983.1", "contig": "NC_000017.11", "region_start": "100", "region_end": "200"}
        moved = job | {"region_start": "150"}
        self.assertNotEqual(_splign_filename("d", job), _splign_filename("d", moved))

    def test_gene_loci_from_source_alignments(self):
        with tempfile.TemporaryDirectory() as d:
            exons = {"gene_version": "1", "genome_builds": {"GRCh38": {"contig": "NC_000001.11", "exons": [[100, 200]]}}}
            splign = {"gene_version": "1", "genome_builds": {"GRCh38": {
                "contig": "NC_000001.11", "exons": [[900, 950]], "aligned_by": "splign 2.1.0"}}}
            filename = os.path.join(d, "38.json.gz")
            with gzip.open(filename, "wt") as f:
                json.dump({"genome_builds": ["GRCh38"], "transcripts": {
                    "XM_000001.1": exons, "NM_000001.1": splign, "NM_000002.1": splign | {"gene_version": "2"}}}, f)
            # An alignment cdot made only widens the wide loci
            self.assertEqual(read_cdot_alignments(filename), ("GRCh38", {}, {
                "1": ([("NC_000001.11", 100, 200)], [("NC_000001.11", 100, 950)]),
                "2": ([], [("NC_000001.11", 900, 950)])}))

    def test_check(self):
        with tempfile.TemporaryDirectory() as d:
            grch37 = self._write(d, "37.json.gz", "GRCh37", {
                "NM_000001.1": ("NC_000001.10",), "NM_000002.1": ("NC_000001.10",), "NM_000004.1": ("NC_000001.10",)})
            grch38 = self._write(d, "38.json.gz", "GRCh38", {
                "NM_000001.1": ("NC_000001.11",),
                "NM_000002.1": ("NC_000001.11", {"aligned_by": "splign 2.1.0"}),  # splign aligned it
                "NM_000003.1": ("NW_025791784.1",),  # splign refused it
                "NM_000005.1": ("NW_025791784.1",),  # new since the splign file was made
            })
            splign = self._write(d, "splign.json.gz", "GRCh38", {"NM_000002.1": ("NC_000001.11",)},
                                 metadata={"refused": {"NM_000003.1": "ambiguous"}})
            # Alignments cdot made are left out, so jobs gives them to splign again
            _genome_build, transcripts, _genes = read_cdot_alignments(grch38)
            self.assertEqual(sorted(transcripts), ["NM_000001.1", "NM_000003.1", "NM_000005.1"])
            output = io.StringIO()
            with redirect_stdout(output):
                check(Namespace(cdot_json=[grch37, grch38], splign_json=[splign]))
        self.assertIn("GRCh38: 2 transcript versions", output.getvalue())
        self.assertIn("{'other_build': 1, 'scaffold': 1}, eg NM_000004.1, NM_000005.1.", output.getvalue())
