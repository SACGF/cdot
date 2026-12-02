""" #266 - NCBI-suppressed RefSeq transcripts """
import gzip
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest

from cdot.hgvs.dataproviders import JSONDataProvider
from cdot.models import Transcript
from generate_transcript_data.json_schema_version import JSON_SCHEMA_VERSION
from generate_transcript_data.refseq_suppressed import add_suppressed, read_removed_records, read_suppressed, \
    write_suppressed

TEST_DATA_DIR = os.path.join(os.path.dirname(__file__), "test_data")
REMOVED_RECORDS_DIR = os.path.join(TEST_DATA_DIR, "refseq_removed_records")
# Release 10 has the older layout with a GI column, 238 is gzipped like the NCBI files
REMOVED_RECORDS = [os.path.join(REMOVED_RECORDS_DIR, "release238.removed-records.gz"),
                   os.path.join(REMOVED_RECORDS_DIR, "release10.removed-records")]
GOLDEN = os.path.join(TEST_DATA_DIR, "gff_parser_golden", "refseq_test.GRCh38.p14_genomic.RS_2023_03.gff.json")
REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CDOT_JSON = os.path.join(REPO_DIR, "generate_transcript_data", "cdot_json.py")
REFSEQ_SUPPRESSED = os.path.join(REPO_DIR, "generate_transcript_data", "refseq_suppressed.py")

BRCA1 = "NM_007294.4"  # Temporarily suppressed in release 10, then replaced in 238
SUPPRESSED = "NM_015120.4"  # Permanently suppressed in 238


class TestRefSeqSuppressed(unittest.TestCase):
    def setUp(self):
        self.tmp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp_dir.cleanup()

    def _path(self, filename):
        return os.path.join(self.tmp_dir.name, filename)

    def _run(self, script, *args):
        subprocess.run([sys.executable, script, *args], env=dict(os.environ, PYTHONPATH=REPO_DIR),
                       check=True, capture_output=True)

    def test_read_removed_records(self):
        expected = {
            "NM_015120.3": ("permanently suppressed", 10),
            "NM_015120.4": ("permanently suppressed", 238),
            "NR_040023.2": ("temporarily suppressed", 238),
        }
        # Human NM_/NR_ only, and the latest release's reason wins whatever order the files are given in
        self.assertEqual(read_removed_records(REMOVED_RECORDS), expected)
        self.assertEqual(read_removed_records(reversed(REMOVED_RECORDS)), expected)

    def test_mirror(self):
        """ Release 10 from a mirror (release number then the row), 238 from its file, gives the same table """
        mirror_filename = self._path("mirror.tsv")
        with open(REMOVED_RECORDS[1]) as f, open(mirror_filename, "w") as mirror:
            mirror.writelines(f"10\t{line}" for line in f)
        suppressed_filename = self._path("suppressed.tsv")
        self._run(REFSEQ_SUPPRESSED, "--mirror", mirror_filename, REMOVED_RECORDS[0], "--output", suppressed_filename)
        expected_filename = self._path("expected.tsv")
        write_suppressed(expected_filename, read_removed_records(REMOVED_RECORDS))
        with open(suppressed_filename) as f, open(expected_filename) as expected:
            self.assertEqual(f.read(), expected.read())

    def test_release_number_required(self):
        with self.assertRaises(ValueError):
            read_removed_records(["removed-records.gz"])

    def test_write_read_suppressed(self):
        filename = self._path("suppressed.tsv")
        write_suppressed(filename, read_removed_records(REMOVED_RECORDS))
        self.assertEqual(read_suppressed(filename), {"NM_015120.3": "permanently suppressed",
                                                     "NM_015120.4": "permanently suppressed",
                                                     "NR_040023.2": "temporarily suppressed"})

    def test_add_suppressed(self):
        filename = self._path("suppressed.tsv")
        write_suppressed(filename, read_removed_records(REMOVED_RECORDS))
        with open(GOLDEN) as f:
            transcripts = json.load(f)["transcripts"]
        self.assertEqual(add_suppressed(transcripts, filename), 1)
        self.assertEqual(transcripts[SUPPRESSED]["suppressed"], "permanently suppressed")
        self.assertNotIn("suppressed", transcripts[BRCA1])

    def test_merge_historical_and_combine_builds(self):
        suppressed_filename = self._path("suppressed.tsv")
        self._run(REFSEQ_SUPPRESSED, *REMOVED_RECORDS, "--output", suppressed_filename)

        with open(GOLDEN) as f:
            golden = json.load(f)
        input_filename = self._path("input.json.gz")
        with gzip.open(input_filename, "wt") as f:
            json.dump({"genome_builds": ["GRCh38"], **golden}, f)
        merged_filename = self._path("merged.json.gz")
        self._run(CDOT_JSON, "merge_historical", input_filename, "--genome-build=GRCh38",
                  "--refseq-suppressed", suppressed_filename, "--output", merged_filename)
        combined_filename = self._path("combined.json.gz")
        self._run(CDOT_JSON, "combine_builds", f"--grch38={merged_filename}", "--output", combined_filename)

        for filename in [merged_filename, combined_filename]:
            with gzip.open(filename) as f:
                data = json.load(f)
            self.assertEqual(data["transcripts"][SUPPRESSED]["suppressed"], "permanently suppressed")
            self.assertNotIn("suppressed", data["transcripts"][BRCA1])
        with gzip.open(merged_filename) as f:
            self.assertIn(suppressed_filename, json.load(f)["metadata"]["input_files"])

    def test_json_data_provider(self):
        """ Passed through, and suppressed transcripts are still returned for their gene """
        with open(GOLDEN) as f:
            golden = json.load(f)
        golden["transcripts"][SUPPRESSED]["suppressed"] = "permanently suppressed"
        data = {"cdot_version": JSON_SCHEMA_VERSION, "genome_builds": ["GRCh38"], **golden}
        hdp = JSONDataProvider([io.BytesIO(json.dumps(data).encode())])
        self.assertEqual(hdp.get_transcript(SUPPRESSED)["suppressed"], "permanently suppressed")
        self.assertIsNone(hdp.get_transcript(BRCA1).get("suppressed"))
        gene = golden["transcripts"][SUPPRESSED]["gene_name"]
        self.assertIn(SUPPRESSED, [tx["tx_ac"] for tx in hdp.get_tx_for_gene(gene)])

    def test_model(self):
        transcript = Transcript(id=SUPPRESSED, gene_name="X", genome_builds={}, suppressed="permanently suppressed")
        self.assertEqual(transcript.suppressed, "permanently suppressed")
        self.assertIsNone(Transcript(id=BRCA1, gene_name="X", genome_builds={}).suppressed)
