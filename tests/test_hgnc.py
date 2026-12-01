""" #267 - HGNC IDs for Ensembl genes and current gene symbols, #268 - previous symbols, from the HGNC complete set """
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

from generate_transcript_data.hgnc import add_hgnc, read_hgnc_complete_set
from tests.test_cdot_json_merge import CDOT_JSON, REPO_DIR, TEST_DATA_DIR

HGNC_COMPLETE_SET = os.path.join(TEST_DATA_DIR, "hgnc_complete_set.txt")


class TestHGNC(unittest.TestCase):
    def test_read_hgnc_complete_set(self):
        records, hgnc_ids_by_ensembl_gene = read_hgnc_complete_set(HGNC_COMPLETE_SET)
        self.assertEqual(records["19316"].symbol, "P3H1")
        self.assertEqual(records["19316"].previous_symbols, ["LEPRE1"])
        self.assertEqual(records["11577"].previous_symbols, ["CMD3A", "EFE2", "EFE", "TAZ"])
        self.assertEqual(hgnc_ids_by_ensembl_gene["ENSG00000141076"], "1983")
        # On 2 HGNC records
        self.assertNotIn("ENSG00000900001", hgnc_ids_by_ensembl_gene)

    def test_add_hgnc_ensembl(self):
        """ An old Ensembl gene version has the old symbol and no HGNC ID """
        genes = {"ENSG00000141076.13": {"gene_symbol": "CIRH1A"},
                 "ENSG00000900001.1": {"gene_symbol": "FAKE"}}
        transcripts = {"ENST00000563094.1": {"gene_name": "CIRH1A", "gene_version": "ENSG00000141076.13"},
                       "ENST00000900001.1": {"gene_name": "FAKE", "gene_version": "ENSG00000900001.1"}}
        add_hgnc(HGNC_COMPLETE_SET, genes, transcripts)
        self.assertEqual(genes["ENSG00000141076.13"],
                         {"gene_symbol": "UTP4", "hgnc": "1983", "previous_symbols": ["CIRH1A"]})
        # The transcript keeps the symbol of its annotation
        self.assertEqual(transcripts["ENST00000563094.1"],
                         {"gene_name": "CIRH1A", "gene_version": "ENSG00000141076.13", "hgnc": "1983"})
        # Ambiguous Ensembl gene ID
        self.assertEqual(genes["ENSG00000900001.1"], {"gene_symbol": "FAKE"})
        self.assertNotIn("hgnc", transcripts["ENST00000900001.1"])

    def test_add_hgnc_refseq(self):
        """ RefSeq genes have HGNC IDs, previous symbols are added """
        genes = {"6901": {"gene_symbol": "TAFAZZIN", "hgnc": "11577", "aliases": "BTHS, CMD3A, EFE, EFE2, G4.5, TAZ"},
                 "1": {"gene_symbol": "NOT_IN_HGNC", "hgnc": "1"}}
        transcripts = {"NM_000116.3": {"gene_name": "TAZ", "gene_version": "6901", "hgnc": "11577"}}
        add_hgnc(HGNC_COMPLETE_SET, genes, transcripts)
        self.assertEqual(genes["6901"]["gene_symbol"], "TAFAZZIN")
        self.assertEqual(genes["6901"]["previous_symbols"], ["CMD3A", "EFE2", "EFE", "TAZ"])
        self.assertEqual(genes["6901"]["aliases"], "BTHS, CMD3A, EFE, EFE2, G4.5, TAZ")
        self.assertEqual(genes["1"], {"gene_symbol": "NOT_IN_HGNC", "hgnc": "1"})

    def test_existing_hgnc_kept(self):
        """ An HGNC ID from GENCODE is not replaced by the Ensembl gene ID lookup """
        genes = {"ENSG00000141076.13": {"gene_symbol": "P3H1", "hgnc": "19316"}}
        transcripts = {"ENST00000563094.1": {"gene_version": "ENSG00000141076.13", "hgnc": "19316"}}
        add_hgnc(HGNC_COMPLETE_SET, genes, transcripts)
        self.assertEqual(genes["ENSG00000141076.13"]["hgnc"], "19316")
        self.assertEqual(transcripts["ENST00000563094.1"]["hgnc"], "19316")


class TestMergeHistoricalHGNC(unittest.TestCase):
    def setUp(self):
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)

    def test_merge_historical_hgnc(self):
        url = "http://example.com/ensembl.gtf"
        source = {
            "genome_builds": ["GRCh38"],
            "genes": {"ENSG00000141076.13": {"gene_symbol": "CIRH1A", "url": url}},
            "transcripts": {
                "ENST00000563094.1": {
                    "id": "ENST00000563094.1", "gene_name": "CIRH1A", "gene_version": "ENSG00000141076.13",
                    "genome_builds": {"GRCh38": {"url": url, "contig": "NC_000016.10", "strand": "+",
                                                 "exons": [[100, 200, 0, 1, 100, None]]}},
                },
            },
        }
        source_filename = os.path.join(self.tmp_dir, "source.json.gz")
        with gzip.open(source_filename, "wt") as f:
            json.dump(source, f)
        output_filename = os.path.join(self.tmp_dir, "merged.json.gz")
        subprocess.run([sys.executable, CDOT_JSON, "merge_historical", source_filename, "--genome-build=GRCh38",
                        f"--hgnc-complete-set={HGNC_COMPLETE_SET}", "--output", output_filename],
                       env=dict(os.environ, PYTHONPATH=REPO_DIR), check=True, capture_output=True)
        with gzip.open(output_filename, "rt") as f:
            merged = json.load(f)
        gene = merged["genes"]["ENSG00000141076.13"]
        self.assertEqual((gene["gene_symbol"], gene["hgnc"], gene["previous_symbols"]), ("UTP4", "1983", ["CIRH1A"]))
        self.assertEqual(merged["transcripts"]["ENST00000563094.1"]["hgnc"], "1983")
        self.assertIn(HGNC_COMPLETE_SET, merged["metadata"]["input_files"])
