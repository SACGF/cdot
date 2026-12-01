""" The keys the build writes are the fields declared in cdot.models, so a misspelt or misplaced key (eg
    'gene_symbol', the Gene field, on a transcript, whose field is 'gene_name') is caught """
import glob
import json
import os
import unittest

import msgspec

from cdot import models
from generate_transcript_data.transcript_builder import GENE_SYMBOL, TRANSCRIPT_GENE_SYMBOL
from tests.test_gff_parser_golden import GOLDEN_DIR


def _fields(struct) -> set[str]:
    return {f.encode_name for f in msgspec.structs.fields(struct)}


class TestOutputFields(unittest.TestCase):
    def test_gene_symbol_keys(self):
        self.assertIn(TRANSCRIPT_GENE_SYMBOL, _fields(models.Transcript))
        self.assertIn(GENE_SYMBOL, _fields(models.Gene))

    def test_golden_keys_are_model_fields(self):
        transcript_fields = _fields(models.Transcript)
        genome_build_fields = _fields(models.GenomeBuild)
        gene_fields = _fields(models.Gene)
        filenames = glob.glob(os.path.join(GOLDEN_DIR, "*.json"))
        self.assertTrue(filenames)
        for filename in filenames:
            with open(filename) as f:
                data = json.load(f)
            with self.subTest(golden=os.path.basename(filename)):
                for transcript in data["transcripts"].values():
                    self.assertLessEqual(set(transcript), transcript_fields)
                    for build_data in transcript["genome_builds"].values():
                        self.assertLessEqual(set(build_data), genome_build_fields)
                for gene in data["genes"].values():
                    self.assertLessEqual(set(gene), gene_fields)
