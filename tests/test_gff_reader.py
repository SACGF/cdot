""" GFFReader (the GTF/GFF3 row reader) and write_sorted_json, which have to give the same results as the
    slower code they stand in for: what the parsers make of the rows is covered by test_gff_parser_golden.py """
import gzip
import io
import json
import os
import tempfile
import unittest
from unittest import mock

from generate_transcript_data import gff_reader
from generate_transcript_data.cdot_json import write_sorted_json
from generate_transcript_data.gff_reader import GFFReader
from generate_transcript_data.json_encoders import SortedSetEncoder

GTF_COLUMNS = "1\thavana\t%s\t100\t200\t.\t-\t.\t"


class TestGFFReader(unittest.TestCase):
    def _read(self, text, name="test.gtf", **kwargs):
        with tempfile.TemporaryDirectory() as tmp_dir:
            filename = os.path.join(tmp_dir, name)
            opener = gzip.open if name.endswith(".gz") else open
            with opener(filename, "wt") as f:
                f.write(text)
            return list(GFFReader(filename, **kwargs))

    def test_gtf_row(self):
        line = GTF_COLUMNS % "exon" + 'gene_id "ENSG01"; gene_version "5"; gene_name "A B"; empty "";\n'
        feature, = self._read("#!genome-build GRCh38\n\n" + line, gtf=True)
        self.assertEqual("exon", feature.type)
        self.assertEqual("havana", feature.source)
        # 1-based inclusive in the file, 0-based half-open here
        self.assertEqual(("1", 99, 200, "-"),
                         (feature.iv.chrom, feature.iv.start, feature.iv.end, feature.iv.strand))
        self.assertEqual({"gene_id": "ENSG01", "gene_version": "5", "gene_name": "A B", "empty": ""}, feature.attr)
        self.assertEqual(line.rstrip("\n"), feature.get_gff_line())

    def test_gtf_repeated_key(self):
        feature, = self._read(GTF_COLUMNS % "transcript" + 'gene_id "G"; tag "basic"; tag "CCDS";\n', gtf=True)
        self.assertEqual([("gene_id", "G"), ("tag", "basic"), ("tag", "CCDS")], feature.attr_tuples)
        self.assertEqual("CCDS", feature.attr["tag"])

    def test_gtf_semicolon_in_quotes(self):
        text = (GTF_COLUMNS % "gene" + 'gene_id "G"; note "a;b; c"; tag "x";\n'
                + GTF_COLUMNS % "gene" + 'gene_id "G"; note "a;b"\n')
        first, second = self._read(text, gtf=True)
        self.assertEqual({"gene_id": "G", "note": "a;b; c", "tag": "x"}, first.attr)
        self.assertEqual({"gene_id": "G", "note": "a;b"}, second.attr)

    def test_gtf_mismatched_quotes(self):
        for attributes in ['gene_id "G; tag "x";', 'gene_id "G" "H";']:
            with self.assertRaises(ValueError):
                with mock.patch("builtins.print"):
                    self._read(GTF_COLUMNS % "gene" + attributes + "\n", gtf=True)

    def test_gff3_row(self):
        line = "NC_000001.11\tBestRefSeq\tmRNA\t5\t10\t.\t+\t.\tID=rna-NM_1.2;Parent=gene-X;Note=has \"quotes\";Dbxref=GeneID:1,HGNC:HGNC:5\n"
        feature, = self._read("##gff-version 3\n" + line, name="test.gff.gz", gtf=False)
        self.assertEqual({"ID": "rna-NM_1.2", "Parent": "gene-X", "Note": 'has "quotes"',
                          "Dbxref": "GeneID:1,HGNC:HGNC:5"}, feature.attr)
        self.assertEqual((4, 10), (feature.iv.start, feature.iv.end))

    def test_feature_types(self):
        text = "".join(GTF_COLUMNS % feature_type + 'gene_id "G";\n'
                       for feature_type in ["gene", "exon", "five_prime_utr", "CDS"])
        features = self._read(text, gtf=True, feature_types={"gene", "exon", "CDS"}, ignore_feature_types={"CDS"})
        self.assertEqual(["gene", "exon"], [f.type for f in features])
        # Rows that aren't read don't have their attributes parsed
        bad_attributes = GTF_COLUMNS % "five_prime_utr" + 'gene_id "G\n'
        self.assertEqual([], self._read(bad_attributes, gtf=True, feature_types={"gene"}))

    def test_attribute_cache_is_emptied(self):
        """ Attributes are the same whether or not they were remembered from an earlier row """
        text = "".join(GTF_COLUMNS % "exon" + f'gene_id "G{i // 3}"; exon_number "{i}"; tag "a"; tag "b";\n'
                       for i in range(20))
        expected = [f.attr_tuples for f in self._read(text, gtf=True)]
        with mock.patch.object(gff_reader, "_ATTRIBUTE_CACHE_MAX_SIZE", 2):
            self.assertEqual(expected, [f.attr_tuples for f in self._read(text, gtf=True)])
        self.assertEqual([("gene_id", "G6"), ("exon_number", "19"), ("tag", "a"), ("tag", "b")], expected[-1])


class TestWriteSortedJson(unittest.TestCase):
    def test_same_as_json_dump(self):
        transcripts = {f"NM_{i}.1": {"id": f"NM_{i}.1", "biotype": {"mRNA", "protein_coding"},
                                     "exons": [(i, i + 10, 0, 1, 10, None)], "pct": 99.5, "name": 'é "quoted"',
                                     "genome_builds": {"GRCh38": {"strand": "+", "other_chroms": {"b", "a"}}}}
                       for i in range(25, 0, -1)}
        data = {"transcripts": transcripts, "genes": {"1": {"gene_symbol": "A"}}, "empty": {},
                "genome_builds": ["GRCh38"], "cdot_version": "0.2.0", "metadata": {"url_counts": {"u": 2}}}
        expected = io.StringIO()
        json.dump(data, expected, cls=SortedSetEncoder, sort_keys=True)
        for batch_size in [1, 2, 7, 25, 1000]:  # Fewer, the same and more records than in a batch
            with self.subTest(batch_size=batch_size):
                output = io.StringIO()
                write_sorted_json(data, output, batch_size=batch_size)
                self.assertEqual(expected.getvalue(), output.getvalue())


if __name__ == '__main__':
    unittest.main()
