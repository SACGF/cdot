import os
import unittest

from generate_transcript_data.cdot_json import _add_cds_from_codons
from generate_transcript_data.gff_parser import GFF3Parser, read_genbank_records

TEST_DATA_DIR = os.path.join(os.path.dirname(__file__), "test_data")
# GenBank records of a coding and a non-coding transcript, as efetch returns them (trimmed)
GENBANK_FILENAME = os.path.join(TEST_DATA_DIR, "knownrefseq_rna.gbff")
# cDNA_match rows of: a minus strand transcript (150 bases, 3 of them missing from the genome) in 2 exons, one whose
# CDS is outside its alignment, and one with no gene in the transcript table
ALIGNMENTS_FILENAME = os.path.join(TEST_DATA_DIR, "knownrefseq_alignments.gff3")
TRANSCRIPT_TABLE_FILENAME = os.path.join(TEST_DATA_DIR, "knownrefseq_transcripts.tsv")


class TestNCBIAlignments(unittest.TestCase):
    def test_read_genbank_records(self):
        with open(GENBANK_FILENAME) as f:
            records = read_genbank_records(f)
        self.assertEqual(records["NM_000059.4"], {"transcript": "NM_000059.4", "gene_symbol": "BRCA2",
                                                  "gene_id": "675", "hgnc": "1101", "start_codon": 199,
                                                  "stop_codon": 10456, "protein": "NP_000050.3"})
        self.assertEqual(records["NR_046018.2"], {"transcript": "NR_046018.2", "gene_symbol": "DDX11L1",
                                                  "gene_id": "100287102", "hgnc": "37102"})

    def test_transcript_table(self):
        parser = GFF3Parser(ALIGNMENTS_FILENAME, "GRCh37", "snapshot.gff3", skip_missing_parents=True,
                            annotation_consortium="refseq", transcript_table=TRANSCRIPT_TABLE_FILENAME)
        genes, transcripts = parser.get_genes_and_transcripts()
        self.assertEqual(_add_cds_from_codons("GRCh37", transcripts), ["NM_900002.1"])
        self.assertEqual(list(transcripts), ["NM_900001.1"])
        transcript = transcripts["NM_900001.1"]
        self.assertEqual((transcript["gene_name"], transcript["gene_version"], transcript["hgnc"],
                          transcript["protein"], transcript["start_codon"], transcript["stop_codon"]),
                         ("BRCA2", "675", "1101", "NP_900001.1", 10, 130))
        build_data = transcript["genome_builds"]["GRCh37"]
        self.assertEqual((build_data["url"], build_data["contig"], build_data["strand"]),
                         ("snapshot.gff3", "NC_000013.10", "-"))
        self.assertEqual(build_data["exons"], [(500, 547, 1, 101, 150, "M20 I3 M27"), (1000, 1100, 0, 1, 100, None)])
        # Transcript base 11 is 1089, base 130 is 7 bases into the M27 (which starts at 526)
        self.assertEqual((build_data["cds_start"], build_data["cds_end"]), (520, 1090))
        self.assertEqual(build_data["genome_mismatch"]["alignment"],
                         {"num_mismatch": 0, "gap_count": 1, "pct_identity_gap": 99.8, "pct_coverage": 100})
        self.assertEqual(genes["675"]["gene_symbol"], "BRCA2")
