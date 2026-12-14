import os
import tempfile
import unittest

from generate_transcript_data.cdot_json import _add_cds_from_codons
from generate_transcript_data.gff_parser import GFF3Parser
from generate_transcript_data.ncbi_alignments import parse_feature_tables

# efetch rettype=ft of a coding and a non-coding transcript
FEATURE_TABLES = """>Feature ref|NM_000059.4|
1\t11954\tgene
\t\t\tgene\tBRCA2
\t\t\tdb_xref\tGeneID:675
\t\t\tdb_xref\tHGNC:HGNC:1101
<1196\t>1415
\t\t\tnote\tannotated region of clone
234\t10490\tCDS
\t\t\tproduct\tbreast cancer type 2 susceptibility protein
\t\t\tprotein_id\tref|NP_000050.3|

>Feature ref|NR_046018.2|
1\t1652\tgene
\t\t\tgene\tDDX11L1
\t\t\tdb_xref\tGeneID:100287102
1\t1652\tmisc_RNA
\t\t\tproduct\tDEAD/H-box helicase 11 like 1 (pseudogene)
"""

ATTRS = ("gap_count=1;identity=0.99;num_mismatch=0;pct_coverage=100;pct_identity_gap=99.8;"
         "pct_identity_ungap=100")
# A minus strand transcript (150 bases, 3 of them missing from the genome) in 2 exons, one whose CDS is outside
# its alignment, and one not in the table
GFF3 = f"""##gff-version 3
NC_000013.10\tRefSeq\tcDNA_match\t1001\t1100\t.\t-\t.\tID=a1;Target=NM_900001.1 1 100 +;{ATTRS}
NC_000013.10\tRefSeq\tcDNA_match\t501\t547\t.\t-\t.\tID=a1;Target=NM_900001.1 101 150 +;Gap=M20 I3 M27;{ATTRS}
NC_000013.10\tRefSeq\tcDNA_match\t2001\t2100\t.\t+\t.\tID=a2;Target=NM_900002.1 1 100 +;{ATTRS}
NC_000013.10\tRefSeq\tcDNA_match\t3001\t3100\t.\t+\t.\tID=a3;Target=NR_900003.1 1 100 +;{ATTRS}
"""
TRANSCRIPT_TABLE = """transcript\tgene_id\tgene_symbol\thgnc\tstart_codon\tstop_codon\tprotein
NM_900001.1\t675\tBRCA2\t1101\t10\t130\tNP_900001.1
NM_900002.1\t675\tBRCA2\t1101\t10\t130\tNP_900002.1
NR_900003.1\t\t\t\t\t\t
"""


class TestNCBIAlignments(unittest.TestCase):
    def test_parse_feature_tables(self):
        rows = parse_feature_tables(FEATURE_TABLES)
        self.assertEqual(rows["NM_000059.4"], {"transcript": "NM_000059.4", "gene_symbol": "BRCA2", "gene_id": "675",
                                               "hgnc": "1101", "protein": "NP_000050.3", "start_codon": 233,
                                               "stop_codon": 10490})
        self.assertEqual(rows["NR_046018.2"], {"transcript": "NR_046018.2", "gene_symbol": "DDX11L1",
                                               "gene_id": "100287102"})

    def test_transcript_table(self):
        with tempfile.TemporaryDirectory() as tmp_dir:
            gff3_filename = os.path.join(tmp_dir, "alignments.gff3")
            with open(gff3_filename, "w") as f:
                f.write(GFF3)
            table_filename = os.path.join(tmp_dir, "transcripts.tsv")
            with open(table_filename, "w") as f:
                f.write(TRANSCRIPT_TABLE)
            parser = GFF3Parser(gff3_filename, "GRCh37", "snapshot.gff3", skip_missing_parents=True,
                                annotation_consortium="refseq", transcript_table=table_filename)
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
