import os
import tempfile
import unittest

from generate_transcript_data.ncbi_alignments import read_alignments

ATTRS = ("gap_count=1;identity=0.99;num_mismatch=0;pct_coverage=100;pct_identity_gap=99.8;"
         "pct_identity_ungap=100")
# A minus strand transcript (150 bases, 3 of them missing from the genome) in 2 exons, and a transcript not asked for
GFF3 = f"""##gff-version 3
NC_000013.10\tRefSeq\tcDNA_match\t1001\t1100\t.\t-\t.\tID=a1;Target=NR_900001.1 1 100 +;{ATTRS}
NC_000013.10\tRefSeq\tcDNA_match\t501\t547\t.\t-\t.\tID=a1;Target=NR_900001.1 101 150 +;Gap=M20 I3 M27;{ATTRS}
NC_000013.10\tRefSeq\tcDNA_match\t2001\t2100\t.\t+\t.\tID=a2;Target=NR_900002.1 1 100 +;{ATTRS}
"""


class TestNCBIAlignments(unittest.TestCase):
    def test_read_alignments(self):
        with tempfile.TemporaryDirectory() as tmp_dir:
            filename = os.path.join(tmp_dir, "alignments.gff3")
            with open(filename, "w") as f:
                f.write(GFF3)
            alignments = read_alignments(filename, "GRCh37", "snapshot.gff3", {"NR_900001.1"})
        self.assertEqual(list(alignments), ["NR_900001.1"])
        build_data = alignments["NR_900001.1"]
        self.assertEqual((build_data["url"], build_data["contig"], build_data["strand"]),
                         ("snapshot.gff3", "NC_000013.10", "-"))
        self.assertEqual(build_data["exons"], [(500, 547, 1, 101, 150, "M20 I3 M27"), (1000, 1100, 0, 1, 100, None)])
        self.assertEqual(build_data["genome_mismatch"]["alignment"],
                         {"num_mismatch": 0, "gap_count": 1, "pct_identity_gap": 99.8, "pct_coverage": 100})
