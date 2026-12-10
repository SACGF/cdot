""" release_assets.py: the files a data release ships, from cdot_transcripts.yaml """
import unittest

import pytest

pytest.importorskip("yaml")  # release_assets reads cdot_transcripts.yaml, pyyaml is not a test dependency

from generate_transcript_data.release_assets import (  # noqa: E402
    SINGLE_RELEASES_PER_BUILD, annotation_releases, load_config, release_asset_paths)

CONFIG = {
    "refseq": {
        "GRCh38": {
            "Homo_sapiens_GRCh38_UTA_20241220": {"uta": {"schema": "uta_20241220"}},
            "Homo_sapiens_GRCh38_RefSeq_historical": {"urls": ["https://example.org/a", "https://example.org/b"]},
            "Homo_sapiens_GRCh38_RefSeq_110.gff": {"url": "https://example.org/110.gff.gz"},
            "Homo_sapiens_GRCh38_RefSeq_RS_2025_08.gff": {"url": "https://example.org/RS_2025_08.gff.gz"},
            "Homo_sapiens_GRCh38_RefSeq_RS_2026_11.gff": {"url": "https://example.org/RS_2026_11.gff.gz"},
        },
    },
    "ensembl": {
        "GRCh37": {
            "Homo_sapiens_GRCh37_Ensembl_87.gtf": {"url": "https://example.org/87.gtf.gz"},
        },
        "GRCh38": {},
    },
}


class TestReleaseAssets(unittest.TestCase):
    def test_annotation_releases(self):
        """ Sources with one url, in the order listed. UTA and multiple url sources are left out """
        self.assertEqual(annotation_releases(CONFIG["refseq"]["GRCh38"]),
                         ["Homo_sapiens_GRCh38_RefSeq_110.gff",
                          "Homo_sapiens_GRCh38_RefSeq_RS_2025_08.gff",
                          "Homo_sapiens_GRCh38_RefSeq_RS_2026_11.gff"])

    def test_release_asset_paths(self):
        """ All-builds and merged files, the newest 2 releases of each build, and RefSeqGene for RefSeq """
        self.assertEqual(release_asset_paths(CONFIG, "1.2.3"), [
            "ensembl/cdot-1.2.3.all-builds-ensembl-grch37_grch38.json.gz",
            "ensembl/cdot-1.2.3.ensembl.GRCh37.json.gz",
            "ensembl/GRCh37/cdot-1.2.3.Homo_sapiens_GRCh37_Ensembl_87.gtf.json.gz",
            "ensembl/cdot-1.2.3.ensembl.GRCh38.json.gz",
            "refseq/cdot-1.2.3.all-builds-refseq-grch37_grch38.json.gz",
            "refseq/cdot-1.2.3.refseq.GRCh38.json.gz",
            "refseq/GRCh38/cdot-1.2.3.Homo_sapiens_GRCh38_RefSeq_RS_2025_08.gff.json.gz",
            "refseq/GRCh38/cdot-1.2.3.Homo_sapiens_GRCh38_RefSeq_RS_2026_11.gff.json.gz",
            "refseq/cdot-1.2.3.refseqgene.json.gz",
        ])

    def test_checked_in_yaml(self):
        """ The newest annotation release of every consortium and build in cdot_transcripts.yaml is shipped """
        config = load_config()
        paths = release_asset_paths(config, "1.2.3")
        self.assertEqual(len(paths), len(set(paths)))
        for annotation_consortium, builds in config.items():
            for genome_build, sources in builds.items():
                releases = annotation_releases(sources)
                self.assertTrue(releases, f"{annotation_consortium} {genome_build} has no annotation release")
                shipped = [p for p in paths if p.startswith(f"{annotation_consortium}/{genome_build}/")]
                self.assertEqual(len(shipped), min(SINGLE_RELEASES_PER_BUILD, len(releases)))
                self.assertIn(f"{annotation_consortium}/{genome_build}/cdot-1.2.3.{releases[-1]}.json.gz", shipped)
