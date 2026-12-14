""" #324 - Data providers can use only alignments from official releases, not those cdot made (aligned_by) """
import io
import json

import pytest
from hgvs.exceptions import HGVSDataNotAvailableError

from cdot.hgvs.dataproviders import JSONDataProvider, RESTDataProvider
from generate_transcript_data.json_schema_version import JSON_SCHEMA_VERSION

CHR1_37, CHR1_38, PATCH_38 = "NC_000001.10", "NC_000001.11", "NW_009646194.1"
CHRX_38, CHRY_38 = "NC_000023.11", "NC_000024.10"
SCAFFOLD_ONLY = "NM_900001.1"  # cdot aligned GRCh38 chr1, NCBI only on a patch
OTHER_BUILD = "NM_900002.1"  # cdot aligned GRCh37, NCBI on GRCh38
CDOT_ONLY = "NM_900003.1"  # Only cdot's alignment
CDOT_PAR = "NM_900004.1"  # cdot aligned chrX and the chrY copy


def _build(contig, start, **kwargs):
    return {"contig": contig, "strand": "+", "exons": [[start, start + 100, 0, 1, 100, None]],
            "start": start, "stop": start + 100, **kwargs}


SPLIGN = {"aligned_by": "splign 2.1.0", "url": "cdot_splign_alignments.json.gz",
          "genome_mismatch": {"alignment": {"num_mismatch": 1}}}
TRANSCRIPTS = {
    SCAFFOLD_ONLY: {"genome_builds": {"GRCh38": _build(CHR1_38, 1000, **SPLIGN, other_chroms=[PATCH_38],
                                                       alt_alignments={PATCH_38: [_build(PATCH_38, 500)]})}},
    OTHER_BUILD: {"genome_builds": {"GRCh37": _build(CHR1_37, 1000, **SPLIGN), "GRCh38": _build(CHR1_38, 5000)}},
    CDOT_ONLY: {"genome_builds": {"GRCh38": _build(CHR1_38, 1000, **SPLIGN)}},
    CDOT_PAR: {"genome_builds": {"GRCh38": _build(CHRX_38, 1000, **SPLIGN, other_chroms=[CHRY_38], alt_alignments={
        CHRY_38: [_build(CHRY_38, 500, aligned_by="splign 2.1.0")]})}},
}
for tx_ac, tx in TRANSCRIPTS.items():
    tx.update({"id": tx_ac, "gene_name": "GENE"})


def _json_provider(**kwargs):
    data = {"cdot_version": JSON_SCHEMA_VERSION, "genome_builds": ["GRCh37", "GRCh38"],
            "transcripts": TRANSCRIPTS, "genes": {}}
    return JSONDataProvider([io.BytesIO(json.dumps(data).encode())], **kwargs)


def _rest_provider(**kwargs):
    hdp = RESTDataProvider(url="https://example.org", **kwargs)

    def get_from_url(url):
        accession = url.rsplit("/", 1)[1]
        if "." in accession:
            return json.loads(json.dumps(TRANSCRIPTS.get(accession)))
        return {tx_ac: tx for tx_ac, tx in TRANSCRIPTS.items() if tx_ac.startswith(accession + ".")}

    hdp._get_from_url = get_from_url
    return hdp


@pytest.fixture(params=[_json_provider, _rest_provider], ids=["json", "rest"])
def make_provider(request):
    return request.param


def _mapping_contigs(hdp, tx_ac):
    return [mo["alt_ac"] for mo in hdp.get_tx_mapping_options(tx_ac)]


def test_default_uses_cdot_alignments(make_provider):
    hdp = make_provider()
    assert _mapping_contigs(hdp, SCAFFOLD_ONLY) == [CHR1_38, PATCH_38]
    assert _mapping_contigs(hdp, OTHER_BUILD) == [CHR1_37, CHR1_38]
    assert _mapping_contigs(hdp, CDOT_ONLY) == [CHR1_38]


def test_scaffold_alignment_becomes_primary(make_provider):
    hdp = make_provider(official_alignments_only=True)
    assert _mapping_contigs(hdp, SCAFFOLD_ONLY) == [PATCH_38]
    assert [e["alt_start_i"] for e in hdp.get_tx_exons(SCAFFOLD_ONLY, PATCH_38, "splign")] == [500]
    with pytest.raises(HGVSDataNotAvailableError):
        hdp.get_tx_info(SCAFFOLD_ONLY, CHR1_38, "splign")
    build = hdp.get_transcript(SCAFFOLD_ONLY)["genome_builds"]["GRCh38"]
    assert (build.get("aligned_by"), build.get("genome_mismatch"), build.get("alt_alignments")) == (None, None, None)


def test_build_without_alt_alignment_left_out(make_provider):
    hdp = make_provider(official_alignments_only=True)
    assert _mapping_contigs(hdp, OTHER_BUILD) == [CHR1_38]
    assert hdp.get_tx_versions("NM_900002", "GRCh37") == []
    assert hdp.get_tx_versions("NM_900002", "GRCh38") == [1]
    assert hdp.get_transcript(CDOT_ONLY) is None
    assert hdp.get_transcript(CDOT_PAR) is None
    assert hdp.get_tx_versions("NM_900003") == []


def test_json_region_query():
    hdp = _json_provider(official_alignments_only=True)
    assert hdp.get_tx_for_region(CHR1_38, "splign", 1000, 1100) == []
    assert [tx["tx_ac"] for tx in hdp.get_tx_for_region(PATCH_38, "splign", 500, 600)] == [SCAFFOLD_ONLY]
