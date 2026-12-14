""" #331 - Data providers can make the alignment closest to the genome the primary one """
import io
import json

import pytest
from typing import Callable, Optional

from cdot.hgvs.dataproviders import JSONDataProvider, RESTDataProvider
from cdot.hgvs.dataproviders.json_data_provider import AbstractJSONDataProvider

CHR1, PATCH, ALT_LOCUS = "NC_000001.11", "NW_009646194.1", "NT_187361.1"
SCAFFOLD_ONLY = "NM_900001.1"  # cdot aligned chr1 with a mismatch, NCBI perfectly on a patch
CHROMOSOME_BEST = "NM_900002.1"  # Perfect on chr1, a gap on the alt locus
BOTH_CDOT = "NM_900003.1"  # cdot aligned both, the alt locus copy is perfect


def _alignment(start: int, num_mismatch: Optional[int] = None, **kwargs) -> dict:
    alignment = {"strand": "+", "exons": [[start, start + 100, 0, 1, 100, None]], "start": start,
                 "stop": start + 100, **kwargs}
    if num_mismatch:
        alignment["genome_mismatch"] = {"alignment": {"num_mismatch": num_mismatch}}
    return alignment


def _build(contig: str, primary: dict, **alt_alignments: dict) -> dict:
    return {"url": "source.gff", "contig": contig, **primary, "other_chroms": sorted(alt_alignments),
            "alt_alignments": {c: [a] for c, a in alt_alignments.items()}}


SPLIGN = {"aligned_by": "splign 2.1.0"}
TRANSCRIPTS = {
    SCAFFOLD_ONLY: {"genome_builds": {"GRCh38": _build(CHR1, _alignment(1000, 1, **SPLIGN),
                                                       **{PATCH: _alignment(500)})}},
    CHROMOSOME_BEST: {"genome_builds": {"GRCh38": _build(CHR1, _alignment(1000),
                                                         **{ALT_LOCUS: _alignment(500, 2)})}},
    BOTH_CDOT: {"genome_builds": {"GRCh38": _build(CHR1, _alignment(1000, 1, **SPLIGN),
                                                   **{ALT_LOCUS: _alignment(500, **SPLIGN)})}},
}
for tx_ac, tx in TRANSCRIPTS.items():
    tx.update({"id": tx_ac, "gene_name": "GENE"})


def _json_provider(cdot_version: str = "0.2.41", **kwargs) -> JSONDataProvider:
    data = {"cdot_version": cdot_version, "genome_builds": ["GRCh38"], "transcripts": TRANSCRIPTS, "genes": {}}
    return JSONDataProvider([io.BytesIO(json.dumps(data).encode())], **kwargs)


def _rest_provider(**kwargs) -> RESTDataProvider:
    hdp = RESTDataProvider(url="https://example.org", **kwargs)
    hdp._get_from_url = lambda url: json.loads(json.dumps(TRANSCRIPTS.get(url.rsplit("/", 1)[1])))
    hdp.capabilities = {"data_version": "0.2.41"}
    return hdp


@pytest.fixture(params=[_json_provider, _rest_provider], ids=["json", "rest"])
def make_provider(request) -> Callable[..., AbstractJSONDataProvider]:
    return request.param


def _mapping_contigs(hdp: AbstractJSONDataProvider, tx_ac: str) -> list[str]:
    return [mo["alt_ac"] for mo in hdp.get_tx_mapping_options(tx_ac)]


def test_default_keeps_primary_alignment(make_provider):
    hdp = make_provider()
    assert _mapping_contigs(hdp, SCAFFOLD_ONLY) == [CHR1, PATCH]
    assert _mapping_contigs(hdp, CHROMOSOME_BEST) == [CHR1, ALT_LOCUS]


def test_best_alignment_on_scaffold(make_provider):
    hdp = make_provider(best_alignment=True)
    assert _mapping_contigs(hdp, SCAFFOLD_ONLY) == [PATCH, CHR1]
    assert [e["alt_start_i"] for e in hdp.get_tx_exons(SCAFFOLD_ONLY, PATCH, "splign")] == [500]
    assert [e["alt_start_i"] for e in hdp.get_tx_exons(SCAFFOLD_ONLY, CHR1, "splign")] == [1000]
    build = hdp.get_transcript(SCAFFOLD_ONLY)["genome_builds"]["GRCh38"]
    assert (build["contig"], build.get("aligned_by"), build.get("genome_mismatch"), build.get("url")) == \
        (PATCH, None, None, None)
    assert build["other_chroms"] == [CHR1]
    chr1 = build["alt_alignments"][CHR1][0]
    assert (chr1["aligned_by"], chr1["genome_mismatch"]["alignment"]) == ("splign 2.1.0", {"num_mismatch": 1})


def test_best_alignment_on_chromosome(make_provider):
    hdp = make_provider(best_alignment=True)
    assert _mapping_contigs(hdp, CHROMOSOME_BEST) == [CHR1, ALT_LOCUS]
    assert hdp.get_transcript(CHROMOSOME_BEST)["genome_builds"]["GRCh38"]["url"] == "source.gff"


def test_best_alignment_keeps_aligned_by(make_provider):
    hdp = make_provider(best_alignment=True)
    build = hdp.get_transcript(BOTH_CDOT)["genome_builds"]["GRCh38"]
    assert (build["contig"], build["aligned_by"], build["url"]) == (ALT_LOCUS, "splign 2.1.0", "source.gff")


def test_best_of_official_alignments(make_provider):
    hdp = make_provider(best_alignment=True, official_alignments_only=True)
    assert _mapping_contigs(hdp, SCAFFOLD_ONLY) == [PATCH]
    assert hdp.get_transcript(BOTH_CDOT) is None


def test_json_old_data():
    with pytest.raises(ValueError, match="0.2.41"):
        _json_provider(cdot_version="0.2.40", best_alignment=True)
