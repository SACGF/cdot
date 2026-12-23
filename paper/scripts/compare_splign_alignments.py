#!/usr/bin/env python3
"""How often cdot's own splign alignments agree with VVTA's.

For each alignment cdot made itself (``aligned_by``) in the merged RefSeq files, where VVTA
has a splign alignment of the same transcript version to the same contig, the 2
agree when every exon has the same transcript and genomic coordinates and the same gaps.
Matches and mismatches are not told apart (VVTA's CIGARs mark mismatches with ``X``, cdot's
do not), so a CIGAR is compared with ``=`` and ``X`` read as one match op. ``same_exons``
also counts the pairs whose exons have the same coordinates and the same indels, where only
the place of an indel differs (eg one side or the other of a repeat): ``gap_moved`` counts those, and ``differ`` the pairs
whose exon coordinates or indels differ.

    python paper/scripts/compare_splign_alignments.py \
        --refseq cdot-0.2.41.refseq.GRCh37.json.gz ... \
        --vvta-uri postgresql://user@host:5432/vvta/vvta_2025_02 \
        --out output/facts/splign_comparison.csv
"""

import argparse
import re

import psycopg2
from cdot import models
from cdot.hgvs.dataproviders.json_data_provider import JSONDataProvider

from facts_io import FACTS  # noqa: E402


def cigar_ops(cigar: str) -> tuple:
    """The CIGAR's ops with = and X merged into M"""
    ops = []
    for length, op in re.findall(r"(\d+)([=XMID])", cigar):
        op = "M" if op in "=XM" else op
        if ops and ops[-1][1] == op:
            ops[-1][0] += int(length)
        else:
            ops.append([int(length), op])
    return tuple((length, op) for length, op in ops)


def exon_key(exons) -> tuple:
    return tuple(sorted((e["tx_start_i"], e["tx_end_i"], e["alt_start_i"], e["alt_end_i"], cigar_ops(e["cigar"]))
                        for e in exons))


def same_exons_key(key: tuple) -> tuple:
    """exon_key without the lengths of the match ops, so an indel may sit anywhere in its exon"""
    return tuple(exon[:4] + (tuple(op if op[1] != "M" else "M" for op in exon[4]),) for exon in key)


def cdot_splign_alignments(json_gz_path: str) -> dict:
    """{(tx_ac, alt_ac): exon_key} of the chromosome alignments cdot made itself"""
    provider = JSONDataProvider([json_gz_path])
    alignments = {}
    for tx_ac, transcript in provider.transcripts.items():
        for build in transcript.genome_builds.values():
            for contig, alignment in models.get_alignments(build):
                if alignment.aligned_by and contig.startswith("NC_"):
                    alignments[(tx_ac, contig)] = exon_key(provider.get_tx_exons(tx_ac, contig, "splign"))
    return alignments


def uta_alignments(uri: str, tx_acs: list) -> dict:
    """{(tx_ac, alt_ac): exon_key} of a UTA-schema database's (eg VVTA's) splign alignments of tx_acs"""
    # uri ends with /<db>/<schema>; psycopg2 wants /<db> and a separate search_path
    dsn, schema = re.match(r"(.*/[^/]+)/([^/]+)$", uri).groups()
    with psycopg2.connect(dsn) as conn, conn.cursor() as cur:
        cur.execute(f"set search_path to {schema}")
        cur.execute("select tx_ac, alt_ac, tx_start_i, tx_end_i, alt_start_i, alt_end_i, cigar from tx_exon_aln_v "
                    "where alt_aln_method = 'splign' and tx_ac = any(%s)", (tx_acs,))
        exons = {}
        for tx_ac, alt_ac, tx_start_i, tx_end_i, alt_start_i, alt_end_i, cigar in cur:
            exons.setdefault((tx_ac, alt_ac), []).append(
                {"tx_start_i": tx_start_i, "tx_end_i": tx_end_i, "alt_start_i": alt_start_i,
                 "alt_end_i": alt_end_i, "cigar": cigar})
    return {key: exon_key(e) for key, e in exons.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--refseq", nargs="+", required=True, help="merged RefSeq cdot JSON.gz files")
    parser.add_argument("--vvta-uri", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    cdot = {}
    for filename in args.refseq:
        cdot.update(cdot_splign_alignments(filename))
    tx_acs = sorted({tx_ac for tx_ac, _ in cdot})
    print(f"cdot's own chromosome alignments: {len(cdot):,} of {len(tx_acs):,} transcript versions")

    facts = {"n_cdot_splign": len(cdot)}
    for name, uri in (("vvta", args.vvta_uri),):
        other = uta_alignments(uri, tx_acs)
        compared = [key for key in cdot if key in other]
        agree = sum(cdot[key] == other[key] for key in compared)
        facts[f"n_{name}_compared"] = len(compared)
        facts[f"n_{name}_agree"] = agree
        same_exons = sum(same_exons_key(cdot[key]) == same_exons_key(other[key]) for key in compared)
        facts[f"{name}_agree_pct"] = round(100 * agree / len(compared), 1) if compared else 0.0
        facts[f"n_{name}_same_exons"] = same_exons
        facts[f"n_{name}_gap_moved"] = same_exons - agree
        facts[f"n_{name}_differ"] = len(compared) - same_exons
        facts[f"{name}_same_exons_pct"] = round(100 * same_exons / len(compared), 1) if compared else 0.0
        print(f"{name}: {len(compared):,} compared, {agree:,} agree, {same_exons:,} with the same exons")
    FACTS.write(args.out, facts)


if __name__ == "__main__":
    main()
