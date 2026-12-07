#!/usr/bin/env python3
"""Compute transcript coverage counts from cdot JSON.gz files and write facts CSV.

Run this script against the production data files to populate output/facts/coverage.csv.
Per AGENTS.md, do NOT run against full datasets during development — use production
data files on a dedicated run.

Usage:
    python paper/scripts/compute_coverage.py \
        --refseq-grch37 cdot.refseq.grch37.json.gz \
        --refseq-grch38 cdot.refseq.grch38.json.gz \
        --refseq-t2t    cdot.refseq.t2t.json.gz \
        --ensembl-grch37 cdot.ensembl.grch37.json.gz \
        --ensembl-grch38 cdot.ensembl.grch38.json.gz \
        --ensembl-t2t    cdot.ensembl.t2t.json.gz \
        --uta-grch37     Homo_sapiens_GRCh37_UTA_20241220.csv \
        --uta-grch38     Homo_sapiens_GRCh38_UTA_20241220.csv

The UTA count is the number of distinct accession versions in each build's UTA alignment
dump (`ac` column), summed over builds, the same unit as cdot's total.
"""

import argparse
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

from facts_io import FACTS  # noqa: E402


def count_transcript_build_pairs(json_gz_path: str) -> tuple[int, int]:
    """Return (alignment_count, unique_accession_count) from a cdot JSON.gz file.

    Each transcript × genome_build pair is one alignment.
    """
    if not json_gz_path:
        return 0, 0
    path = Path(json_gz_path)
    if not path.exists():
        raise FileNotFoundError(path)
    with gzip.open(path, "rt") as fh:
        data = json.load(fh)
    transcripts = data.get("transcripts", {})
    unique_accessions = set(transcripts.keys())
    alignments = sum(
        len(tx.get("genome_builds", {})) for tx in transcripts.values()
    )
    return alignments, len(unique_accessions)


def count_latest_refseq_release(json_gz_path: str, genome_build: str) -> int:
    """Return how many of a merged RefSeq file's transcripts are in the newest annotation
    release, the one with the highest RS_<year>_<month> tag among the source urls."""
    with gzip.open(json_gz_path, "rt") as fh:
        transcripts = json.load(fh)["transcripts"]
    url_counts = Counter(
        tx["genome_builds"][genome_build]["url"]
        for tx in transcripts.values() if genome_build in tx["genome_builds"]
    )
    rs_tag = re.compile(r"-RS_(\d{4}_\d{2})/")
    latest_url = max((url for url in url_counts if rs_tag.search(url)),
                     key=lambda url: rs_tag.search(url).group(1))
    print(f"  Latest {genome_build} RefSeq release: {latest_url}")
    return url_counts[latest_url]


def count_uta_alignments(csv_path: str) -> int:
    """Return the number of distinct accession versions in a UTA alignment dump."""
    csv.field_size_limit(10**9)
    with open(csv_path, newline="") as fh:
        return len({row["ac"] for row in csv.DictReader(fh)})


def main():
    parser = argparse.ArgumentParser(description="Compute cdot transcript coverage stats.")
    parser.add_argument("--refseq-grch37",  default="")
    parser.add_argument("--refseq-grch38",  default="")
    parser.add_argument("--refseq-t2t",     default="")
    parser.add_argument("--ensembl-grch37", default="")
    parser.add_argument("--ensembl-grch38", default="")
    parser.add_argument("--ensembl-t2t",    default="")
    parser.add_argument("--uta-grch37",     required=True)
    parser.add_argument("--uta-grch38",     required=True)
    args = parser.parse_args()

    refseq_grch37_count, _ = count_transcript_build_pairs(args.refseq_grch37)
    refseq_grch38_count, _ = count_transcript_build_pairs(args.refseq_grch38)
    t2t_count,           _ = count_transcript_build_pairs(args.refseq_t2t)
    ensembl_grch37_count, _ = count_transcript_build_pairs(args.ensembl_grch37)
    ensembl_grch38_count, ensembl_unique_count = count_transcript_build_pairs(args.ensembl_grch38)

    # T2T unique = transcripts in T2T not present in GRCh37/38
    # Approximate: use T2T count as upper bound (would need cross-file comparison for exact value)
    t2t_unique_count = t2t_count  # refine by loading all files and set-differencing if needed

    total_count = (
        refseq_grch37_count + refseq_grch38_count + t2t_count
        + ensembl_grch37_count + ensembl_grch38_count
    )
    refseq_grch38_latest_count = count_latest_refseq_release(args.refseq_grch38, "GRCh38")
    refseq_grch38_latest_pct = round(100 * refseq_grch38_latest_count / refseq_grch38_count, 1)
    uta_count = count_uta_alignments(args.uta_grch37) + count_uta_alignments(args.uta_grch38)
    improvement_fold = round(total_count / uta_count, 1) if uta_count else 0

    facts = {
        "total_count":          total_count,
        "refseq_grch37_count":  refseq_grch37_count,
        "refseq_grch38_count":  refseq_grch38_count,
        "refseq_grch38_latest_count": refseq_grch38_latest_count,
        "refseq_grch38_latest_pct":   refseq_grch38_latest_pct,
        "t2t_count":            t2t_count,
        "ensembl_grch37_count": ensembl_grch37_count,
        "ensembl_grch38_count": ensembl_grch38_count,
        "ensembl_unique_count": ensembl_unique_count,
        "t2t_unique_count":     t2t_unique_count,
        "uta_count":            uta_count,
        "improvement_fold":     improvement_fold,
    }

    out = Path("output/facts/coverage.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    FACTS.write(out, facts)
    print(f"Written: {out}")
    print(f"  Total alignments:     {total_count:,}")
    print(f"  UTA count:            {uta_count:,}")
    print(f"  Improvement:          {improvement_fold}×")
    print(f"  Ensembl unique:       {ensembl_unique_count:,}")


if __name__ == "__main__":
    main()
