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


# The release a source url is from: RefSeq "-RS_2025_08/", Ensembl "release-116/" or (T2T)
# "geneset/2022_07/".
RELEASE_PATTERN = re.compile(r"(?:-RS_|release-|geneset/)(\d+)(?:_(\d+))?/")


def release_key(url: str) -> tuple:
    """Sort key that puts the newest annotation release last. Urls with no release tag (the
    oldest RefSeq files, UTA) sort first."""
    m = RELEASE_PATTERN.search(url)
    return tuple(int(g) for g in m.groups(default="0")) if m else ()


def count_transcript_build_pairs(json_gz_path: str) -> tuple[int, set, int, str]:
    """Return (alignment_count, accessions, latest_release_count, latest_release_url) from a
    cdot JSON.gz file.

    Each transcript × genome_build pair is one alignment. latest_release_count is how many
    of them come from the file's newest annotation release.
    """
    if not json_gz_path:
        return 0, set(), 0, ""
    path = Path(json_gz_path)
    if not path.exists():
        raise FileNotFoundError(path)
    with gzip.open(path, "rt") as fh:
        data = json.load(fh)
    transcripts = data.get("transcripts", {})
    url_counts = Counter(
        build_data["url"]
        for tx in transcripts.values() for build_data in tx.get("genome_builds", {}).values()
    )
    latest_url = max(url_counts, key=release_key)
    print(f"  {path.name}: latest release {latest_url}")
    return sum(url_counts.values()), set(transcripts), url_counts[latest_url], latest_url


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

    refseq_grch37_count, refseq_grch37_ids, refseq_grch37_latest, _ = count_transcript_build_pairs(args.refseq_grch37)
    refseq_grch38_count, refseq_grch38_ids, refseq_grch38_latest, refseq_grch38_url = count_transcript_build_pairs(args.refseq_grch38)
    t2t_count, t2t_ids, t2t_latest, _ = count_transcript_build_pairs(args.refseq_t2t)
    ensembl_grch37_count, ensembl_grch37_ids, ensembl_grch37_latest, _ = count_transcript_build_pairs(args.ensembl_grch37)
    ensembl_grch38_count, ensembl_grch38_ids, ensembl_grch38_latest, _ = count_transcript_build_pairs(args.ensembl_grch38)
    ensembl_t2t_count, ensembl_t2t_ids, ensembl_t2t_latest, _ = count_transcript_build_pairs(args.ensembl_t2t)
    ensembl_unique_count = len(ensembl_grch38_ids)
    # A transcript version aligned to several builds is one alignment per build, counted once here
    distinct_count = len(refseq_grch37_ids | refseq_grch38_ids | t2t_ids
                         | ensembl_grch37_ids | ensembl_grch38_ids | ensembl_t2t_ids)

    # RefSeq and Ensembl alignments to T2T
    t2t_unique_count = t2t_count + ensembl_t2t_count

    total_count = (
        refseq_grch37_count + refseq_grch38_count + t2t_count
        + ensembl_grch37_count + ensembl_grch38_count + ensembl_t2t_count
    )
    uta_count = count_uta_alignments(args.uta_grch37) + count_uta_alignments(args.uta_grch38)
    improvement_fold = round(total_count / uta_count, 1) if uta_count else 0

    facts = {
        "total_count":          total_count,
        "distinct_count":       distinct_count,
        "refseq_grch37_count":  refseq_grch37_count,
        "refseq_grch38_count":  refseq_grch38_count,
        "t2t_count":            t2t_count,
        "ensembl_grch37_count": ensembl_grch37_count,
        "ensembl_grch38_count": ensembl_grch38_count,
        "ensembl_t2t_count":    ensembl_t2t_count,
        "ensembl_unique_count": ensembl_unique_count,
        "t2t_unique_count":     t2t_unique_count,
        "uta_count":            uta_count,
        "improvement_fold":     improvement_fold,
    }

    # How much of each file is in its newest annotation release
    for name, count, latest in [
        ("refseq_grch37", refseq_grch37_count, refseq_grch37_latest),
        ("refseq_grch38", refseq_grch38_count, refseq_grch38_latest),
        ("t2t", t2t_count, t2t_latest),
        ("ensembl_grch37", ensembl_grch37_count, ensembl_grch37_latest),
        ("ensembl_grch38", ensembl_grch38_count, ensembl_grch38_latest),
        ("ensembl_t2t", ensembl_t2t_count, ensembl_t2t_latest),
    ]:
        facts[f"{name}_latest_count"] = latest
        facts[f"{name}_latest_pct"] = round(100 * latest / count, 1) if count else 0.0

    facts["refseq_grch38_latest_release"] = re.search(r"RS_\d{4}_\d{2}", refseq_grch38_url).group(0)

    out = Path("output/facts/coverage.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    FACTS.write(out, facts)
    print(f"Written: {out}")
    print(f"  Total alignments:     {total_count:,}")
    print(f"  Distinct versions:    {distinct_count:,}")
    print(f"  UTA count:            {uta_count:,}")
    print(f"  Improvement:          {improvement_fold}×")
    print(f"  Ensembl unique:       {ensembl_unique_count:,}")


if __name__ == "__main__":
    main()
