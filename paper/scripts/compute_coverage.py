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
        --refseq-grch38-latest cdot.Homo_sapiens_GRCh38_RefSeq_RS_2026_11.gff.json.gz \
        --uta-facts      paper/empirical_results/uta_alignments.csv

The UTA count is the committed total of count_uta_alignments.py: every versioned transcript
UTA has aligned to the same 3 genome builds, in the same unit as cdot's total.

Each file's "in latest release" count is the transcripts of its newest annotation release.
With --<file>-latest (that release's own cdot JSON) it is the transcripts in that file.
Without it, it is the transcripts whose primary alignment is from that release, which
leaves out a transcript the release has only on a patch or alt locus when an earlier
release had it on a chromosome (the merge keeps the chromosome alignment as the primary one).
"""

import argparse
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

from facts_io import FACTS, read_facts  # noqa: E402


# The release a source url is from: RefSeq "-RS_2025_08/", Ensembl "release-116/" or (T2T)
# "geneset/2022_07/".
RELEASE_PATTERN = re.compile(r"(?:-RS_|release-|geneset/)(\d+)(?:_(\d+))?/")


def release_key(url: str) -> tuple:
    """Sort key that puts the newest annotation release last. Urls with no release tag (the
    oldest RefSeq files, UTA) sort first."""
    m = RELEASE_PATTERN.search(url)
    return tuple(int(g) for g in m.groups(default="0")) if m else ()


def load_transcripts(json_gz_path: str) -> dict:
    path = Path(json_gz_path)
    if not path.exists():
        raise FileNotFoundError(path)
    with gzip.open(path, "rt") as fh:
        return json.load(fh).get("transcripts", {})


def count_in_release(transcripts: dict, latest_json_gz_path: str, latest_url: str) -> int:
    """How many alignments of a merged file's ``transcripts`` are in its newest annotation
    release, given that release's own cdot JSON.gz file."""
    latest_transcripts = load_transcripts(latest_json_gz_path)
    urls = {build_data["url"]
            for tx in latest_transcripts.values() for build_data in tx.get("genome_builds", {}).values()}
    if urls != {latest_url}:
        raise ValueError(f"{latest_json_gz_path} is from {sorted(urls)}, but the newest release "
                         f"in the merged file is {latest_url}")
    if missing := set(latest_transcripts) - set(transcripts):
        raise ValueError(f"{len(missing)} transcripts of {latest_json_gz_path} are not in the "
                         f"merged file, eg {sorted(missing)[:5]}")
    return sum(len(tx.get("genome_builds", {})) for tx in latest_transcripts.values())


def alignment_sources(transcripts: dict) -> tuple[Counter, set]:
    """How many alignments of a merged file have an alignment gap in an exon (``gapped``), and where
    those of a RefSeq file come from: ``cdot_aligned`` (made by cdot,
    ``aligned_by``), ``knownrefseq`` (from NCBI's archived knownrefseq_alignments), and for curated NM_/NR_ versions ``historical`` (a chromosome alignment
    from NCBI's historical alignments file) and ``no_official_chromosome`` (no official
    alignment to a chromosome: cdot aligned it, or it is on a patch or alt scaffold only).
    Also returns the NM_/NR_ versions whose only official alignments are on a patch or alt
    scaffold."""
    counts = Counter()
    scaffold_only = set()
    for tx_id, tx in transcripts.items():
        for build_data in tx.get("genome_builds", {}).values():
            counts["gapped"] += any(exon[5] for exon in build_data["exons"])
            counts["cdot_aligned"] += bool(build_data.get("aligned_by"))
            counts["knownrefseq"] += "_knownrefseq_alignments" in build_data["url"]
            if tx_id.startswith(("NM_", "NR_")):
                on_chromosome = build_data["contig"].startswith("NC_") and not build_data.get("aligned_by")
                counts["historical"] += on_chromosome and "_historical/" in build_data["url"]
                counts["no_official_chromosome"] += not on_chromosome
                official_contigs = [] if build_data.get("aligned_by") else [build_data["contig"]]
                official_contigs += [contig for contig, alignments in (build_data.get("alt_alignments") or {}).items()
                                     for a in alignments if not a.get("aligned_by")]
                if not on_chromosome and any(not c.startswith("NC_") for c in official_contigs):
                    scaffold_only.add(tx_id)
    return counts, scaffold_only


def count_transcript_build_pairs(json_gz_path: str, latest_json_gz_path: str = "") -> tuple[int, set, int, tuple]:
    """Return (alignment_count, accessions, latest_release_count, sources) from a cdot JSON.gz
    file, where sources is :func:`alignment_sources`.

    Each transcript × genome_build pair is one alignment. latest_release_count is how many
    of them are in the file's newest annotation release: the transcripts of
    ``latest_json_gz_path`` (that release's own cdot file) when it is given, otherwise those
    whose primary alignment is from that release.
    """
    if not json_gz_path:
        return 0, set(), 0, (Counter(), set())
    transcripts = load_transcripts(json_gz_path)
    url_counts = Counter(
        build_data["url"]
        for tx in transcripts.values() for build_data in tx.get("genome_builds", {}).values()
    )
    latest_url = max(url_counts, key=release_key)
    latest_count = url_counts[latest_url]
    name = Path(json_gz_path).name
    if latest_json_gz_path:
        in_release = count_in_release(transcripts, latest_json_gz_path, latest_url)
        print(f"  {name}: latest release {latest_url}: {in_release:,} transcripts, "
              f"{latest_count:,} of them as the primary alignment")
        latest_count = in_release
    else:
        print(f"  {name}: latest release {latest_url}")
    return sum(url_counts.values()), set(transcripts), latest_count, alignment_sources(transcripts)


def read_acs(csv_path: str) -> set:
    """The ``ac`` column of a CSV."""
    csv.field_size_limit(10**9)
    with open(csv_path) as f:
        return {row["ac"] for row in csv.DictReader(f)}


def main():
    parser = argparse.ArgumentParser(description="Compute cdot transcript coverage stats.")
    parser.add_argument("--refseq-grch37",  default="")
    parser.add_argument("--refseq-grch38",  default="")
    parser.add_argument("--refseq-t2t",     default="")
    parser.add_argument("--ensembl-grch37", default="")
    parser.add_argument("--ensembl-grch38", default="")
    parser.add_argument("--ensembl-t2t",    default="")
    for name in ("refseq-grch37", "refseq-grch38", "refseq-t2t", "ensembl-grch37", "ensembl-grch38", "ensembl-t2t"):
        parser.add_argument(f"--{name}-latest", default="",
                            help=f"cdot JSON.gz of the newest annotation release in --{name}")
    parser.add_argument("--uta-facts",      required=True)
    parser.add_argument("--vvta-facts",     required=True)
    parser.add_argument("--vvta-grch38-acs", required=True,
                        help="accessions VVTA aligns to a GRCh38 chromosome (count_uta_alignments.py --grch38-acs-out)")
    parser.add_argument("--uta-grch38-csv", required=True, help="UTA's GRCh38 alignment dump (ac column)")
    args = parser.parse_args()

    refseq_grch37_count, refseq_grch37_ids, refseq_grch37_latest, refseq_grch37_splign = count_transcript_build_pairs(
        args.refseq_grch37, args.refseq_grch37_latest)
    refseq_grch38_count, refseq_grch38_ids, refseq_grch38_latest, refseq_grch38_splign = count_transcript_build_pairs(
        args.refseq_grch38, args.refseq_grch38_latest)
    t2t_count, t2t_ids, t2t_latest, t2t_splign = count_transcript_build_pairs(args.refseq_t2t, args.refseq_t2t_latest)
    ensembl_grch37_count, ensembl_grch37_ids, ensembl_grch37_latest, ensembl_grch37_sources = count_transcript_build_pairs(
        args.ensembl_grch37, args.ensembl_grch37_latest)
    ensembl_grch38_count, ensembl_grch38_ids, ensembl_grch38_latest, ensembl_grch38_sources = count_transcript_build_pairs(
        args.ensembl_grch38, args.ensembl_grch38_latest)
    ensembl_t2t_count, ensembl_t2t_ids, ensembl_t2t_latest, ensembl_t2t_sources = count_transcript_build_pairs(
        args.ensembl_t2t, args.ensembl_t2t_latest)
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
    uta_facts = read_facts(args.uta_facts)
    uta_count = uta_facts["total_count"]
    improvement_fold = round(total_count / uta_count, 1) if uta_count else 0
    # RefSeq on GRCh37 and GRCh38 only, against UTA's alignments to the same 2 builds
    refseq_grch37_grch38_count = refseq_grch37_count + refseq_grch38_count
    uta_grch37_grch38_count = uta_facts["grch37_count"] + uta_facts["grch38_count"]
    vvta_facts = read_facts(args.vvta_facts)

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
        "refseq_grch37_grch38_count": refseq_grch37_grch38_count,
        "uta_grch37_grch38_count":    uta_grch37_grch38_count,
        "refseq_grch37_grch38_fold":  round(refseq_grch37_grch38_count / uta_grch37_grch38_count, 1),
        "vvta_count":                 vvta_facts["total_count"],
        "vvta_fold":                  round(total_count / vvta_facts["total_count"], 1),
        "vvta_refseq_grch37_grch38_count": vvta_facts["refseq_grch37_grch38_count"],
        "refseq_grch37_grch38_vvta_fold":
            round(refseq_grch37_grch38_count / vvta_facts["refseq_grch37_grch38_count"], 1),
        # Alignments cdot made itself with splign (aligned_by), for versions no source places on a chromosome
        "refseq_grch37_splign_count": refseq_grch37_splign[0]["cdot_aligned"],
        "refseq_grch38_splign_count": refseq_grch38_splign[0]["cdot_aligned"],
        "t2t_splign_count":           t2t_splign[0]["cdot_aligned"],
        "splign_count":               sum(c["cdot_aligned"] for c, _ in (refseq_grch37_splign, refseq_grch38_splign, t2t_splign)),
        # Alignments with a gap (an indel between transcript and genome) in an exon
        "refseq_grch37_gapped_count": refseq_grch37_splign[0]["gapped"],
        "refseq_grch37_gapped_pct":   round(100 * refseq_grch37_splign[0]["gapped"] / refseq_grch37_count, 1),
        "refseq_grch38_gapped_count": refseq_grch38_splign[0]["gapped"],
        "refseq_grch38_gapped_pct":   round(100 * refseq_grch38_splign[0]["gapped"] / refseq_grch38_count, 1),
        "ensembl_gapped_count":       sum(c["gapped"] for c, _ in (ensembl_grch37_sources, ensembl_grch38_sources, ensembl_t2t_sources)),
        # Alignments from NCBI's archived knownrefseq_alignments, for versions no annotation release places
        "refseq_grch37_knownrefseq_count": refseq_grch37_splign[0]["knownrefseq"],
        "refseq_grch38_knownrefseq_count": refseq_grch38_splign[0]["knownrefseq"],
        # RefSeq alignments from the annotation releases (Table 1 lists cdot's own and knownrefseq apart)
        "refseq_grch37_official_count": refseq_grch37_count - sum(refseq_grch37_splign[0][k] for k in ("cdot_aligned", "knownrefseq")),
        "refseq_grch38_official_count": refseq_grch38_count - sum(refseq_grch38_splign[0][k] for k in ("cdot_aligned", "knownrefseq")),
        "t2t_official_count":           t2t_count - t2t_splign[0]["cdot_aligned"],
        # Curated (NM_/NR_) GRCh38 versions: chromosome alignments from NCBI's historical file,
        # and versions with no official chromosome alignment
        "refseq_grch38_historical_count":         refseq_grch38_splign[0]["historical"],
        "refseq_grch38_no_official_chrom_count": refseq_grch38_splign[0]["no_official_chromosome"],
        # Versions NCBI places only on a GRCh38 patch or alt scaffold that VVTA aligns to a
        # chromosome and UTA does not: the alignments VariantValidator made itself
        "vvta_scaffold_only_chrom_count": len(
            (refseq_grch38_splign[1] & read_acs(args.vvta_grch38_acs)) - read_acs(args.uta_grch38_csv)),
    }

    # How much of each source's alignments are in its newest annotation release (RefSeq's
    # annotation release ones: a release never holds cdot's own or knownrefseq alignments)
    for name, count, latest in [
        ("refseq_grch37", facts["refseq_grch37_official_count"], refseq_grch37_latest),
        ("refseq_grch38", facts["refseq_grch38_official_count"], refseq_grch38_latest),
        ("t2t", facts["t2t_official_count"], t2t_latest),
        ("ensembl_grch37", ensembl_grch37_count, ensembl_grch37_latest),
        ("ensembl_grch38", ensembl_grch38_count, ensembl_grch38_latest),
        ("ensembl_t2t", ensembl_t2t_count, ensembl_t2t_latest),
    ]:
        facts[f"{name}_latest_count"] = latest
        facts[f"{name}_latest_pct"] = round(100 * latest / count, 1) if count else 0.0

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
