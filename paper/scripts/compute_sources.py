#!/usr/bin/env python3
"""
Count the annotation releases ingested per consortium/build, name the newest RefSeq
one and give the year of the first GRCh38 one and of the last GRCh37 ones, in output/facts/sources.csv (the `sources.*` facts used in Supplementary Methods).

Source of truth is generate_transcript_data/cdot_transcripts.yaml — the committed
list of every RefSeq GFF3 / Ensembl GTF release cdot merges, per genome build.
This is what Supplementary Tables S1/S2 enumerate, so the counts match the paper.

Usage:
    python paper/scripts/compute_sources.py
"""
import re
from pathlib import Path

import yaml
from facts_io import FACTS  # noqa: E402

REPO = Path(__file__).resolve().parent.parent.parent
YAML = REPO / "generate_transcript_data" / "cdot_transcripts.yaml"
OUT = REPO / "output" / "facts" / "sources.csv"

BUILDS = {
    "refseq_grch37":  ("refseq", "GRCh37"),
    "refseq_grch38":  ("refseq", "GRCh38"),
    "refseq_t2t":     ("refseq", "T2T-CHM13v2.0"),
    "ensembl_grch37": ("ensembl", "GRCh37"),
    "ensembl_grch38": ("ensembl", "GRCh38"),
    "ensembl_t2t":    ("ensembl", "T2T-CHM13v2.0"),
}

# The oldest GRCh38 annotation cdot holds is RefSeq Annotation Release 106, whose GFF3
# header says "#!annotation-date 3 February 2014". The yaml has no dates.
GRCH38_FIRST_RELEASE_YEAR = "2014"
# Ensembl's last GRCh37 gene set is release 87 (December 2016): every later GRCh37 release
# still ships GRCh37.87 (docs/checking_for_new_sources.md). The yaml has no dates.
ENSEMBL_GRCH37_LAST_RELEASE_YEAR = "2016"


def join_runs(names):
    """Comma-separated names, with a run of consecutive release numbers as "81–116"."""
    out = []
    for name in names:
        if out and name.isdigit() and out[-1][-1].isdigit() and int(name) == int(out[-1][-1]) + 1:
            out[-1][1:] = [name]
        else:
            out.append([name])
    return ", ".join("–".join(run) if len(run) == 2 and int(run[1]) > int(run[0]) + 1 else ", ".join(run)
                     for run in out)


def main():
    cfg = yaml.safe_load(YAML.read_text())["config"]
    row = {}
    for key, (consortium, build) in BUILDS.items():
        entries = cfg.get(consortium, {}).get(build, {}) or {}
        # An annotation release is an entry with one url. cdot's splign alignments and NCBI's
        # archived knownrefseq_alignments (which need a transcript table) are sources too,
        # but not annotation releases.
        releases = [name for name, v in entries.items() if "url" in v and "transcript_table_url" not in v]
        row[f"{key}_releases"] = len(releases)
        # Release names for Supplementary Tables S1/S2: the yaml key without species, build,
        # consortium and file extension (Homo_sapiens_GRCh38_RefSeq_RS_2023_03.gff -> RS_2023_03)
        row[f"{key}_release_names"] = join_runs(
            re.sub(r"\.(gff3?|gtf)$", "", name.split(f"{build}_", 1)[1]).removeprefix("RefSeq_").removeprefix("Ensembl_")
            for name in releases)
        if key in ("refseq_grch37", "refseq_grch38"):
            row[f"{key}_knownrefseq_files"] = sum(1 for v in entries.values() if "transcript_table_url" in v)
    refseq_urls = [v["url"] for entries in cfg["refseq"].values() for v in entries.values() if "url" in v]
    row["refseq_latest_release"] = max(tag for url in refseq_urls for tag in re.findall(r"RS_\d{4}_\d{2}", url))
    row["grch38_first_release_year"] = GRCH38_FIRST_RELEASE_YEAR
    # RefSeq's last GRCh37 annotation is an update of release 105, dated in its url (105.20220307)
    grch37_urls = [v["url"] for v in cfg["refseq"]["GRCh37"].values() if "url" in v]
    row["ensembl_grch37_last_release_year"] = ENSEMBL_GRCH37_LAST_RELEASE_YEAR
    row["refseq_grch37_last_release_year"] = max(m[:4] for url in grch37_urls for m in re.findall(r"/105\.(\d{8})/", url))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    FACTS.write(OUT, row)
    print(f"Written: {OUT}")
    for k, v in row.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
