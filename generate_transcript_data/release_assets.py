#!/usr/bin/env python3
"""
Lists the files a data release ships, from cdot_transcripts.yaml, one path per line relative to
the directory the data was built in.

A release ships, for each annotation consortium: the all-builds file, the merged file of each
genome build, and the files of the newest SINGLE_RELEASES_PER_BUILD annotation releases of each
genome build. RefSeq also has the RefSeqGene file.

Usage (PYTHONPATH is the repository root):
    generate_transcript_data/release_assets.py [--data-dir DIR]
"""
import os
from argparse import ArgumentParser

import yaml

from generate_transcript_data.json_schema_version import JSON_SCHEMA_VERSION

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# How many annotation releases of each consortium and genome build are shipped as a file of their own
SINGLE_RELEASES_PER_BUILD = 2


def load_config() -> dict:
    with open(os.path.join(BASE_DIR, "cdot_transcripts.yaml")) as f:
        return yaml.safe_load(f)["config"]


def annotation_releases(sources: dict) -> list[str]:
    """ Names of the sources that are one annotation release (a GTF/GFF3 url), in the order
        listed, which is oldest first. UTA and multiple url sources are not releases """
    return [name for name, source in sources.items() if "url" in source]


def release_asset_paths(config: dict, data_version: str = JSON_SCHEMA_VERSION) -> list[str]:
    """ config is the "config" section of cdot_transcripts.yaml: {consortium: {genome_build: {name: source}}} """
    genome_builds = sorted({genome_build for builds in config.values() for genome_build in builds})
    all_builds_label = "_".join(genome_builds).lower()
    prefix = f"cdot-{data_version}"
    paths = []
    for annotation_consortium in sorted(config):
        builds = config[annotation_consortium]
        paths.append(f"{annotation_consortium}/{prefix}.all-builds-{annotation_consortium}-{all_builds_label}.json.gz")
        for genome_build in sorted(builds):
            paths.append(f"{annotation_consortium}/{prefix}.{annotation_consortium}.{genome_build}.json.gz")
            for name in annotation_releases(builds[genome_build])[-SINGLE_RELEASES_PER_BUILD:]:
                paths.append(f"{annotation_consortium}/{genome_build}/{prefix}.{name}.json.gz")
        if annotation_consortium == "refseq":
            paths.append(f"refseq/{prefix}.refseqgene.json.gz")
    return paths


def main():
    parser = ArgumentParser(description="List the files a data release ships")
    parser.add_argument("--data-dir", default="", help="Directory the data was built in, put before each path")
    args = parser.parse_args()
    for path in release_asset_paths(load_config()):
        print(os.path.join(args.data_dir, path))


if __name__ == "__main__":
    main()
