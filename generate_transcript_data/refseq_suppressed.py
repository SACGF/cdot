#!/usr/bin/env python3
""" NCBI-suppressed RefSeq transcripts, marked in a merged RefSeq file (issue #266)

    Each RefSeq release has a release<N>.removed-records.gz in the release catalog
    (https://ftp.ncbi.nlm.nih.gov/refseq/release/release-catalog/, earlier releases in archive/) listing the
    records removed since the previous release. Columns are tax ID, species, accession.version, release
    directories, status, length and the reason, eg 'permanently suppressed', 'temporarily suppressed' or
    'replaced by NM_xxx'. Older files also have a GI column after the accession.

    Released files don't change, so the human rows of earlier releases can be read from one mirror file,
    each line the release number, a tab, then the removed-records row.

    Run as a script, this reads the mirror and every later release's file and writes a table of the human NM_/NR_
    transcript versions whose last removal reason is a suppression: accession.version, reason, release """
import csv
import re
import sys
from argparse import ArgumentParser

from generate_transcript_data.file_utils import open_text

HUMAN_TAX_ID = "9606"
TRANSCRIPT_PREFIXES = ("NM_", "NR_")
SUPPRESSED_HEADER = ["accession", "suppressed", "release"]


def _release_number(filename) -> int:
    if m := re.search(r"release(\d+)\.", filename):
        return int(m.group(1))
    raise ValueError(f"No release number in '{filename}', expected eg 'release238.removed-records.gz'")


def _release_lines(filenames, mirror_filename=None):
    """ (release, line) for each row of the mirror (which is in release order), then of each file in release
        order """
    if mirror_filename:
        with open_text(mirror_filename) as f:
            for line in f:
                release, line = line.split("\t", 1)
                yield int(release), line
    for filename in sorted(filenames, key=_release_number):
        release = _release_number(filename)
        with open_text(filename) as f:
            for line in f:
                yield release, line


def read_removed_records(filenames, mirror_filename=None) -> dict[str, tuple[str, int]]:
    """ {accession.version: (suppression reason, release)} for human NM_/NR_ transcripts. Rows are read in
        release order (the mirror's releases must be earlier than the files') and a later row for an
        accession.version replaces an earlier one, so a transcript temporarily suppressed then replaced is
        not suppressed """
    removed = {}
    for release, line in _release_lines(filenames, mirror_filename):
        columns = line.rstrip("\n").split("\t")
        if len(columns) < 7:
            continue
        # Older files have a GI column after the accession, the reason is always last
        tax_id, accession, reason = columns[0], columns[2], columns[-1]
        if tax_id == HUMAN_TAX_ID and accession.startswith(TRANSCRIPT_PREFIXES):
            removed[accession] = (reason, release)
    return {accession: (reason, release) for accession, (reason, release) in removed.items()
            if reason.endswith("suppressed")}


def write_suppressed(filename, suppressed: dict[str, tuple[str, int]]):
    with open(filename, "w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(SUPPRESSED_HEADER)
        for accession, (reason, release) in sorted(suppressed.items()):
            writer.writerow([accession, reason, release])


def read_suppressed(filename) -> dict[str, str]:
    """ {accession.version: suppression reason} from a table written by write_suppressed """
    with open_text(filename) as f:
        return {row["accession"]: row["suppressed"] for row in csv.DictReader(f, delimiter="\t")}


def add_suppressed(transcript_versions: dict, suppressed_filename) -> int:
    """ Sets 'suppressed' on each transcript NCBI has suppressed, returns how many """
    suppressed = read_suppressed(suppressed_filename)
    num_suppressed = 0
    for transcript_accession, transcript in transcript_versions.items():
        if reason := suppressed.get(transcript_accession):
            transcript["suppressed"] = reason
            num_suppressed += 1
    return num_suppressed


def main():
    parser = ArgumentParser(description="Table of suppressed human RefSeq transcripts from NCBI removed-records")
    parser.add_argument("removed_records", nargs="*",
                        help="release<N>.removed-records(.gz) files, every release after the mirror's "
                             "(can be filtered to human)")
    parser.add_argument("--mirror", help="Human removed-records rows of earlier releases, the release number "
                                         "then the row on each line")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    suppressed = read_removed_records(args.removed_records, args.mirror)
    write_suppressed(args.output, suppressed)
    print(f"Wrote {len(suppressed)} suppressed transcripts to '{args.output}'")


if __name__ == "__main__":
    sys.exit(main())
