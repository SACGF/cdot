#!/usr/bin/env python3
"""
Makes the transcript table for NCBI's archived knownrefseq_alignments files (#345): the gene, CDS and protein of
every transcript version they align, from NCBI's GenBank record of the version.

NCBI published alignments of every current known RefSeq transcript (NM_/NR_) to GRCh37 and GRCh38, updated daily
and separate from the annotation releases, until February 2024. The snapshots kept are sources in
cdot_transcripts.yaml. They are only cDNA_match rows, so gff3_to_json gets each transcript's gene, codons and
protein from this table (--transcript-table). A version's record does not change, so this is run by hand once,
and the table gzipped and uploaded to a build input release (tag ncbi_alignments_2026_12):

    python3 -m generate_transcript_data.ncbi_alignments --output knownrefseq_transcripts.tsv \\
        downloads/gzipped/Homo_sapiens_*_RefSeq_knownrefseq_*.gz

Rerun it to carry on after an error: the versions already in the output are not fetched again.
"""
import csv
import os
import re
from argparse import ArgumentParser
from typing import Optional

from generate_transcript_data.file_utils import open_text
from generate_transcript_data.gff_parser import TRANSCRIPT_TABLE_COLUMNS, read_genbank_records, read_transcript_table
from generate_transcript_data.splign_alignments import efetch_text, _batches

_TARGET = re.compile(r"Target=([^ ;]+)")


def read_targets(filenames) -> set[str]:
    targets = set()
    for filename in filenames:
        print(f"Reading {filename}")
        with open_text(filename) as f:
            for line in f:
                if m := _TARGET.search(line):
                    targets.add(m.group(1))
    return targets


def fetch(args):
    targets = read_targets(args.gff3)
    have = read_transcript_table(args.output) if os.path.exists(args.output) else {}
    missing = sorted(t for t in targets if t not in have)
    print(f"{len(targets)} transcripts, fetching {len(missing)}")
    new_file = not os.path.exists(args.output)
    with open(args.output, "a", newline="") as f:
        writer = csv.DictWriter(f, TRANSCRIPT_TABLE_COLUMNS, delimiter="\t")
        if new_file:
            writer.writeheader()
        for batch in _batches(missing, args.batch_size):
            rows = read_genbank_records(efetch_text(batch, "gb").splitlines())
            for transcript_id in batch:  # Written without a gene too, so as not to fetch it again
                writer.writerow(rows.get(transcript_id, {"transcript": transcript_id}))
            f.flush()


def main(argv: Optional[list[str]] = None):
    parser = ArgumentParser(description=__doc__.strip().split("\n\n")[0])
    parser.add_argument("gff3", nargs="+", help="knownrefseq_alignments GFF3s (gzipped or not)")
    parser.add_argument("--output", required=True, help="Transcript table TSV, appended to")
    parser.add_argument("--batch-size", type=int, default=200)
    fetch(parser.parse_args(argv))


if __name__ == "__main__":
    main()
