#!/usr/bin/env python3
"""
Makes the transcript table for NCBI's archived knownrefseq_alignments files (#345): the gene, CDS and protein of
every transcript version they align, from NCBI's feature table of the version.

NCBI published alignments of every current known RefSeq transcript (NM_/NR_) to GRCh37 and GRCh38, updated daily
and separate from the annotation releases, until February 2024. The snapshots kept are sources in
cdot_transcripts.yaml. They are only cDNA_match rows, so gff3_to_json gets each transcript's gene, codons and
protein from this table (--transcript-table). A version's record does not change, so this is run by hand once,
and the table uploaded as a build input release (docs/splign_alignments.md):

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
from generate_transcript_data.gff_parser import TRANSCRIPT_TABLE_COLUMNS, read_transcript_table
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


def parse_feature_tables(text) -> dict[str, dict]:
    """ {transcript_id: row of TRANSCRIPT_TABLE_COLUMNS} from efetch rettype=ft text. The codons are of the first
        CDS with a protein (0-based half-open transcript positions) """
    rows = {}
    row = None
    feature = None  # (type, positions) of the feature being read
    for line in text.splitlines():
        if line.startswith(">Feature"):  # eg ">Feature ref|NM_000059.3|"
            transcript_id = line.split("|")[1]
            row = rows[transcript_id] = {"transcript": transcript_id}
            feature = None
        elif row is None or not line.strip():
            continue
        elif not line.startswith("\t"):  # "start end type", or "start end" continuing a multi-interval location
            columns = line.split("\t")
            positions = [int(re.sub(r"\D", "", c)) for c in columns[:2]]  # eg "<1", ">1415"
            if len(columns) > 2:
                feature = (columns[2], positions)
            elif feature:
                feature[1].extend(positions)
        elif feature:
            key, _, value = line.strip().partition("\t")
            feature_type, positions = feature
            if feature_type == "gene":
                if key == "gene":
                    row.setdefault("gene_symbol", value)
                elif key == "db_xref" and value.startswith("GeneID:"):
                    row.setdefault("gene_id", value.removeprefix("GeneID:"))
                elif key == "db_xref" and value.startswith("HGNC:"):
                    row.setdefault("hgnc", value.removeprefix("HGNC:HGNC:"))
            elif feature_type == "CDS" and key == "protein_id" and "protein" not in row:
                row["protein"] = value.split("|")[1]  # eg "ref|NP_000050.2|"
                row["start_codon"] = min(positions) - 1
                row["stop_codon"] = max(positions)
    return rows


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
            rows = parse_feature_tables(efetch_text(batch, "ft"))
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
