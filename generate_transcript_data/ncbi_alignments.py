#!/usr/bin/env python3
"""
Converts NCBI's archived knownrefseq_alignments files to a cdot JSON file per genome build (#345).

NCBI published alignments of every current known RefSeq transcript (NM_/NR_) to GRCh37 and GRCh38, updated daily
and separate from the annotation releases, until February 2024. The snapshots kept are in
https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/alignments/ARCHIVE/all/ and hold alignments of transcript versions
that no annotation release has. They are only cDNA_match rows, so the transcript's other fields (gene, CDS, protein)
come from cdot's record of the version, on any build. Only versions with no chromosome alignment on the build in the
merged data are converted, the same ones splign_alignments.py aligns, so the build loads the file after the splign
one, and these official alignments replace cdot's own. When several snapshots have a version, the newest is used.

This is run by hand, once (the files are archived and do not change), and the output uploaded as a build input
release, as for the splign alignments (docs/splign_alignments.md):

    python3 generate_transcript_data/ncbi_alignments.py \\
        --work-dir ncbi_alignments --cds splign_work/cds.tsv --output-dir out \\
        cdot-0.2.41.refseq.GRCh37.json.gz cdot-0.2.41.refseq.GRCh38.json.gz cdot-0.2.41.refseq.T2T-CHM13v2.0.json.gz
"""
import gzip
import os
from argparse import ArgumentParser
from collections import Counter

import requests

from generate_transcript_data.annotation_consortium import RefSeq
from generate_transcript_data.cdot_json import write_cdot_json, _add_cds_start_end
from generate_transcript_data.gff_reader import GFFReader
from generate_transcript_data.splign_alignments import _read_builds, _genome_builds, find_unplaced, \
    read_transcripts, read_cds, _NOT_COPIED
from generate_transcript_data.transcript_builder import TranscriptBuilder

ARCHIVE_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/alignments/ARCHIVE/all/"
# Oldest first, so a newer snapshot replaces an older one's alignment of a version
SNAPSHOTS = {
    "GRCh37": ["GCF_000001405.25_105.20170113", "GCF_000001405.25_105.20190906", "GCF_000001405.25_105.20201022"],
    "GRCh38": ["GCF_000001405.28", "GCF_000001405.33", "GCF_000001405.38", "GCF_000001405.39_109.20190905",
               "GCF_000001405.39_109.20191205", "GCF_000001405.39_109.20200522", "GCF_000001405.39_109.20200815",
               "GCF_000001405.39_109.20201120", "GCF_000001405.39_109.20210226", "GCF_000001405.39_109.20210514",
               "GCF_000001405.39_109.20211119"],
}


def snapshot_url(snapshot):
    return f"{ARCHIVE_URL}{snapshot}_knownrefseq_alignments.gff3"


def download(url, work_dir) -> str:
    """ Saved gzipped, as the files are not """
    filename = os.path.join(work_dir, os.path.basename(url) + ".gz")
    if not os.path.exists(filename):
        print(f"Downloading {url}")
        with requests.get(url, stream=True, timeout=300) as response:
            response.raise_for_status()
            with gzip.open(filename + ".tmp", "wb") as f:
                for chunk in response.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
        os.rename(filename + ".tmp", filename)
    return filename


def read_alignments(filename, genome_build, url, transcript_ids) -> dict:
    """ {transcript_id: build_data} of the cDNA_match rows of transcript_ids, as the GFF3 parser builds them """
    builder = TranscriptBuilder(genome_build, url, {})
    consortium = RefSeq()
    for feature in GFFReader(filename, gtf=False, feature_types={"cDNA_match"}):
        transcript_id = feature.attr["Target"].split()[0]
        if transcript_id not in transcript_ids:
            continue
        if transcript_id not in builder.transcripts:
            builder.transcripts[transcript_id] = {"id": transcript_id, "exons": [], "biotype": set(),
                                                  "source": {feature.source}}
        alignment = builder.get_overlapping_alignment(transcript_id, feature)
        builder.add_feature(alignment, feature)
        consortium.add_feature_annotations(alignment, feature, builder)
    _genes, transcripts = builder.finish()
    return {transcript_id: t["genome_builds"][genome_build] for transcript_id, t in transcripts.items()}


def to_json(args):
    transcripts_by_build, _genes = _read_builds(args.cdot_json)
    cds_by_transcript = read_cds(args.cds) if args.cds else {}
    os.makedirs(args.work_dir, exist_ok=True)
    for genome_build, snapshots in SNAPSHOTS.items():
        if genome_build not in transcripts_by_build:
            continue
        unplaced = {transcript_id for transcript_id, *_ in find_unplaced(genome_build, transcripts_by_build)}
        alignments = {}
        for snapshot in snapshots:
            url = snapshot_url(snapshot)
            snapshot_alignments = read_alignments(download(url, args.work_dir), genome_build, url, unplaced)
            print(f"{genome_build} {snapshot}: {len(snapshot_alignments)} of {len(unplaced)} unplaced versions")
            alignments.update(snapshot_alignments)

        # The build's own record first, for the scaffold-only ones
        filenames = sorted(args.cdot_json, key=lambda f: _genome_builds(f) != [genome_build])
        sources, genes = read_transcripts(filenames, set(alignments))
        transcripts = {}
        counts = Counter()
        for transcript_id, build_data in sorted(alignments.items()):
            if not (source := sources.get(transcript_id)):
                counts["not_in_cdot"] += 1
                continue
            transcript = {k: v for k, v in source.items() if k not in _NOT_COPIED}
            if cds := cds_by_transcript.get(transcript_id):
                transcript["start_codon"], transcript["stop_codon"] = cds
            if (start_codon := transcript.get("start_codon")) is not None:
                try:
                    _add_cds_start_end(build_data, start_codon, transcript["stop_codon"])
                    for contig_alignments in (build_data.get("alt_alignments") or {}).values():
                        for alignment in contig_alignments:
                            _add_cds_start_end(alignment, start_codon, transcript["stop_codon"])
                except ValueError:
                    counts["cds_not_aligned"] += 1
                    continue
            transcript["genome_builds"] = {genome_build: build_data}
            transcripts[transcript_id] = transcript
            counts["on_chromosome" if build_data["contig"].startswith("NC_") else "scaffold_only"] += 1
        print(f"{genome_build}: {dict(counts)}")

        used_genes = {gene_id: genes[gene_id] for t in transcripts.values() if (gene_id := t.get("gene_version")) in genes}
        output = os.path.join(args.output_dir, f"cdot_ncbi_alignments.{genome_build}.json.gz")
        write_cdot_json(output, f"NCBI knownrefseq_alignments of transcript versions with no {genome_build} "
                                f"chromosome placement", [snapshot_url(s) for s in snapshots] + args.cdot_json,
                        used_genes, transcripts, [genome_build], extra_metadata={"counts": dict(counts)})


def main():
    parser = ArgumentParser(description=__doc__.strip().split("\n\n")[0])
    parser.add_argument("cdot_json", nargs="+", help="Merged RefSeq cdot JSON of each genome build")
    parser.add_argument("--work-dir", required=True, help="Where the NCBI files are downloaded")
    parser.add_argument("--cds", help="splign_alignments.py fetch's cds.tsv: NCBI's CDS of the versions")
    parser.add_argument("--output-dir", required=True)
    to_json(parser.parse_args())


if __name__ == "__main__":
    main()
