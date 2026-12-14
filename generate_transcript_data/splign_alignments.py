#!/usr/bin/env python3
"""
Aligns RefSeq transcript versions (NM_/NR_) with NCBI splign, where cdot has no chromosome placement for them
on a genome build, or only one that is likely wrong, and writes the alignments as cdot JSON files per build.
Three kinds are aligned:

    scaffold      on the build, but only on a patch or alt locus (NW_/NT_). The region is the scaffold
                  placement projected onto the chromosome (NCBI all_alt_scaffold_placement.txt, every patch)
    other_build   only on another build. The region is the chromosome span of the accession's other versions
                  on the build, or failing that the gene's
    ungapped      GRCh37 only: on a chromosome, but every chromosome alignment has no gaps and a genome_mismatch exception,
                  so may have lost NCBI's gaps (the older GRCh37 GFFs keep them on NT_ match rows, #337). The
                  region is the alignment's. Only written when splign's alignment is closer to the transcript

The build merges the scaffold and other_build file first (cdot_transcripts.yaml), so a placement from an
annotation or NCBI alignment replaces it, and a later scaffold-only one goes to alt_alignments. The ungapped
file (realignments) is merged after the source it replaces, and keeps that alignment in alt_alignments. This
is run by hand, rarely, and the output uploaded as a build input release. See docs/splign_alignments.md for
installing splign and the steps.

Subcommands, run in this order, each reading the work directory the previous one wrote:

    jobs      transcript versions to align, and the chromosome region for each
    fetch     their sequences and CDS, from NCBI
    align     splign each against its region
    to_json   choose an alignment for each, write the cdot JSON and a TSV of the ones refused

and, on a data release build:

    check     warn about versions that would be aligned now but weren't given to splign when the file was made
"""
import csv
import gzip
import os
import re
import subprocess
import tempfile
import time
from argparse import ArgumentParser
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from typing import Callable, Iterator, Literal, NamedTuple, Optional, Union

import ijson
import requests
from bioutils.sequences import reverse_complement
from intervaltree import IntervalTree

from cdot import models

from generate_transcript_data.cdot_json import write_cdot_json, _cigar_to_gap_and_length, _add_cds_start_end, \
    _set_alt_alignments
from generate_transcript_data.refseqgene import EFETCH_URL

SPLIGN_ARGS = ["-direction", "sense", "-min_hole_len", "300"]
REGION_PADDING = 1_000_000
# The aligned bases (minus any poly-A tail) must cover this much of the transcript
MIN_COVERAGE = 0.95
# Refuse when a second alignment at the locus has at least this fraction of the best one's matching bases
AMBIGUOUS_FRACTION = 0.9
# A projected scaffold placement is approximate: allow the length difference of the scaffold and the region it
# replaces, plus this
PROJECTION_SLACK = 100_000

PLACEMENT_URL = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/{assembly}/"
                 "{assembly}_assembly_structure/all_alt_scaffold_placement.txt")
# Every patch release NCBI has the assembly structure of, as scaffolds from earlier patches can be in older
# annotations. GRCh37 p11 and p12 have none, their patches are in p13
ASSEMBLIES = {
    "GRCh37": ["GCF_000001405.13_GRCh37", "GCF_000001405.14_GRCh37.p2", "GCF_000001405.17_GRCh37.p5",
               "GCF_000001405.21_GRCh37.p9", "GCF_000001405.22_GRCh37.p10", "GCF_000001405.25_GRCh37.p13"],
    "GRCh38": [f"GCF_000001405.{26 + p}_GRCh38" + (f".p{p}" if p else "") for p in range(15)],
}
# Pseudoautosomal regions, 0-based half open: the chrX region and the chrY region with the same sequence
PSEUDOAUTOSOMAL_REGIONS = [
    (("NC_000023.10", 60000, 2699520), ("NC_000024.9", 10000, 2649520)),  # GRCh37 PAR1
    (("NC_000023.10", 154931043, 155260560), ("NC_000024.9", 59034049, 59363566)),  # GRCh37 PAR2
    (("NC_000023.11", 10000, 2781479), ("NC_000024.10", 10000, 2781479)),  # GRCh38 PAR1
    (("NC_000023.11", 155701382, 156030895), ("NC_000024.10", 56887902, 57217415)),  # GRCh38 PAR2
]
# Why a transcript version is aligned (see the module docstring)
Kind = Literal["scaffold", "other_build", "ungapped"]
# The file a kind is written to. alignments are merged before the annotation sources, realignments after the
# source they replace
Output = Literal["alignments", "realignments"]
# Kinds whose alignment replaces the source's
REALIGN_KINDS: set[Kind] = {"ungapped"}
# Builds with ungapped jobs. On GRCh38 and T2T splign is closer for about 1% of them, so NCBI's are kept
REALIGN_BUILDS = {"GRCh37"}
JOB_FIELDS = ["transcript", "kind", "contig", "locus_start", "locus_end", "region_start", "region_end"]
REFUSED_FIELDS = ["transcript", "kind", "reason", "detail"]


# (contig, start, end), 0-based half open
Locus = tuple[str, int, int]
# genome_sequence(contig, start, end): the forward strand bases of a 0-based half open interval
GenomeSequence = Callable[[str, int, int], str]


class SourceAlignment(NamedTuple):
    """ A transcript version's alignment in the annotation sources, from read_cdot_alignments """
    contig: str
    start: int
    end: int
    ungapped_mismatch: bool  # see _ungapped_mismatch

    @property
    def locus(self) -> Locus:
        return self.contig, self.start, self.end


# transcript_id -> (gene_id, its alignments on a build)
TranscriptAlignments = dict[str, tuple[Optional[str], list[SourceAlignment]]]


def _output(kind: Kind) -> Output:
    return "realignments" if kind in REALIGN_KINDS else "alignments"


def _output_filename(output: Output, genome_build: str) -> str:
    return f"cdot_splign_{output}.{genome_build}.json.gz"


def _accession(transcript_id: str) -> str:
    return transcript_id.split(".")[0]


def _on_chromosome(contig: str) -> bool:
    return contig.startswith("NC_")


def _genome_builds(filename) -> list[str]:
    with gzip.open(filename) as f:
        return next(ijson.items(f, "genome_builds"))


def _ungapped_mismatch(alignment: dict) -> bool:
    """ No gaps, though the source says the transcript differs from the genome: may have lost the source's gaps """
    has_exceptions = bool((alignment.get("genome_mismatch") or {}).get("exceptions"))
    has_gaps = any(gap for *_, gap in alignment["exons"])
    return has_exceptions and not has_gaps


def read_cdot_alignments(filename: str) -> tuple[str, TranscriptAlignments, dict[str, list[Locus]]]:
    """ (genome_build, transcript alignments, {gene_id: [chromosome locus]}) from a single build cdot JSON. Only NM_/NR_ transcripts, every
        alignment (primary and alt) except the ones cdot made (aligned_by), so a file with splign alignments merged
        in gives the same jobs as one without """
    genome_builds = _genome_builds(filename)
    if len(genome_builds) != 1:
        raise ValueError(f"{filename}: needs one genome build, has {genome_builds}")
    genome_build = genome_builds[0]
    with gzip.open(filename) as f:
        transcripts = {}
        for transcript_id, transcript in ijson.kvitems(f, "transcripts", use_float=True):
            if not transcript_id.startswith(("NM_", "NR_")):
                continue
            build_data = transcript["genome_builds"][genome_build]
            alignments = [SourceAlignment(contig, a["exons"][0][0], a["exons"][-1][1], _ungapped_mismatch(a))
                          for contig, a in models.get_alignments(build_data) if not a.get("aligned_by")]
            if alignments:
                transcripts[transcript_id] = (transcript.get("gene_version"), alignments)
        f.seek(0)
        genes = {}
        for gene_id, gene in ijson.kvitems(f, "genes", use_float=True):
            extents = (gene.get("genome_builds") or {}).get(genome_build) or []
            genes[gene_id] = [(e["contig"], e["start"], e["stop"]) for e in extents if _on_chromosome(e["contig"])]
    return genome_build, transcripts, genes


@dataclass
class ScaffoldPlacement:
    contig: str  # chromosome
    parent_start: int  # 0-based half open region of the chromosome the scaffold is an alternative to
    parent_end: int
    scaffold_start: int  # 0-based half open part of the scaffold aligned to that region
    scaffold_end: int
    orientation: str  # '+', '-', or anything else when the orientation is unknown

    def project(self, start, end) -> tuple[int, int]:
        """ 0-based half open scaffold interval -> approximate chromosome interval, widened by
            PROJECTION_SLACK and the length difference of the scaffold and the parent region """
        length_difference = (self.scaffold_end - self.scaffold_start) - (self.parent_end - self.parent_start)
        slack = abs(length_difference) + PROJECTION_SLACK
        if self.orientation == "+":
            offset = self.parent_start - self.scaffold_start
            return start + offset - slack, end + offset + slack
        if self.orientation == "-":
            k = self.parent_end + self.scaffold_start
            return k - end - slack, k - start + slack
        return self.parent_start, self.parent_end


def read_scaffold_placements(filenames) -> dict[str, ScaffoldPlacement]:
    """ Scaffold accession -> its chromosome placement. A scaffold placed on another scaffold (a patch on an alt
        locus) gets the whole region of that scaffold's placement """
    rows = {}
    for filename in filenames:
        with open(filename) as f:
            for row in csv.reader((line for line in f if not line.startswith("#")), delimiter="\t"):
                (_alt_asm_name, _prim_asm_name, _alt_scaf_name, alt_scaf_acc, parent_type, _parent_name, parent_acc,
                 _region_name, ori, alt_scaf_start, alt_scaf_stop, parent_start, parent_stop, *_rest) = row
                rows[alt_scaf_acc] = (parent_type, parent_acc, ori, int(alt_scaf_start), int(alt_scaf_stop),
                                      int(parent_start), int(parent_stop))
    placements = {}
    for accession, (parent_type, parent_acc, ori, a_start, a_stop, p_start, p_stop) in rows.items():
        if parent_type == "SCAFFOLD":
            if parent_acc not in rows or rows[parent_acc][0] != "CHROMOSOME":
                continue
            _, parent_acc, _, _, _, p_start, p_stop = rows[parent_acc]
            ori = "?"
        placements[accession] = ScaffoldPlacement(parent_acc, p_start - 1, p_stop, a_start - 1, a_stop, ori)
    return placements


def par_copy(contig, start, end) -> Optional[tuple[str, int, int]]:
    """ (contig, start, end) on the other sex chromosome of a 0-based half open interval inside a pseudoautosomal
        region, None when it isn't inside one """
    for x_region, y_region in PSEUDOAUTOSOMAL_REGIONS:
        for (par_contig, par_start, par_end), (copy_contig, copy_start, _) in [(x_region, y_region),
                                                                               (y_region, x_region)]:
            if contig == par_contig and par_start <= start and end <= par_end:
                offset = copy_start - par_start
                return copy_contig, start + offset, end + offset
    return None


def _merge_loci(loci: list[Locus]) -> dict[str, tuple[int, int]]:
    """ [(contig, start, end)] -> {contig: (min start, max end)} """
    merged: dict[str, tuple[int, int]] = {}
    for contig, start, end in loci:
        if contig in merged:
            start, end = min(start, merged[contig][0]), max(end, merged[contig][1])
        merged[contig] = (start, end)
    return merged


def find_unplaced(genome_build: str, transcripts_by_build: dict[str, TranscriptAlignments]) \
        -> Iterator[tuple[str, Kind, Optional[str], list[SourceAlignment]]]:
    """ Yields (transcript_id, kind, gene_id, alignments on the build) for versions with no chromosome alignment,
        or only ungapped ones that may have lost their gaps (kind ungapped, alignments are those) """
    transcripts = transcripts_by_build[genome_build]
    all_transcripts: TranscriptAlignments = {}
    for build_transcripts in transcripts_by_build.values():
        for transcript_id, data in build_transcripts.items():
            all_transcripts.setdefault(transcript_id, data)

    for transcript_id, (gene_id, _alignments) in sorted(all_transcripts.items()):
        if transcript_id in transcripts:
            alignments = transcripts[transcript_id][1]
            on_chromosome = [a for a in alignments if _on_chromosome(a.contig)]
            if not on_chromosome:
                yield transcript_id, "scaffold", gene_id, alignments
            elif genome_build in REALIGN_BUILDS and all(a.ungapped_mismatch for a in on_chromosome):
                yield transcript_id, "ungapped", gene_id, on_chromosome
        else:
            yield transcript_id, "other_build", gene_id, []


def find_jobs(genome_build: str, transcripts_by_build: dict[str, TranscriptAlignments],
              genes: dict[str, list[Locus]], placements: dict[str, ScaffoldPlacement]) \
        -> Iterator[Union[dict, tuple[str, Kind, str]]]:
    """ Yields job dicts (JOB_FIELDS) and (transcript_id, kind, reason) for versions with nowhere to look """
    on_chromosome_by_accession: dict[str, list[Locus]] = defaultdict(list)
    for transcript_id, (_gene_id, alignments) in transcripts_by_build[genome_build].items():
        on_chromosome_by_accession[_accession(transcript_id)].extend(a.locus for a in alignments
                                                                     if _on_chromosome(a.contig))

    for transcript_id, kind, gene_id, alignments in find_unplaced(genome_build, transcripts_by_build):
        loci: list[Locus]
        if kind == "ungapped":
            loci = [a.locus for a in alignments]
        else:
            loci = [(p.contig, *p.project(a.start, a.end)) for a in alignments if (p := placements.get(a.contig))]
        if not loci:
            loci = on_chromosome_by_accession.get(_accession(transcript_id), [])
        if not loci and gene_id:
            loci = genes.get(gene_id, [])
        if not loci:
            yield transcript_id, kind, "no_locus"
            continue
        # Also align at the chrY copy of a pseudoautosomal locus, and the other way round
        loci = [*loci, *filter(None, (par_copy(*locus) for locus in loci))]
        for contig, (start, end) in _merge_loci(loci).items():
            yield {"transcript": transcript_id, "kind": kind, "contig": contig,
                   "locus_start": max(0, start), "locus_end": end,
                   "region_start": max(0, start - REGION_PADDING), "region_end": end + REGION_PADDING}


def _read_builds(filenames: list[str]) -> tuple[dict[str, TranscriptAlignments], dict[str, dict[str, list[Locus]]]]:
    """ ({genome_build: transcripts}, {genome_build: genes}) from read_cdot_alignments of each file """
    transcripts_by_build = {}
    genes_by_build = {}
    for filename in filenames:
        print(f"Reading {filename}")
        genome_build, transcripts, genes = read_cdot_alignments(filename)
        transcripts_by_build[genome_build] = transcripts
        genes_by_build[genome_build] = genes
    return transcripts_by_build, genes_by_build


def jobs(args):
    transcripts_by_build, genes_by_build = _read_builds(args.cdot_json)

    for genome_build in transcripts_by_build:
        build_dir = os.path.join(args.work_dir, genome_build)
        os.makedirs(build_dir, exist_ok=True)
        placement_filenames = download_placements(args.work_dir, genome_build)
        placements = read_scaffold_placements(placement_filenames)
        counts = Counter()
        with open(os.path.join(build_dir, "jobs.tsv"), "w") as jobs_f, \
                open(os.path.join(build_dir, "no_locus.tsv"), "w") as no_locus_f:
            jobs_writer = csv.DictWriter(jobs_f, JOB_FIELDS, delimiter="\t")
            jobs_writer.writeheader()
            no_locus_writer = csv.writer(no_locus_f, delimiter="\t")
            no_locus_writer.writerow(REFUSED_FIELDS[:3])
            for job in find_jobs(genome_build, transcripts_by_build, genes_by_build[genome_build], placements):
                if isinstance(job, dict):
                    jobs_writer.writerow(job)
                    counts[job["kind"]] += 1
                else:
                    no_locus_writer.writerow(job)
                    counts[job[2]] += 1
        print(f"{genome_build}: {dict(counts)}")


def download_placements(work_dir, genome_build) -> list[str]:
    placement_dir = os.path.join(work_dir, "placement")
    os.makedirs(placement_dir, exist_ok=True)
    filenames = []
    for assembly in ASSEMBLIES[genome_build]:
        filename = os.path.join(placement_dir, f"{assembly}_all_alt_scaffold_placement.txt")
        if not os.path.exists(filename):
            response = requests.get(PLACEMENT_URL.format(assembly=assembly), timeout=60)
            response.raise_for_status()
            with open(filename, "w") as f:
                f.write(response.text)
        filenames.append(filename)
    return filenames


def _job_files(work_dir):
    for genome_build in sorted(os.listdir(work_dir)):
        filename = os.path.join(work_dir, genome_build, "jobs.tsv")
        if os.path.exists(filename):
            yield genome_build, filename


def read_jobs(filename) -> list[dict]:
    with open(filename) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_fasta(filename) -> dict[str, str]:
    sequences = {}
    if os.path.exists(filename):
        name = None
        with open(filename) as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    sequences[name] = ""
                elif name:
                    sequences[name] += line
    return sequences


def fetch(args):
    """ Sequences of every job's transcript added to transcripts.fa, and the CDS of the coding ones to cds.tsv,
        from NCBI efetch """
    wanted = sorted({job["transcript"] for _, filename in _job_files(args.work_dir) for job in read_jobs(filename)})
    fasta_filename = os.path.join(args.work_dir, "transcripts.fa")
    have = read_fasta(fasta_filename)
    missing = [t for t in wanted if t not in have]
    print(f"{len(wanted)} transcripts, fetching {len(missing)} sequences")
    with open(fasta_filename, "a") as f:
        for batch in _batches(missing, args.batch_size):
            for header, sequence in fetch_ncbi_fasta(batch, "fasta").items():
                name = header.split()[0]
                if name in batch:
                    f.write(f">{name}\n{sequence}\n")
                    have[name] = sequence
    if not_fetched := [t for t in wanted if t not in have]:
        print(f"NCBI did not return {len(not_fetched)} sequences: {not_fetched[:20]}")

    cds_filename = os.path.join(args.work_dir, "cds.tsv")
    have_cds = read_cds(cds_filename)
    missing = [t for t in wanted if t.startswith("NM_") and t not in have_cds]
    print(f"Fetching {len(missing)} CDS")
    with open(cds_filename, "a") as f:
        for batch in _batches(missing, args.batch_size):
            cds = {}
            for header in fetch_ncbi_fasta(batch, "fasta_cds_na"):
                # eg "lcl|NM_014751.4_cds_NP_055566.3_1 [gene=MTSS1] ... [location=535..2802] [gbkey=CDS]"
                transcript_id = header.split("|")[1].split("_cds_")[0]
                if "[pseudo=true]" in header or transcript_id in cds:  # eg NM_001012240.1 has a pseudogene CDS too
                    continue
                if location := re.search(r"\[location=([^]]+)]", header):
                    positions = re.findall(r"\d+", location.group(1))  # 1-based, eg "join(1..10,10..20)"
                    cds[transcript_id] = (int(positions[0]) - 1, int(positions[-1]))
            for transcript_id in batch:  # Written without a CDS too, so as not to fetch it again
                start_codon, stop_codon = cds.get(transcript_id, ("", ""))
                f.write(f"{transcript_id}\t{start_codon}\t{stop_codon}\n")


def _batches(items, size):
    for i in range(0, len(items), size):
        print(f"Fetching {i}/{len(items)}")
        yield items[i:i + size]


def read_cds(filename) -> dict[str, Optional[tuple[int, int]]]:
    """ {transcript_id: (start_codon, stop_codon) or None if NCBI has no CDS} from fetch's cds.tsv """
    cds = {}
    if os.path.exists(filename):
        with open(filename) as f:
            for line in f:
                transcript_id, start_codon, stop_codon = line.rstrip("\n").split("\t")
                cds[transcript_id] = (int(start_codon), int(stop_codon)) if start_codon else None
    return cds


def fetch_ncbi_fasta(accessions, rettype, retries=5) -> dict[str, str]:
    """ {FASTA header: sequence} from NCBI E-utilities efetch, for a batch of nuccore accession versions """
    data = {"db": "nuccore", "id": ",".join(accessions), "rettype": rettype, "retmode": "text", "tool": "cdot"}
    for attempt in range(retries):
        time.sleep(0.4)  # NCBI allows 3 requests a second without an API key
        try:
            response = requests.post(EFETCH_URL, data=data, timeout=300)
            if response.status_code != 429 and response.status_code < 500:
                response.raise_for_status()
                sequences = {}
                header = None
                for line in response.text.splitlines():
                    if line.startswith(">"):
                        header = line[1:]
                        sequences[header] = []
                    elif header and line:
                        sequences[header].append(line.strip().upper())
                return {header: "".join(lines) for header, lines in sequences.items()}
        except (requests.ConnectionError, requests.Timeout):
            if attempt == retries - 1:
                raise
        time.sleep(2 ** attempt)
    raise RuntimeError(f"efetch failed after {retries} attempts")


def _splign_filename(align_dir, job):
    return os.path.join(align_dir, f"{job['transcript']}__{job['contig']}.splign")


_worker = {}


def _init_worker(genome_fasta, splign, sequences):
    import pysam
    _worker.update(fasta=pysam.FastaFile(genome_fasta), splign=splign, sequences=sequences)


def _align_job(args):
    job, output_filename = args
    fasta = _worker["fasta"]
    start = int(job["region_start"])
    end = min(int(job["region_end"]), fasta.get_reference_length(job["contig"]))
    with tempfile.TemporaryDirectory() as tmp_dir:
        query = os.path.join(tmp_dir, "query.fa")
        subject = os.path.join(tmp_dir, "subject.fa")
        with open(query, "w") as f:
            f.write(f">{job['transcript']}\n{_worker['sequences'][job['transcript']]}\n")
        with open(subject, "w") as f:
            f.write(f">region\n{fasta.fetch(job['contig'], start, end)}\n")
        result = subprocess.run([_worker["splign"], "-query", query, "-subj", subject,
                                 "-log", os.path.join(tmp_dir, "log"), *SPLIGN_ARGS],
                                capture_output=True, text=True, cwd=tmp_dir)
    if result.returncode:
        return f"{job['transcript']} {job['contig']}: splign exit {result.returncode} {result.stderr.strip()[:200]}"
    with open(output_filename + ".tmp", "w") as f:
        f.write(f"#region\t{job['contig']}\t{start}\t{end}\n{result.stdout}")
    os.rename(output_filename + ".tmp", output_filename)
    return None


def align(args):
    sequences = read_fasta(os.path.join(args.work_dir, "transcripts.fa"))
    for genome_build, jobs_filename in _job_files(args.work_dir):
        align_dir = os.path.join(args.work_dir, genome_build, "splign")
        os.makedirs(align_dir, exist_ok=True)
        todo = [(job, filename) for job in read_jobs(jobs_filename)
                if job["transcript"] in sequences and not os.path.exists(filename := _splign_filename(align_dir, job))]
        print(f"{genome_build}: aligning {len(todo)}")
        start = time.time()
        with ProcessPoolExecutor(args.processes, initializer=_init_worker,
                                 initargs=(args.genome_fasta[genome_build], args.splign, sequences)) as executor:
            for i, error in enumerate(executor.map(_align_job, todo, chunksize=8), 1):
                if error:
                    print(error)
                if i % 1000 == 0:
                    print(f"{genome_build}: {i}/{len(todo)} in {time.time() - start:.0f}s")


@dataclass
class SplignExon:
    transcript_start: int  # 1-based inclusive
    transcript_end: int
    contig_start: int  # 0-based half open
    contig_end: int
    strand: str
    ops: list  # [(op, length)], transcript order, splign letters M R D I
    acceptor: str = ""  # the 2 intron bases before the exon, in transcript orientation
    donor: str = ""  # the 2 intron bases after it


@dataclass
class Compartment:
    exons: list[SplignExon]
    gaps: list[tuple[str, int, int]]  # (type, transcript start, transcript end), 1-based inclusive

    @property
    def ops(self) -> list[tuple[str, int]]:
        return [(op, length) for exon in self.exons for op, length in exon.ops]

    @property
    def matches(self) -> int:
        return sum(length for op, length in self.ops if op == "M")

    @property
    def aligned_length(self) -> int:
        """ Transcript bases in the exons """
        return sum(e.transcript_end - e.transcript_start + 1 for e in self.exons)

    @property
    def poly_a_length(self) -> int:
        return sum(end - start + 1 for gap_type, start, end in self.gaps if gap_type == "<poly-A>")

    @property
    def start(self) -> int:
        return min(e.contig_start for e in self.exons)

    @property
    def end(self) -> int:
        return max(e.contig_end for e in self.exons)

    def overlaps(self, start, end) -> bool:
        return self.start < end and start < self.end


_SPLIGN_OP = re.compile(r"([MRDI])(\d*)")


def read_splign(filename) -> tuple[str, list[Compartment]]:
    """ Pairwise splign output, after a '#region contig start end' line (the subject's place on the contig) """
    with open(filename) as f:
        _, contig, region_start, _region_end = f.readline().rstrip("\n").split("\t")
        region_start = int(region_start)
        rows = defaultdict(list)
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.rstrip("\n").split("\t")
            rows[columns[0]].append(columns)
    compartments = []
    for compartment_rows in rows.values():
        exons = []
        gaps = []
        for (_cid, _query, _subject, _identity, _length, q_start, q_end, s_start, s_end, segment_type,
             transcript_ops) in compartment_rows:
            if "<exon>" not in segment_type:
                gaps.append((segment_type.strip(), int(q_start), int(q_end)))
                continue
            s_start, s_end = int(s_start), int(s_end)
            if s_start <= s_end:
                strand, contig_start, contig_end = "+", region_start + s_start - 1, region_start + s_end
            else:
                strand, contig_start, contig_end = "-", region_start + s_end - 1, region_start + s_start
            ops = [(op, int(length) if length else 1) for op, length in _SPLIGN_OP.findall(transcript_ops)]
            acceptor, donor = (signal.strip() for signal in segment_type.split("<exon>"))
            exons.append(SplignExon(int(q_start), int(q_end), contig_start, contig_end, strand, ops, acceptor, donor))
        if exons:
            compartments.append(Compartment(exons, gaps))
    return contig, compartments


# splign transcript ops -> UTA CIGAR, as UTA's own splign alignments are stored (checked against VVTA's)
_UTA_CIGAR_OP = {"M": "=", "R": "X", "D": "D", "I": "I"}


def _uta_cigar(ops) -> str:
    return "".join(f"{length}{_UTA_CIGAR_OP[op]}" for op, length in ops)


def build_alignment(compartment: Compartment) -> dict:
    """ cdot alignment fields (strand, exons, start, stop) of a splign compartment """
    strand = compartment.exons[0].strand
    exons = []
    for exon_id, exon in enumerate(sorted(compartment.exons, key=lambda e: e.transcript_start)):
        gap, length = _cigar_to_gap_and_length(_uta_cigar(exon.ops))
        if length != exon.transcript_end - exon.transcript_start + 1:
            raise ValueError(f"exon {exon_id} ops cover {length} transcript bases")
        exons.append([exon.contig_start, exon.contig_end, exon_id, exon.transcript_start, exon.transcript_end, gap])
    exons.sort(key=lambda e: e[0])
    return {"strand": strand, "exons": exons, "start": exons[0][0], "stop": exons[-1][1]}


def choose_alignment(jobs, compartments_by_contig, transcript_length, gene_keys=frozenset(),
                     transcripts_by_contig=None) -> tuple[str, Compartment]:
    """ The (contig, compartment) to use, raises ValueError(reason, detail) to refuse.
        transcripts_by_contig is from read_transcripts_by_contig, to refuse a paralogue (_gene_keys) """
    at_locus = []
    for job in jobs:
        locus_start, locus_end = int(job["locus_start"]), int(job["locus_end"])
        for compartment in compartments_by_contig.get(job["contig"], []):
            if compartment.overlaps(locus_start, locus_end):
                at_locus.append((compartment.matches, job["contig"], compartment))
    if not at_locus:
        raise ValueError("not_at_locus", "")
    # On a tie chrX (NC_000023) comes before chrY (NC_000024), so is primary for a pseudoautosomal transcript
    at_locus.sort(key=lambda c: (-c[0], c[1]))
    matches, contig, best = at_locus[0]
    copy = find_par_copy(contig, best, compartments_by_contig)
    others = [c for c in at_locus[1:] if copy is None or c[2] is not copy[1]]
    if others and others[0][0] >= AMBIGUOUS_FRACTION * matches:
        second = others[0]
        raise ValueError("ambiguous", f"{second[1]}:{second[2].start}-{second[2].end} has {second[0]} "
                                      f"matching bases, best {matches}")
    if other_genes := _other_genes(contig, best, gene_keys, transcripts_by_contig or {}):
        raise ValueError("other_gene", ",".join(sorted(other_genes)))
    if internal_gaps := [g for g in best.gaps if g[0] == "<M-Gap>"]:
        raise ValueError("unaligned_internal", ",".join(f"{start}-{end}" for _, start, end in internal_gaps))
    if len({exon.strand for exon in best.exons}) != 1:
        raise ValueError("mixed_strands", "")
    if (coverage := _coverage(best, transcript_length)) < MIN_COVERAGE:
        raise ValueError("low_coverage", f"{coverage:.3f}")
    return contig, best


def find_par_copy(contig, compartment: Compartment, compartments_by_contig) -> Optional[tuple[str, Compartment]]:
    """ (contig, compartment) of the best alignment on the other sex chromosome's copy of a compartment inside a
        pseudoautosomal region """
    if copy := par_copy(contig, compartment.start, compartment.end):
        copy_contig, start, end = copy
        if at_copy := [c for c in compartments_by_contig.get(copy_contig, []) if c.overlaps(start, end)]:
            return copy_contig, max(at_copy, key=lambda c: c.matches)
    return None


def _gene_keys(transcript_id, transcript) -> set:
    """ What identifies a transcript's gene: GeneIDs and symbols change, so any one of these shared is enough """
    keys = {("accession", _accession(transcript_id)), ("gene_id", transcript.get("gene_version")),
            ("gene_name", transcript.get("gene_name")), ("hgnc", transcript.get("hgnc"))}
    return {(k, v) for k, v in keys if v}


CANONICAL_SPLICE_SITES = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}


def check_split_exons(compartment: Compartment, ncbi_exons):
    """ Refuses an intron with non-canonical splice sites inside an exon of NCBI's alignment of the transcript
        (ncbi_exons: cdot exons, from any build). Seen where part of an exon is missing from this genome, and
        splign put the rest of it somewhere else """
    exons = sorted(compartment.exons, key=lambda e: e.transcript_start)
    for exon, next_exon in zip(exons, exons[1:]):
        if (exon.donor, next_exon.acceptor) in CANONICAL_SPLICE_SITES:
            continue
        position = exon.transcript_end
        if any(e[3] <= position < e[4] for e in ncbi_exons):
            raise ValueError("split_exon", f"{exon.donor}-{next_exon.acceptor} intron after {position}")


def _other_genes(contig, compartment: Compartment, gene_keys, transcripts_by_contig) -> set[str]:
    """ Names of the genes with exons overlapping the compartment's on its strand, if none share gene_keys """
    gene_names = set()
    strand = compartment.exons[0].strand
    for exon in compartment.exons:
        for interval in transcripts_by_contig.get(contig, IntervalTree()).overlap(exon.contig_start, exon.contig_end):
            other_keys, other_strand, exons = interval.data
            if other_strand == strand and any(s < exon.contig_end and exon.contig_start < e for s, e in exons):
                if other_keys & gene_keys:
                    return set()
                gene_names.update(v for k, v in other_keys if k == "gene_name")
    return gene_names


def read_transcripts_by_contig(filename, genome_build) -> dict[str, IntervalTree]:
    """ {chromosome: IntervalTree of the build's transcripts, data (_gene_keys, strand, exons)} """
    trees = defaultdict(IntervalTree)
    with gzip.open(filename) as f:
        for transcript_id, transcript in ijson.kvitems(f, "transcripts", use_float=True):
            build_data = transcript["genome_builds"].get(genome_build)
            if build_data and _on_chromosome(contig := build_data["contig"]):
                exons = tuple((int(e[0]), int(e[1])) for e in build_data["exons"])
                start, end = min(e[0] for e in exons), max(e[1] for e in exons)
                trees[contig].addi(start, end, (_gene_keys(transcript_id, transcript), build_data["strand"], exons))
    return trees


def _coverage(compartment: Compartment, transcript_length: int) -> float:
    """ Fraction of the transcript, less any poly-A tail, that aligns """
    return compartment.aligned_length / (transcript_length - compartment.poly_a_length)


def _alignment_stats(*, num_mismatch: int, gap_count: int, matches: int, alignment_length: int,
                     coverage: float) -> Optional[dict[str, Union[int, float]]]:
    """ RefSeq cDNA_match style stats (GenomeMismatch.alignment), None if the alignment is perfect """
    stats = {"num_mismatch": num_mismatch, "gap_count": gap_count,
             "pct_identity_gap": round(100 * matches / alignment_length, 4), "pct_coverage": round(100 * coverage, 4)}
    if stats["num_mismatch"] or stats["gap_count"] or stats["pct_coverage"] < 100:
        return {k: int(v) if float(v).is_integer() else v for k, v in stats.items()}
    return None


def alignment_stats(compartment: Compartment, transcript_length: int) -> Optional[dict[str, Union[int, float]]]:
    """ GenomeMismatch.alignment of a splign compartment, None if it is perfect """
    ops = compartment.ops
    return _alignment_stats(num_mismatch=sum(length for op, length in ops if op == "R"),
                            gap_count=sum(1 for op, _ in ops if op in "ID"),
                            matches=compartment.matches,
                            alignment_length=sum(length for _, length in ops),
                            coverage=_coverage(compartment, transcript_length))


def bad_bases(compartment: Compartment, transcript_length: int) -> int:
    """ Transcript bases (less any poly-A tail) the alignment doesn't match to the genome: substituted, unaligned,
        or in an indel (the bases on either side) """
    in_indel_or_substituted = sum(length for op, length in compartment.ops if op in "RID")
    unaligned = transcript_length - compartment.poly_a_length - compartment.aligned_length
    return in_indel_or_substituted + unaligned


def ungapped_alignment_score(contig: str, alignment: dict, genome_sequence: GenomeSequence, sequence: str,
                             poly_a_length: int) -> tuple[int, Optional[dict[str, Union[int, float]]]]:
    """ (bad_bases, GenomeMismatch.alignment) of an ungapped cdot alignment on contig, from comparing the
        transcript with the genome bases its exons place at each position. The last poly_a_length bases of the
        transcript aren't counted """
    length = len(sequence) - poly_a_length
    placed: dict[int, str] = {}  # 0-based transcript position -> genome base
    extra = 0  # Genome bases the exons place past the end of the transcript
    for start, end, _exon_id, transcript_start, _transcript_end, _gap in alignment["exons"]:
        bases = genome_sequence(contig, start, end).upper()
        if alignment["strand"] == "-":
            bases = reverse_complement(bases)
        for i, base in enumerate(bases, transcript_start - 1):
            if i < length:
                placed[i] = base
            elif i >= len(sequence):
                extra += 1
    matches = sum(1 for i, base in placed.items() if base == sequence[i])
    mismatches = len(placed) - matches
    unaligned = length - len(placed)
    stats = _alignment_stats(num_mismatch=mismatches + extra, gap_count=0, matches=matches,
                             alignment_length=len(placed) + extra, coverage=len(placed) / length)
    return mismatches + extra + unaligned, stats


def read_transcripts(filenames: list[str], transcript_ids: set[str]) -> tuple[dict[str, dict], dict[str, dict]]:
    """ ({transcript_id: transcript}, {gene_id: gene}) for transcript_ids, from the first file that has each """
    transcripts = {}
    genes = {}
    for filename in filenames:
        with gzip.open(filename) as f:
            for transcript_id, transcript in ijson.kvitems(f, "transcripts", use_float=True):
                if transcript_id in transcript_ids and transcript_id not in transcripts:
                    transcripts[transcript_id] = transcript
            f.seek(0)
            gene_ids = {t.get("gene_version") for t in transcripts.values()}
            for gene_id, gene in ijson.kvitems(f, "genes", use_float=True):
                if gene_id in gene_ids and gene_id not in genes:
                    gene.pop("genome_builds", None)
                    genes[gene_id] = gene
    return transcripts, genes


# Set by the merge from current data, so not copied from the source transcript
_NOT_COPIED = {"genome_builds", "lrg", "lrg_protein", "suppressed"}


def _official_ungapped(build_data: dict) -> list[tuple[str, dict]]:
    """ [(contig, alignment)] of the ungapped_mismatch chromosome alignments (not cdot's) of a build """
    return [(contig, a) for contig, a in models.get_alignments(build_data)
            if _on_chromosome(contig) and not a.get("aligned_by") and _ungapped_mismatch(a)]


def _realign(build_data: dict, compartment: Compartment, sequence: str,
             genome_sequence: GenomeSequence) -> dict[str, list[dict]]:
    """ alt_alignments of a realigned (ungapped kind) transcript: the source's ungapped alignments, with
        genome_mismatch.alignment worked out from the genome. Raises ValueError("not_closer") unless splign's
        alignment has fewer bad_bases than the closest of them, ValueError("no_ungapped") if the source has none
        (it has changed since the jobs were made) """
    splign_bad = bad_bases(compartment, len(sequence))
    alt_alignments: dict[str, list[dict]] = defaultdict(list)
    source_bad = []
    for contig, alignment in _official_ungapped(build_data):
        bad, stats = ungapped_alignment_score(contig, alignment, genome_sequence, sequence,
                                              compartment.poly_a_length)
        source_bad.append(bad)
        alt = {k: alignment[k] for k in ("strand", "exons", "cds_start", "cds_end") if alignment.get(k) is not None}
        alt["start"], alt["stop"] = alt["exons"][0][0], alt["exons"][-1][1]
        genome_mismatch = {k: v for k, v in (alignment.get("genome_mismatch") or {}).items()
                           if k not in ("alignment", "transl_except")}
        if stats:
            genome_mismatch["alignment"] = stats
        if genome_mismatch:
            alt["genome_mismatch"] = genome_mismatch
        alt_alignments[contig].append(alt)
    if not source_bad:
        raise ValueError("no_ungapped", "")
    if splign_bad >= min(source_bad):
        raise ValueError("not_closer", f"splign {splign_bad} bad bases, source {min(source_bad)}")
    return dict(alt_alignments)


def to_json(args):
    sequences = read_fasta(os.path.join(args.work_dir, "transcripts.fa"))
    cds_by_transcript = read_cds(os.path.join(args.work_dir, "cds.tsv"))
    version = subprocess.run([args.splign, "-version"], capture_output=True, text=True).stdout.strip()
    aligned_by = version.replace(":", "")  # "splign: 2.1.0" -> "splign 2.1.0"
    genome_fasta = dict(a.split("=", 1) for a in args.genome_fasta or [])
    for genome_build, jobs_filename in _job_files(args.work_dir):
        build_dir = os.path.join(args.work_dir, genome_build)
        jobs_by_transcript = defaultdict(list)
        for job in read_jobs(jobs_filename):
            jobs_by_transcript[job["transcript"]].append(job)
        genome_sequence: Optional[GenomeSequence] = None
        if any(jobs[0]["kind"] in REALIGN_KINDS for jobs in jobs_by_transcript.values()):
            import pysam
            if genome_build not in genome_fasta:
                raise ValueError(f"{genome_build} has ungapped jobs, which need --genome-fasta {genome_build}=FASTA")
            genome_sequence = pysam.FastaFile(genome_fasta[genome_build]).fetch
        # The build's own record first, for the scaffold-only ones
        filenames = sorted(args.cdot_json, key=lambda f: _genome_builds(f) != [genome_build])
        transcripts, genes = read_transcripts(filenames, set(jobs_by_transcript))
        transcripts_by_contig = read_transcripts_by_contig(filenames[0], genome_build)

        aligned: dict[Output, dict[str, dict]] = {"alignments": {}, "realignments": {}}
        refused: dict[Output, list[dict]] = {"alignments": [], "realignments": []}
        counts: Counter[tuple[Kind, str]] = Counter()
        for transcript_id, transcript_jobs in sorted(jobs_by_transcript.items()):
            kind: Kind = transcript_jobs[0]["kind"]
            output = _output(kind)
            url = args.url.format(filename=_output_filename(output, genome_build))
            try:
                if (sequence := sequences.get(transcript_id)) is None:
                    raise ValueError("no_sequence", "")
                compartments_by_contig = {}
                for job in transcript_jobs:
                    filename = _splign_filename(os.path.join(build_dir, "splign"), job)
                    if not os.path.exists(filename):
                        raise ValueError("not_aligned", job["contig"])
                    contig, compartments = read_splign(filename)
                    compartments_by_contig[contig] = compartments
                source = transcripts[transcript_id]
                # The locus of a scaffold-only version is a projection of the scaffold, where a paralogue on the
                # chromosome is the risk. Other loci come from the gene's own transcripts on the build.
                paralogue_check = transcripts_by_contig if kind == "scaffold" else None
                contig, compartment = choose_alignment(transcript_jobs, compartments_by_contig, len(sequence),
                                                       _gene_keys(transcript_id, source), paralogue_check)
                if output == "realignments":
                    assert genome_sequence is not None  # Set above for a build with realign jobs
                    alt_alignments = _realign(source["genome_builds"][genome_build], compartment, sequence,
                                              genome_sequence)
                else:
                    # NCBI's exons are the suspect ones for a realignment, so aren't checked against
                    for build_data in source["genome_builds"].values():
                        check_split_exons(compartment, build_data["exons"])
                    alt_alignments = {}
                transcript = {k: v for k, v in source.items() if k not in _NOT_COPIED}
                # The CDS of some scaffold-only versions is wrong in the source, eg NM_014751.4
                if cds := cds_by_transcript.get(transcript_id):
                    if cds != (transcript.get("start_codon"), transcript.get("stop_codon")):
                        counts[(kind, "cds_from_ncbi")] += 1
                    transcript["start_codon"], transcript["stop_codon"] = cds
                build_data = {"url": url, "contig": contig, "aligned_by": aligned_by} | build_alignment(compartment)
                if stats := alignment_stats(compartment, len(sequence)):
                    build_data["genome_mismatch"] = {"alignment": stats}
                if (start_codon := transcript.get("start_codon")) is not None:
                    try:
                        _add_cds_start_end(build_data, start_codon, transcript["stop_codon"])
                    except ValueError as e:
                        raise ValueError("cds_not_aligned", str(e))
                if par := find_par_copy(contig, compartment, compartments_by_contig):
                    copy_contig, copy_compartment = par
                    copy_alignment = {"aligned_by": aligned_by} | build_alignment(copy_compartment)
                    if stats := alignment_stats(copy_compartment, len(sequence)):
                        copy_alignment["genome_mismatch"] = {"alignment": stats}
                    if start_codon is not None:
                        _add_cds_start_end(copy_alignment, start_codon, transcript["stop_codon"])
                    alt_alignments = {copy_contig: [copy_alignment]} | alt_alignments
                if alt_alignments:
                    _set_alt_alignments(build_data, alt_alignments)
                transcript["genome_builds"] = {genome_build: build_data}
                aligned[output][transcript_id] = transcript
                counts[(kind, "aligned")] += 1
            except ValueError as e:
                reason, detail = e.args if len(e.args) == 2 else ("error", str(e))
                refused[output].append({"transcript": transcript_id, "kind": kind, "reason": reason,
                                        "detail": detail})
                counts[(kind, reason)] += 1

        no_locus = read_jobs(os.path.join(build_dir, "no_locus.tsv"))
        for row in no_locus:
            counts[(row["kind"], row["reason"])] += 1
            refused[_output(row["kind"])].append({**row, "detail": ""})
        with open(os.path.join(build_dir, "refused.tsv"), "w") as f:
            writer = csv.DictWriter(f, REFUSED_FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerows(refused["alignments"] + refused["realignments"])
        print(f"{genome_build}: {sorted(counts.items())}")

        settings = {"splign_args": " ".join(SPLIGN_ARGS), "region_padding": REGION_PADDING,
                    "min_coverage": MIN_COVERAGE, "ambiguous_fraction": AMBIGUOUS_FRACTION}
        methods: dict[Output, str] = {
            "alignments": f"splign alignment of transcript versions with no {genome_build} chromosome placement",
            "realignments": f"splign realignment of transcript versions whose {genome_build} chromosome alignments "
                            f"may have lost their gaps"}
        for output, build_aligned in aligned.items():
            if not build_aligned and not refused[output]:
                continue
            used_genes = {gene_id: genes[gene_id] for t in build_aligned.values()
                          if (gene_id := t.get("gene_version")) in genes}
            kind_counts = {f"{kind} {result}": n for (kind, result), n in counts.items()
                           if _output(kind) == output}
            output_filename = os.path.join(args.output_dir, _output_filename(output, genome_build))
            write_cdot_json(output_filename, methods[output], args.cdot_json, used_genes, build_aligned,
                            [genome_build],
                            extra_metadata={"aligned_by": aligned_by, "settings": settings, "counts": kind_counts,
                                            "refused": {row["transcript"]: row["reason"] for row in refused[output]}})


def check(args):
    """ Prints a warning with the versions find_unplaced gives now that the splign files (alignments and
        realignments) neither align nor refuse, ie that were placed on a chromosome, or not in the data, when the
        splign files were made """
    transcripts_by_build, _genes = _read_builds(args.cdot_json)
    done_by_build: dict[str, set[str]] = defaultdict(set)
    for filename in args.splign_json:
        (genome_build,) = _genome_builds(filename)
        with gzip.open(filename) as f:
            done_by_build[genome_build].update(next(ijson.items(f, "metadata.refused"), {}))
            f.seek(0)
            done_by_build[genome_build].update(transcript_id for transcript_id, _ in ijson.kvitems(f, "transcripts"))
    for genome_build, done in done_by_build.items():
        missing: Counter[Kind] = Counter()
        examples = []
        for transcript_id, kind, _gene_id, _alignments in find_unplaced(genome_build, transcripts_by_build):
            if transcript_id not in done:
                missing[kind] += 1
                examples.append(transcript_id)
        if missing:
            print(f"WARNING: {genome_build}: {sum(missing.values())} transcript versions with no (or only an "
                  f"ungapped) chromosome alignment were not given to splign {dict(missing)}, "
                  f"eg {', '.join(examples[:10])}. To align them, rerun splign (docs/splign_alignments.md)")
        else:
            print(f"{genome_build}: splign was given every transcript version with no (or only an ungapped) "
                  "chromosome alignment")


def main():
    parser = ArgumentParser(description=__doc__.strip().split("\n\n")[0])
    parser.add_argument("--work-dir", help="Required by all but check")
    subparsers = parser.add_subparsers(dest="command", required=True)

    parser_jobs = subparsers.add_parser("jobs", help="Transcript versions to align, and where")
    parser_jobs.add_argument("cdot_json", nargs="+", help="Merged RefSeq cdot JSON of each genome build")
    parser_jobs.set_defaults(func=jobs)

    parser_fetch = subparsers.add_parser("fetch", help="Transcript sequences from NCBI")
    parser_fetch.add_argument("--batch-size", type=int, default=200)
    parser_fetch.set_defaults(func=fetch)

    parser_align = subparsers.add_parser("align", help="Run splign")
    parser_align.add_argument("--splign", required=True, help="splign executable")
    parser_align.add_argument("--genome-fasta", required=True, action="append", metavar="BUILD=FASTA",
                              help="Indexed genome FASTA with RefSeq contig names (NC_...), for each build")
    parser_align.add_argument("--processes", type=int, default=os.cpu_count())
    parser_align.set_defaults(func=align)

    parser_to_json = subparsers.add_parser("to_json", help="Write the cdot JSON files")
    parser_to_json.add_argument("cdot_json", nargs="+", help="The merged RefSeq cdot JSON files given to jobs")
    parser_to_json.add_argument("--splign", required=True, help="splign executable, for its version")
    parser_to_json.add_argument("--url", required=True,
                                help="Where the output will be published, {filename} is replaced")
    parser_to_json.add_argument("--genome-fasta", action="append", metavar="BUILD=FASTA",
                                help="As for align, for builds with ungapped jobs (to compare with the source)")
    parser_to_json.add_argument("--output-dir", required=True)
    parser_to_json.set_defaults(func=to_json)

    parser_check = subparsers.add_parser("check", help="Warn about versions the splign files don't cover")
    parser_check.add_argument("cdot_json", nargs="+", help="Merged RefSeq cdot JSON of each genome build")
    parser_check.add_argument("--splign-json", required=True, action="append",
                              help="splign output (alignments and realignments), for each build")
    parser_check.set_defaults(func=check)

    args = parser.parse_args()
    if args.command != "check" and not args.work_dir:
        parser.error("--work-dir is required")
    if args.command == "align":
        args.genome_fasta = dict(a.split("=", 1) for a in args.genome_fasta)
    args.func(args)


if __name__ == "__main__":
    main()
