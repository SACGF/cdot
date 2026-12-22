#!/usr/bin/env python3

import gzip
import ijson
import json
import logging
import os
import re
import sys
from argparse import ArgumentParser
from collections import defaultdict, Counter
from itertools import chain
from csv import DictReader
from cdot.models import AltAlignment, get_alignments, get_span
from generate_transcript_data.annotation_consortium import CONSORTIA
from generate_transcript_data.gff_parser import GTFParser, GFF3Parser, get_name_ac_map
from generate_transcript_data.hgnc import add_hgnc
from generate_transcript_data.json_encoders import SortedSetEncoder
from generate_transcript_data.json_schema_version import JSON_SCHEMA_VERSION
from generate_transcript_data.refseq_suppressed import add_suppressed
from generate_transcript_data.refseqgene import add_lrg, add_refseqgene, move_refseqgene_alignments, \
    read_repeat_gaps, resolve_refseqgene_repeat_gaps, use_least_gapped_refseqgene_alignments, write_repeat_gaps
from generate_transcript_data.transcript_builder import GENE_SYMBOL, TRANSCRIPT_GENE_SYMBOL
from generate_transcript_data.transcript_coordinates import transcript_position_to_genomic

# genome build -> combine_builds command line argument (the Snakefile uses this mapping too)
COMBINE_BUILDS_ARGS = {
    "GRCh37": "grch37",
    "GRCh38": "grch38",
    "T2T-CHM13v2.0": "t2t_chm13v2",
}


def _setup_arg_parser():
    parser = ArgumentParser(description='cdot JSON manipulation tools')
    parser.add_argument('--version', action='store_true', help='show version number')

    subparsers = parser.add_subparsers(dest='subcommand',
                                       help="Convert an annotation source to cdot JSON, or merge/combine/describe "
                                            "cdot JSON files. See '<sub-command> --help'")
    parser_gtf = subparsers.add_parser("gtf_to_json", help="Convert GTF to JSON")
    parser_gtf.add_argument("gtf_filename", help="GTF to convert to JSON")

    parser_gff3 = subparsers.add_parser("gff3_to_json", help="Convert GFF3 to JSON")
    parser_gff3.add_argument("gff3_filename", help="GFF3 to convert to JSON")

    for p in [parser_gtf, parser_gff3]:
        p.add_argument("--no-contig-conversion", action='store_true', default=False,
                       help="Used for genome builds with no bioutils assembly available. "
                            "Warning: Won't work with biocommons HGVS if set")
        p.add_argument("--keep-contigs-with-underscores", action='store_true', default=False)
        p.add_argument("--skip-missing-parents", action='store_true', default=False)
        p.add_argument("--annotation-consortium", choices=sorted(CONSORTIA),
                       help="Whose annotation conventions to use (HGNC/CCDS/protein versions etc are written "
                            "differently). Default: detected from the file")
        p.add_argument('--url', required=True, help='URL (source of GFF) to store in "reference_gtf.url"')
        p.add_argument('--genome-build', required=True, help="'GRCh37' or 'GRCh38'")
        p.add_argument('--gene-info-json', required=True, help="'JSON of gene info, produced by cdot_gene_info.py")
        p.add_argument('--gencode-hgnc-metadata', required=False, help="GENCODE HGNC metadata for adding HGNC to Ensembl")
        p.add_argument('--gene-canonical-transcripts-csv', required=False, help="Manually provide canonical transcripts (for Ensembl GRCh37)")
        p.add_argument('--genbank-cds', help="GenBank flat file of the transcripts (eg NCBI's knownrefseq_rna.gbff), "
                                             "its CDS gives the start/stop codons rather than the CDS rows")
        p.add_argument('--transcript-table', help="Gene, codons and protein of transcripts with only cDNA_match rows "
                                                  "(eg NCBI's knownrefseq_alignments), made by ncbi_alignments.py")

    parser_uta = subparsers.add_parser("uta_to_json", help="Convert UTA to JSON")
    parser_uta.add_argument("uta_csv_filename", help="UTA SQL CSV to convert to JSON")
    parser_uta.add_argument('--url', required=True, help='UTA URL to store in "reference_gtf.url"')
    parser_uta.add_argument('--genome-build', required=True, help="'GRCh37' or 'GRCh38'")

    parser_historical = subparsers.add_parser("merge_historical", help="Merge multiple JSON files (keeping latest)")
    parser_historical.add_argument('json_filenames', nargs="+", action="extend",
                                   help='cdot JSON.gz - list OLDEST to NEWEST (newest is kept)')
    parser_historical.add_argument("--no-genes", action='store_true',
                                   help="Save <5% space by not storing gene/version information")
    parser_historical.add_argument('--genome-build', required=True, help="'GRCh37' or 'GRCh38'")
    parser_historical.add_argument('--lrg-refseqgene', help="NCBI LRG_RefSeqGene, adds the LRG names")
    parser_historical.add_argument('--refseq-suppressed',
                                   help="Table from refseq_suppressed.py, marks the transcripts NCBI suppressed")
    parser_historical.add_argument('--hgnc-complete-set',
                                   help="HGNC complete set TSV, for current gene symbols, previous symbols and "
                                        "the HGNC IDs of Ensembl genes")

    parser_builds = subparsers.add_parser("combine_builds",
                                          help="Merge JSON files from different genome builds (any one or more)")
    for genome_build, arg in COMBINE_BUILDS_ARGS.items():
        parser_builds.add_argument(f'--{arg}', help=f'cdot JSON.gz for {genome_build}')
        parser_builds.add_argument(f'--{arg}-refseqgene-alignments', action="append",
                                   help=f"NCBI refseqgene alignments GFF3 for {genome_build}, for the RefSeqGene file. "
                                        "Repeat for each file, OLDEST to NEWEST (newest is kept for each NG_)")
    parser_builds.add_argument('--lrg-refseqgene', help="NCBI LRG_RefSeqGene, for the LRG of each NG_")
    parser_builds.add_argument('--refseqgene-output', help="Write the RefSeqGene (NG_) file here")
    parser_builds.add_argument('--refseqgene-repeat-gaps',
                               help="Stored NG_ repeat gap sequence comparisons (TSV), fetched from NCBI if missing")
    parser_builds.add_argument('--refseqgene-repeat-gaps-output',
                               help="Write the stored and newly fetched NG_ repeat gap sequence comparisons here")

    parser_release_notes = subparsers.add_parser("release_notes", help="JSON file to retrieve release notes")
    parser_release_notes.add_argument("json_filename", help="cdot JSON file")
    parser_release_notes.add_argument("--show-urls", action='store_true', default=False)

    # I want this to be subcommands rather than global (would need to be listed before subcommand)
    for p in [parser_gtf, parser_gff3, parser_uta, parser_historical, parser_builds]:
        p.add_argument('--output', required=True, help='Output filename')

    return parser


def add_gene_info(gene_info_filename: str, genes):
    """ The gene summary info is from RefSeq - and is stored under Entrez IDs
        we'll look up the ID with RefSeq, but use Symbol for Ensembl """

    refseq_gene_summary_api_retrieval_date = None
    if genes:
        with gzip.open(gene_info_filename) as gi_f:
            gene_info_data = json.load(gi_f)
            gene_info = gene_info_data["gene_info"]
            refseq_gene_summary_api_retrieval_date = gene_info_data["api_retrieval_date"]
            gene_info_by_symbol = {}
            for gi in gene_info.values():
                if gene_symbol := gi.pop(GENE_SYMBOL, None):  # Remove so that we don't copy via update
                    gene_info_by_symbol[gene_symbol] = gi

        for gene_id, gene in genes.items():
            gi = gene_info.get(gene_id)
            if not gi:
                if gene_symbol := gene.get(GENE_SYMBOL):
                    gi = gene_info_by_symbol.get(gene_symbol)
            if gi:
                gene.update(gi)

    return refseq_gene_summary_api_retrieval_date


def add_gencode_hgnc(gencode_hgnc_filename: str, genes, transcripts):
    """ Ensembl GTFs do not contain HGNC IDs like RefSeq does
        We want genes and transcripts to have eg "hgnc": "14472"
        GENCODE has this - https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/
        And getting the right gencode from GENCODE -> HGNC mappings
        https://www.gencodegenes.org/human/releases.html """

    if gencode_hgnc_filename and genes and transcripts:
        # the GENCODE metadata HGNC files is in transcripts
        transcript_gene_versions = {}
        for transcript_accession, tdata in transcripts.items():
            if gene_version := tdata.get("gene_version"):
                transcript_gene_versions[transcript_accession] = gene_version

        num_gencode_transcripts = 0
        num_gtf_transcripts = 0
        given_2_col_warning = False
        with gzip.open(gencode_hgnc_filename, "rt") as gi_f:
            # Line looks like: ENST00000624431.2	DDX11L17	HGNC:55080
            for line in gi_f.readlines():
                line = line.strip()
                if not line:
                    continue  # eg trailing blank line
                columns = line.split("\t")
                num_columns = len(columns)
                if num_columns == 3:
                    transcript_accession, hgnc_symbol, raw_hgnc = columns
                elif num_columns == 2:
                    if not given_2_col_warning:
                        logging.warning("No HGNC ID in '%s' (GENCODE before v31 has none). Merging with "
                                        "--hgnc-complete-set fills them in", line)
                        given_2_col_warning = True
                    continue
                else:
                    raise ValueError(f"Expected 2 or 3 TSV values in line: '{line}'")
                # Make sure final columns looks like "HGNC:55080"
                prefix, hgnc_id = raw_hgnc.split(":", maxsplit=2)
                if prefix != "HGNC":
                    raise ValueError(f"Bad Gencode HGNC line: '{line}'")
                num_gencode_transcripts += 1
                if transcript_data := transcripts.get(transcript_accession):
                    if gene_symbol := transcript_data.get(TRANSCRIPT_GENE_SYMBOL):
                        if gene_symbol != hgnc_symbol:
                            logging.warning("%s: symbol '%s' does not match GTF symbol: '%s'. GTF/gencode mismatch?",
                                            raw_hgnc, hgnc_symbol, gene_symbol)
                    transcript_data["hgnc"] = hgnc_id
                    num_gtf_transcripts += 1
                    if gene_version := transcript_data.get("gene_version"):
                        if gene_data := genes.get(gene_version):
                            gene_data["hgnc"] = hgnc_id

        logging.info("Read %d gencode HGNC records, updated %d GTF transcripts",
                     num_gencode_transcripts, num_gtf_transcripts)


def add_canonical_transcripts(gene_canonical_transcripts_csv: str, genome_build: str, transcripts):
    """ Ensembl GRCh37 GTFs do not contain canonical transcripts info, so manually add.
        @see https://github.com/SACGF/cdot/issues/36 and ensembl_grch37_canonical_transcripts py / csv
    """

    if gene_canonical_transcripts_csv and transcripts:
        gene_canonical_transcripts = {}
        with open(gene_canonical_transcripts_csv) as f:
            header = f.readline().strip()
            if header != "gene_id,canonical_transcript":
                raise ValueError(f"file: '{gene_canonical_transcripts_csv}' had unexpected header line: '{header}'")
            for line in f.readlines():
                gene_id, canonical_transcript = line.strip().split(",")
                gene_canonical_transcripts[gene_id] = canonical_transcript

        if gene_canonical_transcripts:
            for transcript_accession, tdata in transcripts.items():
                if gene_version := tdata.get("gene_version"):
                    if canonical_transcript := gene_canonical_transcripts.get(gene_version):
                        if transcript_accession == canonical_transcript:
                            # Add to tag, which is optional comma separated list at this point (made in gff_parser)
                            if build_data := tdata["genome_builds"].get(genome_build):
                                if tag := build_data.get("tag"):
                                    tag_list = tag.split(",")
                                else:
                                    tag_list = []
                                tag_list.append("Ensembl_canonical")
                                build_data["tag"] = ",".join(tag_list)


def gtf_to_json(args):
    _gff_to_json(args, GTFParser, args.gtf_filename, "Single GTF file")


def gff3_to_json(args):
    _gff_to_json(args, GFF3Parser, args.gff3_filename, "Single GFF3 file")


def _gff_to_json(args, parser_class, filename, method):
    if args.no_contig_conversion:
        logging.warning("Skipping chrom/contig conversion. File won't work with Biocommons HGVS")
    parser = parser_class(filename, args.genome_build, args.url,
                          discard_contigs_with_underscores=not args.keep_contigs_with_underscores,
                          no_contig_conversion=args.no_contig_conversion,
                          skip_missing_parents=args.skip_missing_parents,
                          annotation_consortium=args.annotation_consortium,
                          genbank_cds=args.genbank_cds, transcript_table=args.transcript_table)
    print(f"Using {parser.consortium.name} annotation conventions")
    genes, transcripts = parser.get_genes_and_transcripts()
    if cds_not_aligned := _add_cds_from_codons(args.genome_build, transcripts):
        print(f"Skipped {len(cds_not_aligned)} transcripts with a CDS outside the alignment: {cds_not_aligned[:20]}")
    refseq_gene_summary_api_retrieval_date = add_gene_info(args.gene_info_json, genes)
    add_gencode_hgnc(args.gencode_hgnc_metadata, genes, transcripts)
    add_canonical_transcripts(args.gene_canonical_transcripts_csv, args.genome_build, transcripts)
    # Read by merge_historical
    extra_metadata = {"rejected_alignments": parser.rejected_alignments} if parser.rejected_alignments else None
    write_cdot_json(args.output, method, [filename],
                    genes, transcripts, [args.genome_build],
                    refseq_gene_summary_api_retrieval_date=refseq_gene_summary_api_retrieval_date,
                    extra_metadata=extra_metadata)


def _add_cds_start_end(alignment, start_codon, stop_codon):
    """ Set an alignment's cds_start/cds_end from the start/stop codon transcript positions, as some data
        sources (eg UTA) do not provide them. Values are 0-based half-open in genomic order, matching the
        GFF parser """
    strand = alignment["strand"]
    exons = alignment["exons"]
    # First and last CDS bases (0-based transcript positions)
    first_cds_base = transcript_position_to_genomic(strand, exons, start_codon)
    last_cds_base = transcript_position_to_genomic(strand, exons, stop_codon - 1)
    if strand == '-':
        (first_cds_base, last_cds_base) = (last_cds_base, first_cds_base)

    alignment["cds_start"] = first_cds_base
    alignment["cds_end"] = last_cds_base + 1


def _add_cds_from_codons(genome_build, transcripts) -> list[str]:
    """ cds_start/cds_end of transcripts with codons but no CDS rows (only cDNA_match rows, with the codons from
        --transcript-table). Those whose CDS is outside an alignment are removed, and returned """
    cds_not_aligned = []
    for transcript_accession, transcript in list(transcripts.items()):
        build_data = transcript["genome_builds"][genome_build]
        if "start_codon" not in transcript or "cds_start" in build_data:
            continue
        alignments = [build_data, *chain.from_iterable((build_data.get("alt_alignments") or {}).values())]
        try:
            for alignment in alignments:
                _add_cds_start_end(alignment, transcript["start_codon"], transcript["stop_codon"])
        except ValueError:
            del transcripts[transcript_accession]
            cds_not_aligned.append(transcript_accession)
    return cds_not_aligned


def _uta_alignment(data) -> dict:
    exons = _convert_uta_exons(data["exon_starts"], data["exon_ends"], data["cigars"])
    return {
        "strand": "+" if data["strand"] == "1" else "-",
        "exons": exons,
        "start": exons[0][0],
        "stop": exons[-1][1],
    }


def uta_to_json(args):
    """ The UTA query has a row per transcript and contig. Contigs of other assemblies are skipped, the chromosome
        (chrX for PAR) is the primary alignment and patches and alt loci go in alt_alignments, as from a GFF """
    build_contigs = set(get_name_ac_map(args.genome_build).values())
    genes_by_id = {}
    transcripts_by_id = {}
    skipped_rows = Counter()  # reason -> count, written to the metadata

    rows_by_transcript = defaultdict(list)
    for data in DictReader(open(args.uta_csv_filename)):
        transcript_accession = data["ac"]
        if "/" in transcript_accession:
            skipped_rows["accession_with_range"] += 1  # eg "NM_001202404.1/111..1620"
        elif data["contig"] not in build_contigs:
            skipped_rows["other_assembly"] += 1
        else:
            rows_by_transcript[transcript_accession].append(data)

    for transcript_accession, rows in rows_by_transcript.items():
        rows.sort(key=lambda r: (not r["contig"].startswith("NC_"), r["contig"]))
        data = rows[0]
        gene_symbol = data["hgnc"]

        # PyReference expects a gene versions etc - we don't know these so will make a fake one.
        # Anything starting with "_" is not copied over
        fake_gene_version = "_" + gene_symbol
        gene = genes_by_id.get(fake_gene_version)
        if gene is None:
            genes_by_id[fake_gene_version] = {
                GENE_SYMBOL: gene_symbol,
                "transcripts": [transcript_accession],
                "url": args.url,
            }
        elif transcript_accession not in gene["transcripts"]:
            gene["transcripts"].append(transcript_accession)

        genome_build_coordinates = {"url": args.url, "contig": data["contig"]} | _uta_alignment(data)
        transcript_data = {
            "id": transcript_accession,
            TRANSCRIPT_GENE_SYMBOL: gene_symbol,
            "gene_version": fake_gene_version,
        }
        alt_alignments = {row["contig"]: [_uta_alignment(row)] for row in rows[1:]}
        if cds_start_i := data["cds_start_i"]:
            start_codon = transcript_data["start_codon"] = int(cds_start_i)
            stop_codon = transcript_data["stop_codon"] = int(data["cds_end_i"])
            try:
                _add_cds_start_end(genome_build_coordinates, start_codon, stop_codon)
            except ValueError as ve:
                print(f"Warning: Skipped {transcript_accession} due to exception: {ve}")
                skipped_rows["cds_outside_exons"] += len(rows)
                continue
            for contig, (alignment,) in list(alt_alignments.items()):
                try:
                    _add_cds_start_end(alignment, start_codon, stop_codon)
                except ValueError:
                    skipped_rows["alt_alignment_cds_outside_exons"] += 1
                    del alt_alignments[contig]

        if protein := data["protein"]:
            protein = protein.split(",")[0]  # only want 1
            transcript_data["protein"] = protein

        if alt_alignments:
            _set_alt_alignments(genome_build_coordinates, alt_alignments)
        transcript_data["genome_builds"] = {args.genome_build: genome_build_coordinates}
        transcripts_by_id[transcript_accession] = transcript_data

    print("Writing UTA to cdot JSON.gz")
    method = "Conversion of Universal Transcript Archive dump"
    write_cdot_json(args.output, method, [args.uta_csv_filename],
                    genes_by_id, transcripts_by_id, [args.genome_build],
                    extra_metadata={"skipped_rows": dict(skipped_rows)})


def _convert_uta_exons(exon_starts, exon_ends, cigars):
    # UTA is output sorted in exon order (stranded)
    exon_starts = exon_starts.split(",")
    exon_ends = exon_ends.split(",")
    cigars = cigars.split(",")
    exons = []
    ex_ord = 0
    ex_transcript_start = 1  # UTA tx start/end are 0 based, cdot = 1 based
    for ex_start, ex_end, ex_cigar in zip(exon_starts, exon_ends, cigars):
        gap, exon_length = _cigar_to_gap_and_length(ex_cigar)
        ex_transcript_end = ex_transcript_start + exon_length - 1
        exons.append((int(ex_start), int(ex_end), ex_ord, ex_transcript_start, ex_transcript_end, gap))
        ex_transcript_start += exon_length
        ex_ord += 1

    exons.sort(key=lambda e: e[0])  # Genomic order
    return exons


_CIGAR_OP_CONVERSION = {
    "=": "M",
    "D": "I",
    "I": "D",
    "X": "M",  # X=mismatch, GTF gap doesn't have mismatch, so count as match
}
_CIGAR_PATTERN = re.compile(r"(\d+)([" + "".join(_CIGAR_OP_CONVERSION.keys()) + "])")


def _cigar_to_gap_and_length(cigar):
    """
        UTA performs their own alignment, and stores a CIGAR string of alignments

        We need to convert to the GFF3 gap attribute, see:

        But UTA/GFF3 has to/from sequences inverted, so insertion is a deletion

        Example input:  CIGAR = '194=1D60=1D184='
        Example output:   gap = 'M194 I1 M60 I1 M184'
    """
    gap_ops = []
    exon_length = 0

    # Attempt to simplify gap - if there are 2 matches together, we can join them
    # If it's all matches, we can just return None
    m = 0  # Merge adjacent matches
    for (length_str, cigar_code) in _CIGAR_PATTERN.findall(cigar):
        length = int(length_str)
        # Cigar code I = deletion in transcript (insertion in reference) so don't count that for exon length
        if cigar_code != 'I':
            exon_length += length
        op = _CIGAR_OP_CONVERSION[cigar_code]
        if op == 'M':
            m += length
        else:
            if m:
                gap_ops.append('M' + str(m))
                m = 0
            gap_ops.append(op + length_str)

    if m:  # Leftovers
        if gap_ops:
            gap_ops.append('M' + str(m))
        else:
            return None, exon_length  # All matches

    gap = " ".join(gap_ops)
    return gap, exon_length


def get_gene_extents(transcripts) -> dict:
    """{gene_version: {build: [{"contig", "strand", "start", "stop"}]}}, the ``Gene.genome_builds`` of each
    gene named by a transcript's ``gene_version``, from ``transcripts`` ({accession: transcript}, typed or
    dicts, eg ``CdotData.transcripts``)"""
    spans = defaultdict(lambda: defaultdict(dict))  # gene -> build -> (contig, strand) -> (start, stop)
    for transcript in transcripts.values():
        if gene_version := transcript.get("gene_version"):
            for build, build_data in transcript["genome_builds"].items():
                build_spans = spans[gene_version][build]
                for contig, alignment in get_alignments(build_data):
                    start, stop = get_span(alignment)
                    key = (contig, alignment["strand"])
                    if existing := build_spans.get(key):
                        start, stop = min(start, existing[0]), max(stop, existing[1])
                    build_spans[key] = (start, stop)
    return {gene_version: {build: [{"contig": contig, "strand": strand, "start": start, "stop": stop}
                                   for (contig, strand), (start, stop) in sorted(build_spans.items())]
                           for build, build_spans in gene_builds.items()}
            for gene_version, gene_builds in spans.items()}


def write_sorted_json(data: dict, outfile, batch_size=1000):
    """ Writes what json.dump(data, outfile, cls=SortedSetEncoder, sort_keys=True) does (keys sorted so
        diffs work), several times faster: json.dump only uses the Python encoder, this uses the C one
        on a batch of records (eg transcripts) at a time, so the file is never held as one string """
    encode = SortedSetEncoder(sort_keys=True).encode

    def write_dict(d, write_value):
        outfile.write("{")
        for i, (key, value) in enumerate(sorted(d.items())):
            if i:
                outfile.write(", ")
            outfile.write(encode(key) + ": ")
            write_value(value)
        outfile.write("}")

    def write_records(records):
        if isinstance(records, dict) and len(records) > batch_size:
            items = sorted(records.items())
            outfile.write("{")
            for i in range(0, len(items), batch_size):
                # A dict encodes as '{...}', the records of a batch go in the enclosing one without them
                batch = encode(dict(items[i:i + batch_size]))[1:-1]
                outfile.write(", " + batch if i else batch)
            outfile.write("}")
        else:
            outfile.write(encode(records))

    write_dict(data, write_records)


def write_cdot_json(filename: str, method: str, input_files, genes, transcript_versions, genome_builds,
                    refseq_gene_summary_api_retrieval_date=None, extra_metadata=None, refseqgene=None):
    """ extra_metadata: anything else the conversion wants to record in "metadata" """
    print(f"Writing cdot file: '{filename}'")
    data = {
        # We also write these in metadata now, but keep for legacy compatability
        "cdot_version": JSON_SCHEMA_VERSION,
        "genome_builds": genome_builds,
        "transcripts": transcript_versions,
    }
    if genes:
        for gene_accession, gene_genome_builds in get_gene_extents(transcript_versions).items():
            if gene_data := genes.get(gene_accession):
                gene_data["genome_builds"] = gene_genome_builds
        data["genes"] = genes
    if refseqgene:
        data["refseqgene"] = refseqgene
    if refseq_gene_summary_api_retrieval_date:
        data["refseq_gene_summary_api_retrieval_date"] = refseq_gene_summary_api_retrieval_date

    url_counts = Counter()
    for tv in transcript_versions.values():
        for build_coordinates in tv["genome_builds"].values():
            url_counts[build_coordinates["url"]] += 1

    data["metadata"] = {
        "method": method,
        "input_files": input_files,
        "sys.argv": " ".join(sys.argv),
        "url_counts": dict(url_counts.most_common()),
        "cdot_version": JSON_SCHEMA_VERSION,
        "genome_builds": genome_builds
    }
    if extra_metadata:
        data["metadata"].update(extra_metadata)

    with gzip.open(filename, 'wt') as outfile:
        write_sorted_json(data, outfile)


def merge_historical(args):
    """ Loads multiple JSON files, produces a file with the latest transcript version """
    gene_versions = {}  # We only keep those that are in the latest transcript version
    transcript_versions = {}
    gene_accessions_for_symbol = defaultdict(set)
    rejected_alignments = _read_rejected_alignments(args.json_filenames)

    for filename in args.json_filenames:
        print(f"Loading '{filename}'")
        with gzip.open(filename) as f:
            json_builds = next(ijson.items(f, "genome_builds", use_float=True), None)
            if json_builds != [args.genome_build]:
                raise ValueError(f"'{filename}' needs to have only {args.genome_build} data (has {json_builds})")

            f.seek(0)  # Reset for next ijson call
            for gene_accession, gene_version in ijson.kvitems(f, "genes", use_float=True):
                gene_versions[gene_accession] = gene_version
                if not gene_accession.startswith("_"):
                    gene_accessions_for_symbol[gene_version[GENE_SYMBOL]].add(gene_accession)

            f.seek(0)  # Reset for next ijson call
            for transcript_accession, historical_transcript_version in ijson.kvitems(f, "transcripts", use_float=True):
                if rejected := rejected_alignments.get(transcript_accession):
                    build_data = historical_transcript_version["genome_builds"][args.genome_build]
                    if _remove_rejected_alignments(build_data, rejected):
                        continue
                gene_accession = historical_transcript_version["gene_version"]
                gene_version = gene_versions.get(gene_accession)
                if gene_version is None:
                    raise ValueError(f"'{filename}' transcript '{transcript_accession}' has gene_version "
                                     f"'{gene_accession}' which is not in 'genes' of this or earlier files "
                                     "(was it written with --no-genes?)")

                if gene_accession.startswith("_"):  # Not real - fake UTA so try and grab old one
                    fixed_ga = None
                    if previous_tv := transcript_versions.get(transcript_accession):
                        fixed_ga = previous_tv.get("gene_version")
                    if not fixed_ga:
                        gene_symbol = gene_version[GENE_SYMBOL]
                        if potential_ga := gene_accessions_for_symbol.get(gene_symbol):
                            # Several genes can share a symbol. Take the lowest accession (string order) so
                            # the output does not depend on set iteration order (PYTHONHASHSEED)
                            fixed_ga = min(potential_ga)
                    if fixed_ga:
                        gene_accession = fixed_ga
                historical_transcript_version["gene_version"] = gene_accession
                if previous_tv := transcript_versions.get(transcript_accession):
                    # UTA has no description, keep the one from an earlier GFF
                    if "description" not in historical_transcript_version:
                        if description := previous_tv.get("description"):
                            historical_transcript_version["description"] = description
                    previous_build_data = previous_tv["genome_builds"][args.genome_build]
                    if _on_chromosome(previous_build_data) and \
                            not _on_chromosome(historical_transcript_version["genome_builds"][args.genome_build]):
                        # eg the later source has the transcript only on a patch
                        _keep_chromosome_alignment(historical_transcript_version, previous_tv, args.genome_build)
                    else:
                        _add_missing_alt_alignments(historical_transcript_version, previous_tv, args.genome_build,
                                                    previous_build_data.get("alt_alignments") or {})
                transcript_versions[transcript_accession] = historical_transcript_version

    genes = {}  # Only keep those that are used in kept transcript versions
    for tv in transcript_versions.values():
        if not args.no_genes:
            if gene_accession := tv.get("gene_version"):
                genes[gene_accession] = gene_versions[gene_accession]

    # The NCBI files are current, so are applied to the merged transcripts rather than each source
    if args.lrg_refseqgene:
        add_lrg(transcript_versions, args.lrg_refseqgene)
    if args.refseq_suppressed:
        num_suppressed = add_suppressed(transcript_versions, args.refseq_suppressed)
        print(f"Marked {num_suppressed} suppressed transcripts")
    # HGNC is current too. Older sources have the gene symbols of their release, older Ensembl no HGNC IDs
    if args.hgnc_complete_set:
        hgnc_counts = add_hgnc(args.hgnc_complete_set, genes, transcript_versions)
        print(f"HGNC: {dict(hgnc_counts)}")
    current_files = [args.lrg_refseqgene, args.refseq_suppressed, args.hgnc_complete_set]
    input_files = args.json_filenames + [f for f in current_files if f]
    method = "Merge historical"
    write_cdot_json(args.output, method, input_files,
                    genes, transcript_versions, [args.genome_build])


def _read_rejected_alignments(json_filenames) -> dict[str, list]:
    """ {transcript accession: [[contig, exon (start, end)s]]} the parser rejected in any of the files """
    rejected_alignments = defaultdict(list)
    for filename in json_filenames:
        with gzip.open(filename) as f:
            metadata = next(ijson.items(f, "metadata", use_float=True), {})
            for transcript_accession, rejected in metadata.get("rejected_alignments", {}).items():
                rejected_alignments[transcript_accession].extend(rejected)
    return rejected_alignments


def _remove_rejected_alignments(build_data, rejected) -> bool:
    """ Removes the alt_alignments with the exons of one the parser rejected in another source, where this source
        only has the exception (no gaps, cDNA_match stats or Note counts) so doesn't show it as wrong. Returns
        whether the primary alignment is one, so the version can't be used from this source """
    def is_rejected(contig, alignment):
        exons = alignment["exons"]
        return [contig, [exon[:2] for exon in exons]] in rejected and not any(exon[5] for exon in exons) \
            and alignment.get("genome_mismatch", {}).keys() == {"exceptions"}

    if alt_alignments := build_data.pop("alt_alignments", None):
        build_data.pop("other_chroms", None)
        kept = {contig: [a for a in alignments if not is_rejected(contig, a)]
                for contig, alignments in alt_alignments.items()}
        if kept := {contig: alignments for contig, alignments in kept.items() if alignments}:
            _set_alt_alignments(build_data, kept)
    return is_rejected(build_data["contig"], build_data)


def _on_chromosome(build_data) -> bool:
    return build_data["contig"].startswith("NC_")


# The fields of one alignment. GenomeBuild has them for its primary alignment
_ALIGNMENT_FIELDS: tuple[str, ...] = AltAlignment.__struct_fields__
_CODONS = ("start_codon", "stop_codon")


def _all_alignments(build_data) -> dict:
    """ The primary alignment and alt_alignments, by contig, primary first on its contig """
    primary = {k: build_data[k] for k in _ALIGNMENT_FIELDS if k in build_data}
    alignments = dict(build_data.get("alt_alignments") or {})
    alignments[build_data["contig"]] = [primary] + alignments.get(build_data["contig"], [])
    return alignments


def _same_cds(transcript_version, other_tv) -> bool:
    return all(other_tv.get(codon) == transcript_version.get(codon) for codon in _CODONS)


def _keep_chromosome_alignment(transcript_version, previous_tv, genome_build):
    """ transcript_version is off the chromosome and previous_tv (an earlier source) is on it. Makes the
        chromosome alignment the primary one, with the fields that describe it, and moves transcript_version's
        alignments to alt_alignments. They are dropped when the CDS differs (alt_alignments have genomic CDS
        coordinates), and the codons are then the chromosome alignment's """
    build_data = transcript_version["genome_builds"][genome_build]
    previous_build_data = previous_tv["genome_builds"][genome_build]
    alt_alignments = dict(previous_build_data.get("alt_alignments") or {})
    if _same_cds(transcript_version, previous_tv):
        alt_alignments |= _all_alignments(build_data)
    else:
        for codon in _CODONS:
            transcript_version.pop(codon, None)
            if codon in previous_tv:
                transcript_version[codon] = previous_tv[codon]
    of_alignment = ("url", "contig", *_ALIGNMENT_FIELDS, "note", "warnings")
    for key in (*of_alignment, "alt_alignments", "other_chroms"):
        build_data.pop(key, None)
    build_data.update({k: previous_build_data[k] for k in of_alignment if k in previous_build_data})
    if alt_alignments:
        _set_alt_alignments(build_data, alt_alignments)


def _add_missing_alt_alignments(transcript_version, other_tv, genome_build, other_alignments: dict):
    """ Adds the other source's alignments on contigs transcript_version doesn't align to, eg patches
        missing from UTA. Only when the CDS is the same, as alt_alignments have genomic CDS coordinates """
    if not _same_cds(transcript_version, other_tv):
        return
    build_data = transcript_version["genome_builds"][genome_build]
    alt_alignments = build_data.get("alt_alignments") or {}
    have_contigs = set(alt_alignments) | {build_data["contig"]}
    if missing := {c: a for c, a in other_alignments.items() if c not in have_contigs}:
        _set_alt_alignments(build_data, alt_alignments | missing)


def _set_alt_alignments(build_data, alt_alignments: dict):
    """ alt_alignments sorted by contig, and other_chroms (the contigs besides the primary one), as the GFF
        transcript builder writes them """
    build_data["alt_alignments"] = dict(sorted(alt_alignments.items()))
    if other_chroms := set(alt_alignments) - {build_data["contig"]}:
        build_data["other_chroms"] = other_chroms


def combine_builds(args):
    print("combine_builds")
    genome_build_filename = {}
    for genome_build, arg in COMBINE_BUILDS_ARGS.items():
        if filename := getattr(args, arg):
            genome_build_filename[genome_build] = filename
    if not genome_build_filename:
        build_args = ", ".join(f"--{arg}" for arg in COMBINE_BUILDS_ARGS.values())
        raise ValueError(f"combine_builds needs at least one genome build JSON file ({build_args})")
    urls_different_coding = defaultdict(list)
    genes = {}
    transcript_versions = {}
    for genome_build, filename in genome_build_filename.items():
        with gzip.open(filename) as f:
            # TODO: Check cdot versions
            json_builds = next(ijson.items(f, "genome_builds", use_float=True), None)
            if json_builds != [genome_build]:
                raise ValueError(f"JSON file provided for {genome_build} needs to have only {genome_build} "
                                 f"data (has {json_builds})")

            f.seek(0)  # Reset for next ijson call
            for transcript_id, build_transcript in ijson.kvitems(f, "transcripts", use_float=True):
                genome_builds = {}
                existing_transcript = transcript_versions.get(transcript_id)
                if existing_transcript:
                    genome_builds = existing_transcript["genome_builds"]
                    # Latest always used, but check existing - if codons are different old versions are wrong so remove
                    for field in ["start_codon", "stop_codon"]:
                        old = existing_transcript.get(field)
                        new = build_transcript.get(field)
                        if old != new:  # Old relied on different codons so is obsolete
                            for build_coordinates in genome_builds.values():
                                url = build_coordinates["url"]
                                urls_different_coding[url].append(transcript_id)
                            genome_builds = {}

                genome_builds[genome_build] = build_transcript["genome_builds"][genome_build]
                # Use latest (with merged genome builds)
                build_transcript["genome_builds"] = genome_builds
                transcript_versions[transcript_id] = build_transcript

            f.seek(0)  # Reset for next ijson call
            for gene_id, gene_data in ijson.kvitems(f, "genes", use_float=True):
                genes[gene_id] = gene_data

    refseqgene_alignments = {genome_build: filenames for genome_build, arg in COMBINE_BUILDS_ARGS.items()
                             if (filenames := getattr(args, f"{arg}_refseqgene_alignments"))}
    refseqgene = add_refseqgene(transcript_versions, refseqgene_alignments, args.lrg_refseqgene)
    for transcript in transcript_versions.values():
        use_least_gapped_refseqgene_alignments(transcript["genome_builds"])
    repeat_gaps = read_repeat_gaps(args.refseqgene_repeat_gaps)
    num_stored = len(repeat_gaps)
    num_resolved = resolve_refseqgene_repeat_gaps(transcript_versions, repeat_gaps)
    print(f"NG_ alignments: {num_resolved} gap pairs in repeats written as matches, "
          f"{len(repeat_gaps) - num_stored} sequence comparisons fetched")
    if args.refseqgene_repeat_gaps_output:
        write_repeat_gaps(args.refseqgene_repeat_gaps_output, repeat_gaps)

    move_refseqgene_alignments(transcript_versions, refseqgene)

    method = "Combine multiple genome builds"
    write_cdot_json(args.output, method, list(genome_build_filename.values()),
                    genes, transcript_versions, list(genome_build_filename.keys()))
    if args.refseqgene_output:
        input_files = [args.lrg_refseqgene, *chain.from_iterable(refseqgene_alignments.values())]
        write_cdot_json(args.refseqgene_output, "RefSeqGene", [f for f in input_files if f], None, {},
                        list(refseqgene_alignments), refseqgene=refseqgene)

    if urls_different_coding:
        print("Some transcripts were removed as they had different coding coordinates from latest")
        for url, transcript_ids in urls_different_coding.items():
            print(f"{url}: {','.join(transcript_ids)}")

def release_notes(args):
    with gzip.open(args.json_filename) as f:
        metadata = next(ijson.items(f, "metadata", use_float=True), None)
        if metadata is None:
            raise ValueError("No metadata in JSON (requires schema version >=0.2.31)")
        print(f"### {os.path.basename(args.json_filename)}")
        print(f"Method: {metadata['method']}")
        if args.show_urls and metadata.get("url_counts"):
            print("Urls:")
            # Put in descending order
            url_counts = Counter(metadata["url_counts"])
            for url, count in url_counts.most_common():
                print(f"- {url}: {count}")
        else:
            print("Input files:")
            for input_file in metadata["input_files"]:
                print(f"- {input_file}")



def main():
    parser = _setup_arg_parser()
    args = parser.parse_args()
    if args.version:
        print(JSON_SCHEMA_VERSION)
        sys.exit(0)

    if args.subcommand is None:
        parser.print_help()
        sys.exit(0)

    subcommands = {
        "gtf_to_json": gtf_to_json,
        "gff3_to_json": gff3_to_json,
        "merge_historical": merge_historical,
        "combine_builds": combine_builds,
        "uta_to_json": uta_to_json,
        "release_notes": release_notes,
    }
    subcommands[args.subcommand](args)


if __name__ == '__main__':
    main()
