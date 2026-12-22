""" GTF / GFF3 readers: work out the gene -> transcript -> exon/CDS hierarchy from each file format
    and feed it to a TranscriptBuilder, asking the AnnotationConsortium (RefSeq/Ensembl) for anything
    the two consortia write differently. See issue #101 """
import abc
import csv
import logging
import re
from bioutils.assemblies import get_assembly
from collections import Counter, defaultdict
from typing import Optional

from cdot.hgvs.dataproviders.json_data_provider import _get_patch_assembly_name
from generate_transcript_data.alt_scaffold_placement import ENSEMBL_PATCH_PREFIX, ChromosomeScaffold, \
    get_chromosome_scaffolds, get_ensembl_patch_placements
from generate_transcript_data.annotation_consortium import get_annotation_consortium, detect_annotation_consortium
from generate_transcript_data.file_utils import open_text
from generate_transcript_data.gff_reader import Feature, GFFReader
from generate_transcript_data.transcript_builder import TranscriptBuilder, CODING_FEATURES, GENE_SYMBOL

EXCLUDE_BIOTYPES = {"transcript"}  # feature.type we won't put into biotype


def get_name_ac_map(assembly_name):
    """ Maps sequence names (eg '1'), UCSC names (eg 'chr1', 'chr1_KI270706v1_random') and GenBank accessions
        (Ensembl scaffolds eg 'GL000008.2') to RefSeq accessions. Ensembl patch/haplotype names ('CHR_' + GRC
        name) also need their coordinates converted, see alt_scaffold_placement.py """
    name_ac_map = {}
    for sequence in get_assembly(_get_patch_assembly_name(assembly_name))["sequences"]:
        refseq_ac = sequence["refseq_ac"]
        name_ac_map[sequence["name"]] = refseq_ac
        name_ac_map[sequence["genbank_ac"]] = refseq_ac
        for alias in sequence["aliases"]:
            name_ac_map[alias] = refseq_ac
    return name_ac_map


def read_genbank_records(lines) -> dict[str, dict]:
    """ {transcript accession: row of TRANSCRIPT_TABLE_COLUMNS} from the lines of a GenBank flat file, eg NCBI's
        knownrefseq_rna.gbff: the gene of the gene feature, and the codons and protein of the first CDS with a
        protein_id (a pseudo CDS has none). Codons are 0-based half-open transcript positions """
    records = {}
    row = None
    feature_type = location = None  # Of the feature being read
    for line in lines:
        if line.startswith("VERSION"):
            accession = line.split()[1]
            row = records[accession] = {"transcript": accession}
            feature_type = None
        elif line.startswith("     ") and line[5] != " ":  # Next feature
            feature_type, location = line.split()[:2]
        elif feature_type and line.startswith(" " * 21):
            qualifier = line.strip()
            if feature_type == "gene":
                if m := re.match(r'/gene="(.+)"', qualifier):
                    row.setdefault("gene_symbol", m.group(1))
                elif m := re.match(r'/db_xref="GeneID:(.+)"', qualifier):
                    row.setdefault("gene_id", m.group(1))
                elif m := re.match(r'/db_xref="HGNC:HGNC:(.+)"', qualifier):
                    row.setdefault("hgnc", m.group(1))
            elif feature_type == "CDS" and "protein" not in row:
                if m := re.match(r'/protein_id="(.+)"', qualifier):
                    positions = [int(p) for p in re.findall(r"\d+", location)]
                    row.update(start_codon=min(positions) - 1, stop_codon=max(positions), protein=m.group(1))
        else:
            feature_type = None  # Next section
    return records


def read_genbank_cds(filename) -> dict[str, tuple[int, int, str]]:
    """ {transcript accession: (start_codon, stop_codon, protein)} of the GenBank flat file, see
        read_genbank_records. Read a line at a time, as the file is large """
    with open_text(filename) as f:
        return {accession: (row["start_codon"], row["stop_codon"], row["protein"])
                for accession, row in read_genbank_records(f).items() if "protein" in row}


# NCBI's gene, CDS and protein of transcript versions, made by ncbi_alignments.py. Codons are 0-based half-open
# transcript positions, all but transcript can be empty
TRANSCRIPT_TABLE_COLUMNS = ["transcript", "gene_id", "gene_symbol", "hgnc", "start_codon", "stop_codon", "protein"]


def read_transcript_table(filename) -> dict[str, dict]:
    """ {transcript accession: row} of the transcript table, without the empty values """
    with open_text(filename) as f:
        return {row["transcript"]: {k: v for k, v in row.items() if v}
                for row in csv.DictReader(f, delimiter="\t")}


class GFFParser(abc.ABC):
    GTF = False  # Attributes are written 'key "value";' rather than GFF3 'key=value;'
    FEATURE_ALLOW_LIST = {}
    FEATURE_IGNORE_LIST = {"biological_region", "chromosome", "region", "scaffold", "supercontig"}

    def __init__(self, filename, genome_build, url,
                 discard_contigs_with_underscores=True, no_contig_conversion=False,
                 skip_missing_parents=False, annotation_consortium: Optional[str] = None,
                 genbank_cds: Optional[str] = None, transcript_table: Optional[str] = None):
        """ annotation_consortium: 'refseq', 'ensembl' or 'generic', detected from the file if not given
            genbank_cds: GenBank flat file of the transcripts, whose CDS gives the codons (see read_genbank_cds)
            transcript_table: TSV (see read_transcript_table) of the gene, codons and protein of transcripts that
            have only cDNA_match rows (eg NCBI's knownrefseq_alignments) """
        self.filename = filename
        self.genome_build = genome_build
        self.url = url
        self.discard_contigs_with_underscores = discard_contigs_with_underscores
        self.skip_missing_parents = skip_missing_parents
        self.no_contig_conversion = no_contig_conversion

        self.discarded_contigs = Counter()
        self.off_scaffold_alignments = Counter()  # Ensembl patch alignments not within their scaffold
        self.skipped_features_no_parents = Counter()  # if skip_missing_parents
        self.skipped_match_rows: Counter[str] = Counter()  # GFF3 match rows of a transcript not added, by reason
        self.unknown_gaps_alignments: Counter[str] = Counter()  # Discarded, by get_unknown_gaps_reason
        # {transcript accession: [[contig, exon (start, end)s]]} of those, for merge_historical
        self.rejected_alignments: dict[str, list] = defaultdict(list)

        name_ac_map = {}
        self.patch_placements = {}
        self.chromosome_scaffolds: dict[str, ChromosomeScaffold] = {}
        if not no_contig_conversion:
            self.patch_placements = get_ensembl_patch_placements(genome_build)
            self.chromosome_scaffolds = get_chromosome_scaffolds(genome_build)
            try:
                name_ac_map = get_name_ac_map(genome_build)
            except FileNotFoundError as e:
                raise FileNotFoundError(f"Your genome build '{genome_build}' doesn't have an assembly in biocommons "
                                        f"bioutils. You need this for Biocommons HGVS conversion but if you are using "
                                        f"this for another purpose, you can try adding --no-contig-conversion") from e
        self.name_ac_map = name_ac_map

        if annotation_consortium is None:
            annotation_consortium = detect_annotation_consortium(filename)
        self.consortium = get_annotation_consortium(annotation_consortium)
        transcript_cds = read_genbank_cds(genbank_cds) if genbank_cds else {}
        self.transcript_table = {}
        if transcript_table:
            for transcript_accession, row in read_transcript_table(transcript_table).items():
                if "gene_id" in row:
                    self.transcript_table[transcript_accession] = row
                    if "protein" in row:
                        transcript_cds[transcript_accession] = (int(row["start_codon"]), int(row["stop_codon"]),
                                                                row["protein"])
        self.builder = TranscriptBuilder(genome_build, url, name_ac_map, transcript_cds)

    @abc.abstractmethod
    def handle_feature(self, feature):
        pass

    def _parse(self):
        reader = GFFReader(self.filename, gtf=self.GTF, feature_types=self.FEATURE_ALLOW_LIST,
                           ignore_feature_types=self.FEATURE_IGNORE_LIST)
        for feature in reader:
            try:
                contig = feature.iv.chrom
                if placement := self.patch_placements.get(contig):
                    self._move_to_scaffold(feature, placement)
                    contig = feature.iv.chrom
                elif scaffold := self.chromosome_scaffolds.get(contig):
                    self._move_to_chromosome(feature, scaffold)
                    contig = feature.iv.chrom
                elif contig.startswith(ENSEMBL_PATCH_PREFIX) and not self.no_contig_conversion:
                    self.discarded_contigs[contig] += 1  # Patch whose scaffold placement is unknown
                    continue
                if (self.discard_contigs_with_underscores and "_" in contig
                        and not self._is_refseq_contig(self.name_ac_map.get(contig, contig))):
                    self.discarded_contigs[contig] += 1
                    continue
                self.handle_feature(feature)
            except Exception as e:
                print("Could not parse '%s': %s" % (feature.get_gff_line(), e))
                raise e

    @staticmethod
    def _move_to_scaffold(feature, placement):
        """ Converts an Ensembl patch/haplotype row (chromosome coordinates) to its RefSeq scaffold """
        start, end, strand = placement.to_scaffold(feature.iv.start, feature.iv.end, feature.iv.strand)
        feature.iv.chrom = placement.accession
        feature.iv.start = start
        feature.iv.end = end
        feature.iv.strand = strand

    @staticmethod
    def _move_to_chromosome(feature, scaffold: ChromosomeScaffold):
        """ Converts a row on a scaffold the chromosome is built from (NT_) to chromosome coordinates """
        feature.iv.chrom = scaffold.chromosome
        feature.iv.start, feature.iv.end = scaffold.to_chromosome(feature.iv.start, feature.iv.end)

    def _discard_off_scaffold_alignments(self):
        """ Ensembl patch alignments that go past the end of the scaffold they are placed on (the rest of
            the chromosome-like sequence) can't be put on the scaffold """
        placements = {p.accession: p for p in self.patch_placements.values()}
        for transcript_accession, alignments in list(self.builder.alignments.items()):
            for key, alignment in list(alignments.items()):
                placement = placements.get(alignment.contig)
                if placement and not placement.contains(alignment.start, alignment.end):
                    self.off_scaffold_alignments[alignment.contig] += 1
                    self.builder.discard_alignment(transcript_accession, key)

    def _discard_unknown_gaps_alignments(self):
        """ Alignments whose exons would number the transcript wrongly, so another source or splign places it """
        for transcript_accession, alignments in list(self.builder.alignments.items()):
            for key, alignment in list(alignments.items()):
                if reason := self.consortium.get_unknown_gaps_reason(alignment):
                    logging.info("%s %s:%d-%d discarded: %s", transcript_accession, alignment.contig,
                                 alignment.start, alignment.end, reason)
                    self.unknown_gaps_alignments[reason] += 1
                    self.rejected_alignments[transcript_accession].append([alignment.contig, sorted(alignment.exons)])
                    self.builder.discard_alignment(transcript_accession, key)

    @staticmethod
    def _is_refseq_contig(contig) -> bool:
        """ RefSeq chromosome, alt locus and patch accessions (NC_, NT_, NW_) are kept. Contig names with an
            underscore that don't convert to one (eg a contig of another assembly) are discarded """
        return contig.startswith(("NC_", "NT_", "NW_"))

    def _finish_parse(self):
        """ Called once every row has been read """

    def get_genes_and_transcripts(self):
        self._parse()
        self._finish_parse()
        self._discard_off_scaffold_alignments()
        self._discard_unknown_gaps_alignments()
        genes, transcripts = self.builder.finish()

        if self.discarded_contigs:
            print("Discarded contigs: %s" % self.discarded_contigs)

        if self.off_scaffold_alignments:
            print("Discarded alignments off the end of their patch scaffold: %s" % self.off_scaffold_alignments)

        if self.skipped_features_no_parents:
            print("Skipped features w/o parents: %s" % self.skipped_features_no_parents)

        if self.skipped_match_rows:
            print("Skipped match rows: %s" % self.skipped_match_rows)

        if self.unknown_gaps_alignments:
            print("Discarded alignments with transcript gaps no row places: %s" % self.unknown_gaps_alignments)

        return genes, transcripts

    @staticmethod
    def _get_transcript_accession(feature, version_key) -> Optional[str]:
        transcript_accession = None
        if transcript_id := feature.attr.get("transcript_id"):
            if transcript_version := feature.attr.get(version_key):
                transcript_accession = f"{transcript_id}.{transcript_version}"
            else:
                # print(f"warning: Couldn't get out {version_key} from {feature.type=} {feature.attr=}")
                transcript_accession = transcript_id
        return transcript_accession

    @staticmethod
    def _get_gene_accession(feature, gene_row: bool) -> Optional[str]:
        """ This can sometimes fail, in which case RefSeq will use dbxRef """
        gene_accession = None
        if gene_id := feature.attr.get("gene_id"):
            # GFF3 gene rows (gene, ncRNA_gene, pseudogene etc) put it in 'version',
            # GTF gene rows (and everything else) in 'gene_version'
            gene_version = feature.attr.get("gene_version")
            if gene_row:
                gene_version = feature.attr.get("version") or gene_version

            if gene_version:
                gene_accession = f"{gene_id}.{gene_version}"
            else:
                gene_accession = gene_id
        return gene_accession

    def _add_transcript_data(self, alignment, feature):
        """ An exon/CDS/codon/cDNA_match row of a transcript """
        self.builder.add_feature(alignment, feature)
        self.consortium.add_feature_annotations(alignment, feature, self.builder)

    def _handle_protein_version(self, transcript_accession, feature):
        if protein_accession := self.consortium.get_protein_accession(feature):
            self.builder.set_protein(transcript_accession, protein_accession)


class GTFParser(GFFParser):
    """ GTF (GFF2) - used by Ensembl, @see https://gmod.org/wiki/GFF2

        GFF2 only has 2 levels of feature hierarchy, so we have to build or 3 levels of gene/transcript/exons ourselves

        Ensembl GFF3s only include the protein version from release 114, so the GTF is used for Ensembl

    """
    GTF = True
    GTF_TRANSCRIPTS_DATA = CODING_FEATURES | {"exon"}
    FEATURE_ALLOW_LIST = GTF_TRANSCRIPTS_DATA | {"gene", "transcript", "Selenocysteine"}

    def handle_feature(self, feature):
        gene_accession = self._get_gene_accession(feature, gene_row=feature.type == "gene")
        if gene_accession is None:
            raise ValueError(f"GTF row has no gene_id: {feature.get_gff_line()}")
        gene_data = self.builder.get_or_create_gene(feature, gene_accession)

        if transcript_accession := self._get_transcript_accession(feature, version_key="transcript_version"):
            transcript = self.builder.transcripts.get(transcript_accession)
            if transcript is None:
                transcript = self.builder.create_transcript(feature, transcript_accession, gene_data)
            # A GTF transcript has one alignment per contig (eg Ensembl GRCh37 repeats PAR transcripts on Y)
            alignment = self.builder.get_alignment(transcript_accession, feature.iv.chrom, feature)

            if feature.type in self.GTF_TRANSCRIPTS_DATA:
                self._add_transcript_data(alignment, feature)
                if transcript_support_level := self.consortium.get_transcript_support_level(feature):
                    transcript["transcript_support_level"] = transcript_support_level
                if ccds := self.consortium.get_ccds(feature):
                    transcript["ccds"] = ccds
            else:
                self.consortium.handle_transcript_feature(alignment, feature, self.builder)

            # Ensembl GTFs use gene_biotype/transcript_biotype, GENCODE/UCSC use gene_type/transcript_type
            if gene_biotype := feature.attr.get("gene_biotype") or feature.attr.get("gene_type"):
                gene_data["biotype"].add(gene_biotype)
            if transcript_biotype := feature.attr.get("transcript_biotype") or feature.attr.get("transcript_type"):
                transcript["biotype"].add(transcript_biotype)

            if feature.source:
                gene_data["source"].add(feature.source)
                transcript["source"].add(feature.source)

            self._handle_protein_version(transcript_accession, feature)
            self.builder.add_tags(transcript, feature)


class GFF3Parser(GFFParser):
    """ GFF3 - @see https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
        Used by RefSeq and later Ensembl (82 onwards)

        GFF3 support arbitrary hierarchy

    """

    GFF3_GENES = {"gene", "pseudogene", "ncRNA_gene"}
    GFF3_TRANSCRIPTS_DATA = {"exon", "CDS", "cDNA_match", "five_prime_UTR", "three_prime_UTR"}

    def __init__(self, *args, **kwargs):
        super(GFF3Parser, self).__init__(*args, **kwargs)
        self.gene_accession_by_feature_id = {}
        self.transcript_accession_by_feature_id = {}
        self.transcript_match_rows: list[Feature] = []

    def handle_feature(self, feature):
        parent_id = feature.attr.get("Parent")
        # Genes never have parents
        # RefSeq genes are always one of GFF3_GENES, Ensembl has lots of different types (lincRNA_gene etc)
        # Ensembl treats pseudogene as a transcript (has parent)
        if parent_id is None and (feature.type in self.GFF3_GENES or "gene_id" in feature.attr):
            self._handle_gene(feature)
            return

        if feature.type == "match":
            if self._is_transcript_match(feature):
                self.transcript_match_rows.append(feature)  # Added once every alignment is known
            return

        if feature.type in self.GFF3_TRANSCRIPTS_DATA:
            if transcript_accession := self._get_transcript_data_accession(feature, parent_id):
                self._handle_transcript_data(transcript_accession, feature, parent_id)
                return

        # Transcript rows (mRNA, lnc_RNA etc), and data rows whose parent is not a transcript (RefSeq
        # mitochondrial CDS rows have the gene as their parent)
        self._handle_transcript_row(feature, parent_id)

    @staticmethod
    def _is_transcript_match(feature) -> bool:
        """ A match row of NCBI's alignment of a transcript (rather than eg a RefSeqGene, NG_) """
        target = feature.attr.get("Target")
        return target is not None and target.startswith(("NM_", "NR_", "XM_", "XR_"))

    def _finish_parse(self):
        self._add_transcript_match_rows()

    def _add_transcript_match_rows(self):
        """ Old RefSeq GFFs (GRCh37 p5 to 105, GRCh38 106 to 108) have NCBI's alignment of some transcripts, with
            their transcript coordinates and gaps, in match rows rather than cDNA_match rows (#337). They aren't
            linked to the transcript's rows, so each is added to the alignment it overlaps, unless that has
            cDNA_match rows. One with no overlapping alignment is skipped, so match rows don't add alignments """
        for feature in self.transcript_match_rows:
            transcript_accession = feature.attr["Target"].split()[0]
            if transcript_accession not in self.builder.transcripts:
                self.skipped_match_rows["transcript_not_annotated"] += 1
            elif (alignment := self.builder.find_overlapping_alignment(transcript_accession, feature)) is None:
                self.skipped_match_rows["no_overlapping_alignment"] += 1
            elif alignment.cdna_matches:
                self.skipped_match_rows["has_cdna_match"] += 1
            else:
                self.builder.add_feature(alignment, feature)

    def _handle_gene(self, feature):
        gene_accession = self._get_gene_accession(feature, gene_row=True)
        if not gene_accession:
            gene_accession = self.consortium.get_gene_accession_fallback(feature)
            if not gene_accession:
                raise ValueError("Could not obtain 'gene_id', even using 'Dbxref[GeneID]'")

        # Gene can have multiple loci, thus entries in GFF, keep original so all transcripts are added
        gene_data = self.builder.get_or_create_gene(feature, gene_accession)

        if hgnc := self.consortium.get_hgnc(feature, gene_data):
            gene_data["hgnc"] = hgnc

        if feature.source:
            gene_data["source"].add(feature.source)

        self.gene_accession_by_feature_id[feature.attr["ID"]] = gene_accession

    def _get_transcript_data_accession(self, feature, parent_id) -> Optional[str]:
        """ The transcript an exon/CDS/UTR/cDNA_match row belongs to, None if its parent is not a transcript """
        if feature.type == 'cDNA_match':
            target = feature.attr["Target"]
            return target.split()[0]
        if parent_id is None:
            # Some exons etc may be for miRNAs that have no transcript ID, so skip those (won't have parent)
            logging.warning("Transcript data has no parent: %s" % feature.get_gff_line())
            return None
        return self.transcript_accession_by_feature_id.get(parent_id)

    def _handle_transcript_data(self, transcript_accession, feature, parent_id):
        """ An exon/CDS/UTR/cDNA_match row of a transcript, part of the alignment of its parent transcript row """
        transcript = self.builder.transcripts.get(transcript_accession)
        if not transcript and feature.type == "cDNA_match" and transcript_accession in self.transcript_table:
            transcript = self._create_transcript_from_table(transcript_accession, feature)
        if not transcript:
            # cDNA_match rows name their transcript in Target, which can be absent from the annotation
            msg = f"Couldn't find transcript data for accession '{transcript_accession}'"
            if self.skip_missing_parents:
                logging.warning(msg)
                self.skipped_features_no_parents[feature.type] += 1
                return
            raise ValueError(msg)
        self._handle_protein_version(transcript_accession, feature)
        if feature.type == 'cDNA_match':
            alignment = self.builder.get_overlapping_alignment(transcript_accession, feature)
        else:
            alignment = self.builder.get_alignment(transcript_accession, parent_id, feature)
        self._gff_handle_transcript_data(alignment, transcript, feature)

    def _create_transcript_from_table(self, transcript_accession, feature):
        """ A transcript with only cDNA_match rows, its gene from the transcript table """
        row = self.transcript_table[transcript_accession]
        gene_data = self.builder.get_or_create_gene(feature, row["gene_id"])
        gene_data[GENE_SYMBOL] = row.get("gene_symbol")
        if hgnc := row.get("hgnc"):
            gene_data["hgnc"] = hgnc
        transcript = self.builder.create_transcript(feature, transcript_accession, gene_data)
        if feature.source:
            transcript["source"].add(feature.source)
        return transcript

    def _handle_transcript_row(self, feature, parent_id):
        """ A row that creates a transcript. There are so many different transcript ontology terms that this
            takes everything that has a transcript_id and is a child of a gene (ie skips miRNA etc that are
            children of a primary_transcript), plus the RefSeq mitochondrial rows that stand in for one """
        transcript_and_parent = self._get_transcript_accession_and_parent(feature)
        if transcript_and_parent is None:
            return
        transcript_accession, replaced_parent_id = transcript_and_parent
        if replaced_parent_id:
            parent_id = replaced_parent_id
        gene_accession = self.gene_accession_by_feature_id.get(parent_id)
        if not gene_accession:
            if self.skip_missing_parents:
                self.skipped_features_no_parents[feature.type] += 1
                return
            raise ValueError(f"Don't know how to handle feature type {feature.type} "
                             f"(couldn't find parent gene {parent_id})")
        gene_data = self.builder.genes[gene_accession]
        alignment = self._handle_transcript(gene_data, transcript_accession, feature)
        transcript = self.builder.transcripts[transcript_accession]

        if feature.type == 'CDS':
            # A RefSeq mitochondrial CDS whose parent is the gene: the row is the fake transcript's coding data
            self._gff_handle_transcript_data(alignment, transcript, feature)
        else:
            if feature.type not in EXCLUDE_BIOTYPES:
                transcript["biotype"].add(feature.type)
            # Ensembl GFF3 transcript rows also carry the transcript biotype (RefSeq's don't)
            if transcript_biotype := feature.attr.get("biotype"):
                transcript["biotype"].add(transcript_biotype)

        if feature.source:
            transcript["source"].add(feature.source)

    def _get_transcript_accession_and_parent(self, feature) -> Optional[tuple[str, Optional[str]]]:
        if transcript_accession := self._get_transcript_accession(feature, version_key="version"):
            return transcript_accession, None
        # eg RefSeq mitochondrial CDS, which have no transcript
        return self.consortium.get_fake_transcript_accession_and_parent(feature, self.builder)

    def _handle_transcript(self, gene_data, transcript_accession, feature):
        """ A transcript can have several rows (PAR, alt loci, or twice on one contig), each with its own ID,
            which is the key of its alignment. The transcript fields are taken from the first """
        if transcript_accession not in self.builder.transcripts:
            transcript_data = self.builder.create_transcript(feature, transcript_accession, gene_data)

            if feature.attr.get("partial"):
                transcript_data["partial"] = 1
            if description := self.consortium.get_transcript_description(feature):
                transcript_data["description"] = description

            self.builder.add_tags(transcript_data, feature)
        feature_id = feature.attr["ID"]
        alignment = self.builder.get_alignment(transcript_accession, feature_id, feature)
        self.consortium.add_transcript_annotations(alignment, feature, self.builder)
        self.transcript_accession_by_feature_id[feature_id] = transcript_accession
        return alignment

    def _gff_handle_transcript_data(self, alignment, transcript, feature):
        """ Exon/CDS/UTR/cDNA_match coordinates and annotations, for a transcript on any kind of parent row """
        self._add_transcript_data(alignment, feature)
        if ccds := self.consortium.get_ccds(feature):
            transcript["ccds"] = ccds
