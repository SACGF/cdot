""" Collects the genes, transcripts and their exon/CDS rows from a GTF/GFF3 (whatever the format or
    consortium) and turns them into cdot transcript dicts: exon arrays in genomic order, start/stop
    codon transcript positions, translation exceptions, and the per genome build layout.

    Issue #101 """
import logging
import operator
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Optional

from generate_transcript_data.transcript_coordinates import create_perfect_exons, create_cdna_exons, \
    get_transcript_range_start, get_transcript_range_end

CONTIG = "contig"
STRAND = "strand"
# Transcript and gene records store the gene symbol under different keys
TRANSCRIPT_GENE_SYMBOL = "gene_name"  # models.Transcript.gene_name
GENE_SYMBOL = "gene_symbol"  # models.Gene.gene_symbol
CODING_FEATURES = {"CDS", "start_codon", "stop_codon"}  # Use these to work out cds_start/cds_end

# These are fields that differ per transcript/genome build, anything NOT in here should be a property of
# the transcript across all builds
GENOME_BUILD_FIELDS = ["cds_start", "cds_end", "start", "stop", "strand", "contig", "exons", "other_chroms",
                       "alt_alignments", "source", "tag", "note", "ccds", "transcript_support_level", "genome_mismatch", "warnings"]


@dataclass
class AlignmentFeatures:
    """ The rows collected for one alignment of a transcript to the genome, turned into cdot fields in
        TranscriptBuilder.finish(). A transcript can align to several contigs (PAR, alt loci, patches) or
        twice to one. Genomic coordinates are 0-based half-open, as GFFReader reads them. Kept apart from the
        transcript dict as none of this is written out as is """
    contig: str
    strand: str
    start: int  # Span of the rows so far
    end: int
    source: Optional[str] = None  # GFF source column of its first row, eg RefSeq 'BestRefSeq', 'Curated Genomic'
    exons: list[tuple[int, int]] = field(default_factory=list)  # (start, end)
    cdna_matches: list[tuple] = field(default_factory=list)  # (start, end, cdna_start, cdna_end, gap)
    match_rows: list[tuple] = field(default_factory=list)  # As cdna_matches, from old RefSeq GFF match rows
    coding_starts: list[int] = field(default_factory=list)  # Of the CDS/start_codon/stop_codon rows
    coding_ends: list[int] = field(default_factory=list)
    transl_except: list[tuple[int, int, str]] = field(default_factory=list)  # (start, end, amino_acid)
    transl_table: Optional[int] = None
    ribosomal_slippage_cds: list[tuple[int, int]] = field(default_factory=list)  # (start, end)
    translation_exceptions: list[str] = field(default_factory=list)
    genome_mismatch_exceptions: list[str] = field(default_factory=list)
    transcript_mismatch: bool = False  # An exon row has the genome mismatch exception, not only the CDS rows
    genome_mismatch: dict = field(default_factory=dict)  # Extra genome_mismatch keys, eg note counts
    note: Optional[str] = None


class TranscriptBuilder:
    def __init__(self, genome_build, url, name_ac_map, transcript_cds=None):
        """ transcript_cds: {transcript accession: (start_codon, stop_codon, protein)} to use instead of the
            codons worked out from the CDS rows, see read_genbank_cds """
        self.genome_build = genome_build
        self.url = url
        self.name_ac_map = name_ac_map
        self.transcript_cds = transcript_cds or {}
        self.genes = {}
        self.transcripts = {}
        self.transcript_proteins = {}
        self.fake_transcripts = set()  # No sequence record behind these, eg RefSeq mitochondrial genes
        self.alignments = defaultdict(dict)  # transcript accession -> {alignment key: AlignmentFeatures}

    # Genes / transcripts

    def get_or_create_gene(self, feature, gene_accession):
        gene_data = self.genes.get(gene_accession)
        if gene_data is None:
            gene_name = feature.attr.get("gene_name") or feature.attr.get("Name")
            description = feature.attr.get("description")

            biotype_set = set()
            biotype = feature.attr.get("gene_biotype") or feature.attr.get("biotype")
            if biotype:
                biotype_set.add(biotype)

            source_set = set()
            if feature.source:
                source_set.add(feature.source)

            gene_data = {
                GENE_SYMBOL: gene_name,
                "biotype": biotype_set,
                "source": source_set,
                "id": gene_accession,
                "description": description
            }
            self.genes[gene_accession] = gene_data
        return gene_data

    def create_transcript(self, feature, transcript_accession, gene_data):
        transcript_data = {
            "id": transcript_accession,
            TRANSCRIPT_GENE_SYMBOL: gene_data.get(GENE_SYMBOL),
            "gene_version": gene_data.get("id"),
            "exons": [],
            "biotype": set(),
            "source": set(),
        }
        if hgnc := gene_data.get("hgnc"):
            transcript_data["hgnc"] = hgnc
        self.transcripts[transcript_accession] = transcript_data
        return transcript_data

    def get_alignment(self, transcript_accession, key, feature) -> AlignmentFeatures:
        """ The alignment of the transcript that feature is part of, which the parser names by key
            (eg the contig, or the ID of the GFF3 transcript row), created if it is the first row of it """
        alignment = self.alignments[transcript_accession].get(key)
        if alignment is None:
            alignment = AlignmentFeatures(feature.iv.chrom, feature.iv.strand, feature.iv.start, feature.iv.end,
                                          feature.source)
            self.alignments[transcript_accession][key] = alignment
        else:
            alignment.start = min(alignment.start, feature.iv.start)
            alignment.end = max(alignment.end, feature.iv.end)
        return alignment

    def find_overlapping_alignment(self, transcript_accession, feature) -> Optional[AlignmentFeatures]:
        """ The alignment of the transcript on the same contig that overlaps the row, None if there isn't one """
        for alignment in self.alignments[transcript_accession].values():
            if alignment.contig == feature.iv.chrom and alignment.start < feature.iv.end \
                    and feature.iv.start < alignment.end:
                return alignment
        return None

    def get_overlapping_alignment(self, transcript_accession, feature) -> AlignmentFeatures:
        """ For rows that don't name their alignment (RefSeq cDNA_match, which only names the transcript):
            the alignment on the same contig that overlaps the row, else a new one """
        if alignment := self.find_overlapping_alignment(transcript_accession, feature):
            return alignment
        return self.get_alignment(transcript_accession, (feature.iv.chrom, feature.attr.get("ID")), feature)

    def discard_alignment(self, transcript_accession, key):
        """ Removes an alignment, and the transcript if it has no others """
        alignments = self.alignments[transcript_accession]
        del alignments[key]
        if not alignments:
            del self.alignments[transcript_accession]
            del self.transcripts[transcript_accession]
            self.transcript_proteins.pop(transcript_accession, None)
            self.fake_transcripts.discard(transcript_accession)

    def set_protein(self, transcript_accession, protein_accession):
        self.transcript_proteins[transcript_accession] = protein_accession

    def set_fake(self, transcript_accession):
        """ A transcript cdot made up because the annotation has none (RefSeq mitochondrial genes). It has
            coordinates but no transcript sequence record, so consumers mustn't write HGVS against it """
        self.fake_transcripts.add(transcript_accession)

    def add_tags(self, transcript_data, feature):
        # Ideally we only want to get this once per transcript
        # So we want to pick something like mRNA or transcript not CDS or exon
        if feature.type in ('mRNA', 'transcript'):
            # GTFs repeat the 'tag' attribute
            if tag_list := [value for key, value in feature.attr_tuples if key == "tag"]:
                transcript_data["tag"] = ",".join(tag_list)

    # Exon / CDS rows

    @staticmethod
    def add_feature(features: AlignmentFeatures, feature):
        """ An exon/CDS/codon/cDNA_match/match row """
        if feature.type in ("cDNA_match", "match"):
            target = feature.attr.get("Target")  # Target=NM_001304717.2 1 1110 +
            _accession, cdna_start, cdna_end, target_strand = target.split()
            if target_strand != "+":
                raise ValueError(f"{feature.type} with Target on the - strand isn't supported: {target}")
            gap = feature.attr.get("Gap")
            # Transcript coordinates are 1-based
            cdna_match = (feature.iv.start, feature.iv.end, int(cdna_start), int(cdna_end), gap)
            if feature.type == "cDNA_match":
                features.cdna_matches.append(cdna_match)
            else:
                features.match_rows.append(cdna_match)
        elif feature.type == "exon":
            features.exons.append((feature.iv.start, feature.iv.end))

        if feature.type in CODING_FEATURES:
            features.coding_starts.append(feature.iv.start)
            features.coding_ends.append(feature.iv.end)

        if note := feature.attr.get("Note"):
            features.note = note

    def add_exon_coordinates(self, transcript_accession, feature):
        """ Use a row's coordinates as an exon, without the row itself being one. The row is its own
            alignment, keyed by its ID as a GFF3 transcript row is """
        alignment = self.get_alignment(transcript_accession, feature.attr.get("ID"), feature)
        alignment.exons.append((feature.iv.start, feature.iv.end))

    # Translation annotations, converted to codon numbers in finish() once the exons and CDS are known.
    # Only those of the primary alignment are written out

    @staticmethod
    def add_transl_except(alignment: AlignmentFeatures, start, end, amino_acid):
        """ A codon that codes for amino_acid rather than what the translation table says """
        alignment.transl_except.append((start, end, amino_acid))

    @staticmethod
    def set_transl_table(alignment: AlignmentFeatures, transl_table: int):
        alignment.transl_table = transl_table

    @staticmethod
    def add_ribosomal_slippage_cds(alignment: AlignmentFeatures, feature):
        """ A CDS row marked as having a ribosomal frameshift """
        alignment.ribosomal_slippage_cds.append((feature.iv.start, feature.iv.end))

    @staticmethod
    def add_translation_exception(alignment: AlignmentFeatures, exception):
        alignment.translation_exceptions.append(exception)

    @staticmethod
    def add_genome_mismatch_exception(alignment: AlignmentFeatures, exception):
        alignment.genome_mismatch_exceptions.append(exception)

    @staticmethod
    def set_genome_mismatch(alignment: AlignmentFeatures, key, value):
        """ Stored in the transcript's genome_mismatch, eg 'transcript': {'substitutions': 1} """
        alignment.genome_mismatch[key] = value

    # Finishing

    def finish(self):
        """ Returns (genes, transcripts) in cdot layout """
        self._build_transcripts()

        for gene_data in self.genes.values():
            # TODO: Can turn this back on if we want - just removing for diff
            gene_data.pop("id", None)
            gene_data["url"] = self.url

        # At the moment the transcript dict is flat - need to move it into "genome_builds" dict
        for transcript_accession, transcript_data in self.transcripts.items():
            if protein := self.transcript_proteins.get(transcript_accession):
                transcript_data["protein"] = protein
            if transcript_accession in self.fake_transcripts:
                transcript_data["fake"] = True

            genome_build_coordinates = {
                "url": self.url,
            }
            for field_name in GENOME_BUILD_FIELDS:
                value = transcript_data.pop(field_name, None)
                if value is not None:
                    genome_build_coordinates[field_name] = value

            transcript_data["genome_builds"] = {self.genome_build: genome_build_coordinates}

        return self.genes, self.transcripts

    def _build_transcripts(self):
        for transcript_accession, transcript_data in self.transcripts.items():
            alignments = list(self.alignments[transcript_accession].values())
            for alignment in alignments:
                # Make sure contig uses accession not chromosome names
                alignment.contig = self.name_ac_map.get(alignment.contig, alignment.contig)
            # The primary alignment is the one on a chromosome (chrX for PAR), the rest go in alt_alignments
            alignments.sort(key=lambda a: (not a.contig.startswith("NC_"), a.contig, a.start))
            primary = alignments[0]

            transcript_data[CONTIG] = primary.contig
            transcript_data[STRAND] = primary.strand
            if primary.note:
                transcript_data["note"] = primary.note
            alt_alignments = defaultdict(list)
            codon_positions = defaultdict(list)
            codon_errors = {}
            for alignment in alignments:  # Primary first, then alt_alignments in genomic order
                if alignment is primary:
                    data = transcript_data
                else:
                    data = {STRAND: alignment.strand}
                    alt_alignments[alignment.contig].append(data)
                exons_stranded_order = self._build_alignment(alignment, data)
                if alignment is not primary and (genome_mismatch := self._get_genome_mismatch(alignment)):
                    data["genome_mismatch"] = genome_mismatch
                if alignment is primary:
                    primary_exons_stranded_order = exons_stranded_order
                if "cds_start" in data:
                    # The transcript positions where the CDS range starts and ends
                    for codon, get_position in (("start_codon", get_transcript_range_start),
                                                ("stop_codon", get_transcript_range_end)):
                        try:
                            codon_positions[codon].append(get_position(alignment.strand == '+', exons_stranded_order,
                                                                       data["cds_start"], data["cds_end"]))
                        except ValueError as e:
                            codon_errors[codon] = e

            if cds := self.transcript_cds.get(transcript_accession):
                transcript_data["start_codon"], transcript_data["stop_codon"], protein = cds
                self.transcript_proteins.setdefault(transcript_accession, protein)
            elif "cds_start" in transcript_data:
                # A partial alignment (eg CAPN8 NM_001143962.1, split over 2 loci) has its CDS end at the edge of
                # the alignment rather than at the codon, so take the outermost position of any alignment
                for codon, outermost in (("start_codon", min), ("stop_codon", max)):
                    if positions := codon_positions[codon]:
                        transcript_data[codon] = outermost(positions)
                    else:
                        logging.warning("Couldn't set %s transcript position: %s", codon, codon_errors[codon])
                        self._add_warning(transcript_data, "codons_unplaced", codon)

            self._add_translation(transcript_accession, transcript_data, primary, primary.strand == '+',
                                  primary_exons_stranded_order)

            if alt_alignments:
                transcript_data["alt_alignments"] = dict(alt_alignments)
                if other_chroms := set(alt_alignments) - {primary.contig}:
                    transcript_data["other_chroms"] = other_chroms

            if "cds_start" in transcript_data or "start_codon" in transcript_data:
                biotype = "mRNA"
            else:
                biotype = "ncRNA"
            transcript_data["biotype"].add(biotype)

            if gene_accession := transcript_data.get("gene_version"):
                gene_data = self.genes[gene_accession]
                gene_data["biotype"].update(transcript_data["biotype"])

    @staticmethod
    def _build_alignment(alignment: AlignmentFeatures, data) -> list:
        """ Sets exons (genomic order), start/stop and cds_start/cds_end in data, returns the exons in stranded order """
        # For RefSeq, we need to deal with alignment gaps, so easiest is to convert exons w/o gaps
        # into cDNA match objects, so the same objects/algorithm can be used
        forward_strand = alignment.strand == '+'
        if cdna_matches := alignment.cdna_matches or alignment.match_rows:
            cdna_matches_stranded_order = sorted(cdna_matches, key=operator.itemgetter(0))
            if not forward_strand:
                cdna_matches_stranded_order.reverse()
            # Need to add exon ID
            exons_stranded_order = create_cdna_exons(cdna_matches_stranded_order)
        else:
            raw_exon_stranded_order = sorted(alignment.exons, key=operator.itemgetter(0))
            if not forward_strand:
                raw_exon_stranded_order.reverse()
            exons_stranded_order = create_perfect_exons(raw_exon_stranded_order)

        if alignment.coding_starts:
            data["cds_start"] = min(alignment.coding_starts)
            data["cds_end"] = max(alignment.coding_ends)

        data["exons"] = exons_stranded_order if forward_strand else exons_stranded_order[::-1]
        data["start"] = data["exons"][0][0]
        data["stop"] = data["exons"][-1][1]
        return exons_stranded_order

    @staticmethod
    def _add_warning(transcript_data, warning, value=None):
        """ Problems converting this transcript (stored per genome build), keyed by warning type.
            Warnings with a value are a sorted list of them, otherwise True """
        warnings = transcript_data.setdefault("warnings", {})
        if value is None:
            warnings[warning] = True
        else:
            warnings[warning] = sorted(set(warnings.get(warning, [])) | {value})

    @staticmethod
    def _is_transcript_transl_except(amino_acid, codon):
        """ Sec, stops (TERM, eg completed by the poly(A) tail), 'Other' (eg stop codon readthrough) and
            non-AUG starts are properties of the transcript. The rest are RefSeq correcting a codon where this
            genome differs from the transcript, which depends on the genome build """
        return amino_acid in {"Sec", "TERM", "Other"} or codon == 1

    def _add_translation(self, transcript_accession, transcript_data, features: AlignmentFeatures, forward_strand,
                         exons_stranded_order):
        translation = {}
        genome_mismatch = {}
        if features.transl_table is not None:
            translation["transl_table"] = features.transl_table

        has_codons = "start_codon" in transcript_data and "stop_codon" in transcript_data
        if transl_except := features.transl_except:
            if has_codons:
                codons, unplaced = self._get_transl_except_codons(transcript_accession, transcript_data,
                                                                  forward_strand, exons_stranded_order,
                                                                  transl_except)
                for amino_acid, codon_numbers in codons.items():
                    for codon in codon_numbers:
                        if self._is_transcript_transl_except(amino_acid, codon):
                            d = translation
                        else:
                            d = genome_mismatch
                        d.setdefault("transl_except", {}).setdefault(amino_acid, []).append(codon)
            else:
                unplaced = {amino_acid for _, _, amino_acid in transl_except}
            # Consumers can't tell a missing transl_except from none, so record it
            for amino_acid in unplaced:
                self._add_warning(transcript_data, "transl_except_unplaced", amino_acid)

        if slippage_cds := features.ribosomal_slippage_cds:
            unplaced = True
            if has_codons:
                slippage, unplaced = self._get_ribosomal_slippage(transcript_accession, transcript_data,
                                                                  forward_strand, exons_stranded_order,
                                                                  slippage_cds)
                if slippage:
                    translation["ribosomal_slippage"] = slippage
            if unplaced:
                self._add_warning(transcript_data, "ribosomal_slippage_unplaced")

        if features.translation_exceptions:
            translation["exceptions"] = sorted(set(features.translation_exceptions))
        genome_mismatch.update(self._get_genome_mismatch(features))

        if translation:
            transcript_data["translation"] = translation
        if genome_mismatch:
            transcript_data["genome_mismatch"] = genome_mismatch

    @staticmethod
    def _get_genome_mismatch(features: AlignmentFeatures) -> dict:
        """ The alignment's genome_mismatch, besides transl_except """
        genome_mismatch = {}
        if features.genome_mismatch_exceptions:
            genome_mismatch["exceptions"] = sorted(set(features.genome_mismatch_exceptions))
        genome_mismatch.update(features.genome_mismatch)
        return genome_mismatch

    @staticmethod
    def _get_transl_except_codons(transcript_accession, transcript_data, forward_strand, exons_stranded_order,
                                  transl_except):
        """ Returns ({amino_acid: [codon numbers]}, {unplaced amino acids}), the codon numbers 1-based
            within the CDS (ie the amino acid positions in the protein) """
        codons_by_amino_acid = defaultdict(set)
        cds_length = transcript_data["stop_codon"] - transcript_data["start_codon"]
        not_codon_starts = []  # (amino_acid, cds_position or None, start, end)
        for start, end, amino_acid in transl_except:
            try:
                transcript_position = get_transcript_range_start(forward_strand, exons_stranded_order, start, end)
            except ValueError as e:
                logging.warning("%s: couldn't place transl_except %s at %d-%d: %s",
                                transcript_accession, amino_acid, start + 1, end, e)
                not_codon_starts.append((amino_acid, None, start, end))
                continue
            cds_position = transcript_position - transcript_data["start_codon"]
            if 0 <= cds_position < cds_length and cds_position % 3 == 0:
                codons_by_amino_acid[amino_acid].add(cds_position // 3 + 1)
            else:
                not_codon_starts.append((amino_acid, cds_position, start, end))

        unplaced = set()
        for amino_acid, cds_position, start, end in not_codon_starts:
            if cds_position is not None:
                if 0 <= cds_position < cds_length and cds_position // 3 + 1 in codons_by_amino_acid[amino_acid]:
                    continue  # Rest of a codon split across exons (Ensembl writes a row per exon)
                logging.warning("%s: transl_except %s at %d-%d is not a codon of the CDS",
                                transcript_accession, amino_acid, start + 1, end)
            unplaced.add(amino_acid)
        codons = {amino_acid: sorted(codons) for amino_acid, codons in codons_by_amino_acid.items() if codons}
        return codons, unplaced

    @staticmethod
    def _get_ribosomal_slippage(transcript_accession, transcript_data, forward_strand, exons_stranded_order,
                                slippage_cds):
        """ RefSeq marks a ribosomal frameshift with 'exception=ribosomal slippage' on the CDS rows, and
            splits the CDS there: rows overlapping by 1 base is a -1 frameshift (that base is read twice),
            a 1 base gap between rows is a +1 frameshift (that base is skipped).
            Returns ([{"cds_position": 1-based position in the CDS (as c. numbering), "shift": -1 or 1}],
                     any_unplaced) """
        slippage = []
        unplaced = False
        slippage_cds = sorted(set(slippage_cds))
        for (_, prev_end), (next_start, _) in zip(slippage_cds, slippage_cds[1:]):
            if next_start == prev_end - 1:
                shift, base = -1, prev_end - 1
            elif next_start == prev_end + 1:
                shift, base = 1, prev_end
            else:
                continue  # an intron
            try:
                transcript_position = get_transcript_range_start(forward_strand, exons_stranded_order, base, base + 1)
            except ValueError as e:
                logging.warning("%s: couldn't place ribosomal slippage at %d: %s", transcript_accession, base + 1, e)
                unplaced = True
                continue
            cds_position = transcript_position - transcript_data["start_codon"] + 1
            slippage.append({"cds_position": cds_position, "shift": shift})
        if not slippage:
            unplaced = True
            logging.warning("%s: CDS has a ribosomal slippage exception, but couldn't find where",
                            transcript_accession)
        return sorted(slippage, key=lambda s: s["cds_position"]), unplaced
