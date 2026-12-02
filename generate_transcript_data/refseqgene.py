""" RefSeqGene (NG_) and LRG data, added to a merged RefSeq file (issue #259)

    LRG_RefSeqGene (https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/RefSeqGene/) gives each LRG's RefSeqGene
    and the RefSeq transcript/protein of each LRG transcript (LRG_1t1 = NM_000088.3). The refseqgene
    alignments GFF3 places each NG_ on the build's contigs. A transcript inside a placement gets its
    alignment on the NG_ in alt_alignments, worked out from its primary alignment """
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import chain
from typing import NamedTuple, Optional

from intervaltree import IntervalTree

from cdot.models import get_span
from generate_transcript_data.file_utils import open_text


def read_lrg_refseqgene(filename) -> tuple[dict, dict]:
    """ ({transcript accession: {"lrg": "LRG_1t1", "lrg_protein": "LRG_1p1"}}, {NG_ accession: LRG}).
        Rows with a 't' are the LRG's own transcripts, and their RSG is the LRG's own NG_ (an LRG's other
        rows can list other NG_s of the gene). A transcript can have a row with and without the 'p' """
    transcript_lrg = defaultdict(dict)
    refseqgene_lrg = {}
    with open_text(filename) as f:
        header = f.readline().lstrip("#").rstrip("\n").split("\t")
        for line in f:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            lrg = row["LRG"]
            if not (lrg and row["t"]):
                continue
            refseqgene_lrg[row["RSG"]] = lrg
            lrg_names = transcript_lrg[row["RNA"]]
            lrg_names["lrg"] = lrg + row["t"]
            if row["p"]:
                lrg_names["lrg_protein"] = lrg + row["p"]
    return dict(transcript_lrg), refseqgene_lrg


class NGBlock(NamedTuple):
    """ A gapless part of a transcript exon on the NG_. NG_ positions are of its first and last base along the
        contig, the transcript offset is from the exon's end at the contig start """
    ng_first: int
    ng_last: int
    offset: int
    length: int


@dataclass
class Placement:
    """ An NG_ aligned to a contig. Coordinates 0-based half-open """
    refseqgene: str
    contig: str
    start: int
    stop: int
    strand: str  # Of the NG_ on the contig
    gap: Optional[str]
    # (contig start, contig end, NG_ position of the base at contig start) of each gapless block
    blocks: list[tuple[int, int, int]] = field(default_factory=list)

    def to_json(self) -> dict:
        data = {"contig": self.contig, "start": self.start, "stop": self.stop, "strand": self.strand}
        if self.gap:
            data["gap"] = self.gap
        return data

    def _get_block(self, position) -> Optional[tuple[int, int, int]]:
        for block in self.blocks:
            if block[0] <= position < block[1]:
                return block
        return None

    def _block_position(self, block, position) -> int:
        offset = position - block[0]
        return block[2] + offset if self.strand == "+" else block[2] - offset

    def map_position(self, position) -> Optional[int]:
        """ The NG_ position of a contig base, None if it is not aligned """
        if block := self._get_block(position):
            return self._block_position(block, position)
        return None

    def map_range(self, start, end) -> Optional[tuple[int, int]]:
        """ NG_ range of a contig range, None if its first or last base is not aligned """
        first = self._get_block(start)
        last = self._get_block(end - 1)
        if first is None or last is None:
            return None
        positions = [self._block_position(first, start), self._block_position(last, end - 1)]
        return min(positions), max(positions) + 1

    def map_blocks(self, blocks):
        """ The NG_ parts of an exon's gapless blocks (contig start, contig end, transcript offset), along the
            contig """
        for start, end, offset in blocks:
            for block in self.blocks:
                if (part_start := max(start, block[0])) < (part_end := min(end, block[1])):
                    yield NGBlock(self._block_position(block, part_start), self._block_position(block, part_end - 1),
                                  offset + part_start - start, part_end - part_start)


def _parse_attributes(attributes) -> dict:
    return dict(a.split("=", 1) for a in attributes.split(";") if a)


def read_refseqgene_alignments(filename) -> list[Placement]:
    """ NCBI refseqgene alignments GFF3: 'match' rows on a contig, Target=NG_ start end strand. The Gap
        ops go along the contig, so on a '-' NG_ the NG_ position goes down """
    placements = []
    with open_text(filename) as f:
        for line in f:
            if line.startswith("#"):
                continue
            contig, _source, _type, start, end, _score, _strand, _phase, attributes = line.rstrip("\n").split("\t")
            attr = _parse_attributes(attributes)
            refseqgene, target_start, target_end, strand = attr["Target"].split()
            gap = attr.get("Gap")
            placement = Placement(refseqgene, contig, int(start) - 1, int(end), strand, gap)
            position = placement.start
            target = int(target_start) - 1 if strand == "+" else int(target_end) - 1
            step = 1 if strand == "+" else -1
            for op in (gap or f"M{placement.stop - placement.start}").split():
                code, length = op[0], int(op[1:])
                if code == "M":
                    placement.blocks.append((position, position + length, target))
                    position += length
                    target += step * length
                elif code == "I":  # NG_ only
                    target += step * length
                elif code == "D":  # Contig only
                    position += length
                else:
                    raise ValueError(f"{refseqgene}: unknown Gap op '{op}'")
            placements.append(placement)
    return placements


def _contig_order(items, strand):
    """ Exon gap ops (and things at each end of the exon) are in transcript order, this is the contig order """
    return items[::-1] if strand == "-" else items


def _get_gapless_blocks(start, ops) -> list[tuple[int, int, int]]:
    """ (contig start, contig end, transcript offset) of the gapless blocks of an exon at start, gap ops along
        the contig. Transcript offsets go along the contig too """
    blocks = []
    offset = 0
    for op in ops:
        code, length = op[0], int(op[1:])
        if code == "M":
            blocks.append((start, start + length, offset))
        if code in "MD":  # D is contig only
            start += length
        if code in "MI":  # I is transcript only
            offset += length
    return blocks


def _add_op(ops, code, length):
    if length:
        if ops and ops[-1][0] == code:
            length += int(ops.pop()[1:])
        ops.append(f"{code}{length}")


def _join_ng_blocks(ng_blocks) -> list[str]:
    """ Gap ops along the contig of an exon's NG_ blocks (from Placement.map_blocks) """
    ops = []
    for previous, block in zip([None] + ng_blocks, ng_blocks):
        if previous:
            inserted = block.offset - previous.offset - previous.length
            deleted = abs(block.ng_first - previous.ng_last) - 1
            if inserted == deleted:  # Adjacent gaps of the 2 alignments that cancel out
                _add_op(ops, "M", inserted)
            else:
                _add_op(ops, "I", inserted)
                _add_op(ops, "D", deleted)
        _add_op(ops, "M", block.length)
    return ops


def get_refseqgene_alignment(placement: Placement, alignment) -> Optional[dict]:
    """ A transcript alignment (on placement's contig) moved onto the NG_, None if it isn't inside the placement.
        Each exon's alignment on the contig is composed with the placement's, giving the exon's gap on the NG_.
        Transcript bases at the ends of an exon that aren't on the NG_ are left out of the exon """
    strand = alignment["strand"]
    exons = []
    for alt_start, alt_end, exon_id, cds_start, cds_end, gap in alignment["exons"]:
        ops = _contig_order(gap.split(), strand) if gap else [f"M{alt_end - alt_start}"]
        if not (ng_blocks := list(placement.map_blocks(_get_gapless_blocks(alt_start, ops)))):
            return None
        first, last = ng_blocks[0], ng_blocks[-1]
        contig_start_trim = first.offset
        contig_end_trim = cds_end - cds_start + 1 - last.offset - last.length
        start_trim, end_trim = _contig_order((contig_start_trim, contig_end_trim), strand)
        ng_start, ng_end = sorted([first.ng_first, last.ng_last])
        ng_ops = _join_ng_blocks(ng_blocks)
        ng_gap = " ".join(_contig_order(ng_ops, strand)) if len(ng_ops) > 1 else None
        exons.append([ng_start, ng_end + 1, exon_id, cds_start + start_trim, cds_end - end_trim, ng_gap])
    exons.sort()
    if placement.strand == "-":
        strand = "-" if strand == "+" else "+"
    ng_alignment = {"strand": strand, "exons": exons, "start": exons[0][0], "stop": exons[-1][1]}
    if alignment.get("cds_start") is not None:
        if not (cds_range := placement.map_range(alignment["cds_start"], alignment["cds_end"])):
            return None
        ng_alignment["cds_start"], ng_alignment["cds_end"] = cds_range
    return ng_alignment


def _gapped_bases(ng_alignments) -> int:
    return sum(int(op[1:]) for alignment in ng_alignments for exon in alignment["exons"] if exon[5]
               for op in exon[5].split() if op[0] in "ID")


def use_least_gapped_refseqgene_alignments(genome_builds: dict):
    """ A transcript's alignment on an NG_ doesn't depend on the build, so where it was composed through more than
        one build, every build gets the one with the fewest gapped bases (ties go to the newest build).
        genome_builds is ordered oldest first """
    best = {}
    for build_data in genome_builds.values():
        for refseqgene, ng_alignments in build_data.get("alt_alignments", {}).items():
            if refseqgene.startswith("NG_") and \
                    (refseqgene not in best or _gapped_bases(ng_alignments) <= _gapped_bases(best[refseqgene])):
                best[refseqgene] = ng_alignments
    for build_data in genome_builds.values():
        alt_alignments = build_data.get("alt_alignments", {})
        for refseqgene in alt_alignments.keys() & best.keys():
            alt_alignments[refseqgene] = best[refseqgene]


def read_refseqgene_placements(filenames) -> dict[str, list[Placement]]:
    """ {NG_: placements} from refseqgene alignments files listed oldest first. Each NG_ version's placements
        are from the newest file that has it """
    refseqgene_placements = {}
    for filename in filenames:
        file_placements = defaultdict(list)
        for placement in read_refseqgene_alignments(filename):
            file_placements[placement.refseqgene].append(placement)
        refseqgene_placements.update(file_placements)
    return refseqgene_placements


def add_refseqgene(transcripts: dict, genome_build: str, lrg_refseqgene_filename=None,
                   refseqgene_alignments_filenames=None) -> dict:
    """ Adds 'lrg'/'lrg_protein' and the NG_ alt_alignments to transcripts (dicts, modified in place),
        returns the top level 'refseqgene': {NG_: {"lrg": LRG, "genome_builds": {build: [placements]}}}.
        refseqgene_alignments_filenames are listed oldest first """
    refseqgene = defaultdict(dict)
    if lrg_refseqgene_filename:
        transcript_lrg, refseqgene_lrg = read_lrg_refseqgene(lrg_refseqgene_filename)
        for transcript_accession, lrg_names in transcript_lrg.items():
            if transcript := transcripts.get(transcript_accession):
                transcript.update(lrg_names)
        for refseqgene_accession, lrg in refseqgene_lrg.items():
            refseqgene[refseqgene_accession]["lrg"] = lrg

    if refseqgene_alignments_filenames:
        placements_by_contig = defaultdict(IntervalTree)
        for placement in chain.from_iterable(read_refseqgene_placements(refseqgene_alignments_filenames).values()):
            placements_by_contig[placement.contig][placement.start:placement.stop] = placement
            builds = refseqgene[placement.refseqgene].setdefault("genome_builds", {})
            builds.setdefault(genome_build, []).append(placement.to_json())

        for transcript in transcripts.values():
            if not (build_data := transcript["genome_builds"].get(genome_build)):
                continue
            contig_placements = placements_by_contig.get(build_data["contig"])
            if not contig_placements:
                continue
            start, stop = get_span(build_data)
            containing = [interval.data for interval in contig_placements.at(start) if interval.end >= stop]
            for placement in sorted(containing, key=lambda p: (p.start, p.stop, p.refseqgene)):
                if ng_alignment := get_refseqgene_alignment(placement, build_data):
                    alt_alignments = build_data.setdefault("alt_alignments", {})
                    alt_alignments.setdefault(placement.refseqgene, []).append(ng_alignment)
    return dict(refseqgene)
