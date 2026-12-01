""" RefSeqGene (NG_) and LRG data, added to a merged RefSeq file (issue #259)

    LRG_RefSeqGene (https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/RefSeqGene/) gives each LRG's RefSeqGene
    and the RefSeq transcript/protein of each LRG transcript (LRG_1t1 = NM_000088.3). The refseqgene
    alignments GFF3 places each NG_ on the build's contigs. A transcript inside a placement gets its
    alignment on the NG_ in alt_alignments, worked out from its primary alignment """
import gzip
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Optional

from intervaltree import IntervalTree

from cdot.models import get_span


def _open(filename):
    return gzip.open(filename, "rt") if filename.endswith(".gz") else open(filename)


def read_lrg_refseqgene(filename) -> tuple[dict, dict]:
    """ ({transcript accession: {"lrg": "LRG_1t1", "lrg_protein": "LRG_1p1"}}, {NG_ accession: LRG}).
        Rows with a 't' are the LRG's own transcripts, and their RSG is the LRG's own NG_ (an LRG's other
        rows can list other NG_s of the gene). A transcript can have a row with and without the 'p' """
    transcript_lrg = defaultdict(dict)
    refseqgene_lrg = {}
    with _open(filename) as f:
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

    def get_gap_ops(self, start, end) -> list[str]:
        """ How a contig range aligns to the NG_, along the contig, as exon gap ops with the contig as the
            transcript: M both, I contig only, D NG_ only. Just an M if it is in one gapless block """
        ops = []
        blocks = [block for block in self.blocks if block[0] < end and start < block[1]]
        for previous, block in zip([None] + blocks, blocks):
            if previous:
                if contig_only := block[0] - previous[1]:
                    ops.append(f"I{contig_only}")
                ng_distance = abs(self._block_position(block, block[0]) - self._block_position(previous, previous[1] - 1))
                if ng_only := ng_distance - 1:
                    ops.append(f"D{ng_only}")
            ops.append(f"M{min(end, block[1]) - max(start, block[0])}")
        return ops


def _parse_attributes(attributes) -> dict:
    return dict(a.split("=", 1) for a in attributes.split(";") if a)


def read_refseqgene_alignments(filename) -> list[Placement]:
    """ NCBI refseqgene alignments GFF3: 'match' rows on a contig, Target=NG_ start end strand. The Gap
        ops go along the contig, so on a '-' NG_ the NG_ position goes down """
    placements = []
    with _open(filename) as f:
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


def get_refseqgene_alignment(placement: Placement, alignment) -> Optional[dict]:
    """ A transcript alignment (on placement's contig) moved onto the NG_, None if it isn't inside the placement.
        Exon gaps are in transcript order, so stay as they are. An exon across an NG_ gap gets that as its gap,
        unless it already has one (then None) """
    exons = []
    for alt_start, alt_end, exon_id, cds_start, cds_end, gap in alignment["exons"]:
        if not (ng_range := placement.map_range(alt_start, alt_end)):
            return None
        if len(ops := placement.get_gap_ops(alt_start, alt_end)) > 1:
            if gap:
                return None
            if alignment["strand"] == "-":
                ops.reverse()
            gap = " ".join(ops)
        exons.append([*ng_range, exon_id, cds_start, cds_end, gap])
    exons.sort()
    strand = alignment["strand"]
    if placement.strand == "-":
        strand = "-" if strand == "+" else "+"
    ng_alignment = {"strand": strand, "exons": exons, "start": exons[0][0], "stop": exons[-1][1]}
    if alignment.get("cds_start") is not None:
        if not (cds_range := placement.map_range(alignment["cds_start"], alignment["cds_end"])):
            return None
        ng_alignment["cds_start"], ng_alignment["cds_end"] = cds_range
    return ng_alignment


def add_refseqgene(transcripts: dict, genome_build: str, lrg_refseqgene_filename=None,
                   refseqgene_alignments_filename=None) -> dict:
    """ Adds 'lrg'/'lrg_protein' and the NG_ alt_alignments to transcripts (dicts, modified in place),
        returns the top level 'refseqgene': {NG_: {"lrg": LRG, "genome_builds": {build: [placements]}}} """
    refseqgene = defaultdict(dict)
    if lrg_refseqgene_filename:
        transcript_lrg, refseqgene_lrg = read_lrg_refseqgene(lrg_refseqgene_filename)
        for transcript_accession, lrg_names in transcript_lrg.items():
            if transcript := transcripts.get(transcript_accession):
                transcript.update(lrg_names)
        for refseqgene_accession, lrg in refseqgene_lrg.items():
            refseqgene[refseqgene_accession]["lrg"] = lrg

    if refseqgene_alignments_filename:
        placements_by_contig = defaultdict(IntervalTree)
        for placement in read_refseqgene_alignments(refseqgene_alignments_filename):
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
