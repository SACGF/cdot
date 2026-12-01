""" Ensembl puts patch and haplotype transcripts on chromosome-like sequences named after the GRC scaffold
    ('CHR_' + GRC name in GRCh38 eg 'CHR_HSCHR6_MHC_COX_CTG1', the GRC name in GRCh37 eg 'HSCHR6_1_CTG5').
    These are the chromosome with the alt scaffold inserted where it is placed, so use chromosome coordinates. cdot stores the alignment on the RefSeq
    scaffold accession (eg NT_113891.3), whose coordinates start at 1, so the coordinates are converted
    using the NCBI placement of the scaffold on its chromosome (issue #265).

    The placement files are from the NCBI assembly structure, eg
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_structure/all_alt_scaffold_placement.txt

    The whole scaffold is inserted at parent_start. A scaffold placed in reverse orientation (ori '-') is
    inserted reverse complemented, so the strand is flipped too. Checked against the splice sites of the
    Ensembl 81 (GRCh38) and 87 (GRCh37) patch transcripts in the scaffold sequences.
"""
import csv
import os
from dataclasses import dataclass

from bioutils.assemblies import get_assembly

from cdot.hgvs.dataproviders.json_data_provider import _get_patch_assembly_name

PLACEMENT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "alt_scaffold_placement")
PLACEMENT_FILES = {
    "GRCh37": "GCF_000001405.25_GRCh37.p13_all_alt_scaffold_placement.txt",
    "GRCh38": "GCF_000001405.40_GRCh38.p14_all_alt_scaffold_placement.txt",
}
ENSEMBL_PATCH_PREFIX = "CHR_"
# Ensembl GRCh37 names the original alternate loci (ALT_REF_LOCI_1-9) without the contig suffix
ENSEMBL_GRCH37_HAPLOTYPE_NAMES = {
    "HSCHR6_MHC_APD": "HSCHR6_MHC_APD_CTG1",
    "HSCHR6_MHC_COX": "HSCHR6_MHC_COX_CTG1",
    "HSCHR6_MHC_DBB": "HSCHR6_MHC_DBB_CTG1",
    "HSCHR6_MHC_MANN": "HSCHR6_MHC_MANN_CTG1",
    "HSCHR6_MHC_MCF": "HSCHR6_MHC_MCF_CTG1",
    "HSCHR6_MHC_QBL": "HSCHR6_MHC_QBL_CTG1",
    "HSCHR6_MHC_SSTO": "HSCHR6_MHC_SSTO_CTG1",
    "HSCHR4_1": "HSCHR4_1_CTG9",
    "HSCHR17_1": "HSCHR17_1_CTG5",
}


@dataclass(frozen=True)
class ScaffoldPlacement:
    accession: str  # RefSeq accession of the scaffold
    length: int
    parent_start: int  # 1-based position on the chromosome where the scaffold starts
    reverse: bool  # Placed in reverse orientation

    def to_scaffold(self, start: int, end: int, strand: str) -> tuple[int, int, str]:
        """ 0-based half-open chromosome-like interval -> (start, end, strand) on the scaffold. Can be
            outside the scaffold (see contains) """
        if self.reverse:
            k = self.length + self.parent_start - 1
            return k - end, k - start, {"+": "-", "-": "+"}.get(strand, strand)
        offset = self.parent_start - 1
        return start - offset, end - offset, strand

    def contains(self, start: int, end: int) -> bool:
        """ Whether a 0-based half-open scaffold interval is within the scaffold """
        return 0 <= start and end <= self.length


def get_ensembl_patch_placements(genome_build) -> dict[str, ScaffoldPlacement]:
    """ Ensembl patch/haplotype contig name -> its ScaffoldPlacement, empty if the genome build has no
        placement file """
    filename = PLACEMENT_FILES.get(genome_build)
    if filename is None:
        return {}

    lengths = {s["refseq_ac"]: s["length"]
               for s in get_assembly(_get_patch_assembly_name(genome_build))["sequences"]}
    placements = {}
    with open(os.path.join(PLACEMENT_DIR, filename)) as f:
        rows = csv.reader((line for line in f if not line.startswith("#")), delimiter="\t")
        for row in rows:
            (_alt_asm_name, _prim_asm_name, alt_scaf_name, alt_scaf_acc, parent_type, _parent_name, _parent_acc,
             _region_name, ori, _alt_scaf_start, _alt_scaf_stop, parent_start, *_rest) = row
            if parent_type != "CHROMOSOME":
                continue  # Placed on another alt scaffold rather than a chromosome
            if (length := lengths.get(alt_scaf_acc)) is None:
                continue
            # Orientation 'b' (both) is placed forward, as the splice sites show
            placement = ScaffoldPlacement(accession=alt_scaf_acc, length=length, parent_start=int(parent_start),
                                          reverse=ori == "-")
            placements[ENSEMBL_PATCH_PREFIX + alt_scaf_name] = placement
            if genome_build == "GRCh37":
                placements[alt_scaf_name] = placement

    if genome_build == "GRCh37":
        for ensembl_name, grc_name in ENSEMBL_GRCH37_HAPLOTYPE_NAMES.items():
            placements[ensembl_name] = placements[grc_name]
    return placements
