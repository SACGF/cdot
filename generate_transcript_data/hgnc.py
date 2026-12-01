""" Current HGNC gene symbols, previous symbols and Ensembl gene IDs, from the HGNC complete set:
    https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt

    Applied to the merged files, as older sources have the gene symbols (and Ensembl genes no HGNC IDs) of
    the release they came from. Issues #267 and #268 """
import csv
from collections import Counter
from dataclasses import dataclass
from typing import Optional

from generate_transcript_data.transcript_builder import GENE_SYMBOL

HGNC_PREFIX = "HGNC:"


@dataclass(frozen=True)
class HGNCRecord:
    symbol: str
    previous_symbols: list[str]


def read_hgnc_complete_set(filename) -> tuple[dict[str, HGNCRecord], dict[str, str]]:
    """ Returns ({HGNC ID: HGNCRecord}, {Ensembl gene ID: HGNC ID}), HGNC IDs without the 'HGNC:' prefix (as cdot
        stores them) and Ensembl gene IDs without version. An Ensembl gene ID on more than one HGNC record is
        left out """
    records = {}
    hgnc_ids_by_ensembl_gene = {}
    ambiguous_ensembl_genes = set()
    with open(filename, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            hgnc_id = row["hgnc_id"].removeprefix(HGNC_PREFIX)
            previous_symbols = [s for s in row["prev_symbol"].split("|") if s]
            records[hgnc_id] = HGNCRecord(symbol=row["symbol"], previous_symbols=previous_symbols)
            if ensembl_gene_id := row["ensembl_gene_id"]:
                if ensembl_gene_id in hgnc_ids_by_ensembl_gene:
                    ambiguous_ensembl_genes.add(ensembl_gene_id)
                hgnc_ids_by_ensembl_gene[ensembl_gene_id] = hgnc_id
    for ensembl_gene_id in ambiguous_ensembl_genes:
        del hgnc_ids_by_ensembl_gene[ensembl_gene_id]
    return records, hgnc_ids_by_ensembl_gene


def add_hgnc(hgnc_filename, genes: dict, transcripts: dict) -> Counter:
    """ Fills in missing transcript/gene HGNC IDs of Ensembl genes, and sets gene records' gene_symbol and
        previous_symbols from the current HGNC record. Returns counts of what changed """
    records, hgnc_ids_by_ensembl_gene = read_hgnc_complete_set(hgnc_filename)

    def get_ensembl_hgnc_id(gene_accession) -> Optional[str]:
        if gene_accession and gene_accession.startswith("ENSG"):
            return hgnc_ids_by_ensembl_gene.get(gene_accession.split(".")[0])
        return None

    counts = Counter()
    for transcript in transcripts.values():
        if not transcript.get("hgnc"):
            if hgnc_id := get_ensembl_hgnc_id(transcript.get("gene_version")):
                transcript["hgnc"] = hgnc_id
                counts["transcript_hgnc_added"] += 1

    for gene_accession, gene in genes.items():
        hgnc_id = gene.get("hgnc")
        if not hgnc_id:
            if hgnc_id := get_ensembl_hgnc_id(gene_accession):
                gene["hgnc"] = hgnc_id
                counts["gene_hgnc_added"] += 1
        if record := records.get(hgnc_id):
            if gene.get(GENE_SYMBOL) != record.symbol:
                gene[GENE_SYMBOL] = record.symbol
                counts["gene_symbol_updated"] += 1
            if record.previous_symbols:
                gene["previous_symbols"] = record.previous_symbols
                counts["gene_previous_symbols"] += 1
    return counts
