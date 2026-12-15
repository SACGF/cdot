#!/usr/bin/env python3
"""Count every transcript alignment a UTA release holds, per genome build.

An alignment is a transcript version aligned to a genome build, the unit of cdot's total
in compute_coverage.py. Every alignment method (`splign`, `blat`, `BLAST`, ...) and every
contig of the build (chromosomes, the mitochondrion, patch and alt scaffolds) counts, so
this is the largest figure UTA can be given. A transcript version aligned to several
contigs of a build, or by several methods, is one alignment. UTA's Ensembl transcripts
have no version, so they cannot resolve an HGVS that cites one, and are not counted.

A UTA release does not change, so the result is committed
(paper/empirical_results/uta_alignments.csv) and no Snakemake rule runs this. VVTA,
VariantValidator's fork of UTA, has the same view and is counted the same way
(vvta_alignments.csv; its Ensembl transcripts are versioned, so they count). Run it by
hand for a new UTA release:

    python paper/scripts/count_uta_alignments.py \
        --uta-uri postgresql://user@host:5432/uta/uta_20241220 \
        --out paper/empirical_results/uta_alignments.csv

--grch38-acs-out writes the accessions with a splign alignment to a GRCh38 chromosome, one
per line under the header `ac`: what the ClinVar passes can resolve through, read by
compute_submitted_version_age.py for membership.
"""

import argparse
import csv
from collections import defaultdict

import psycopg2
from bioutils.assemblies import get_assembly, get_assembly_names

from facts_io import FACTS  # noqa: E402

# Fact name of each genome build cdot covers, by the start of its bioutils assembly name
# (GRCh37 and GRCh38 have one assembly per patch release).
BUILDS = {"GRCh37": "grch37", "GRCh38": "grch38", "T2T-CHM13v2.0": "t2t"}


def contig_builds() -> dict[str, set]:
    """Contig accession -> the builds it belongs to. Some scaffolds and the mitochondrion
    are in more than one."""
    builds = defaultdict(set)
    for name in get_assembly_names():
        build = BUILDS.get(name.split(".p")[0])
        if build:
            for sequence in get_assembly(name)["sequences"]:
                if sequence["refseq_ac"]:
                    builds[sequence["refseq_ac"]].add(build)
    return builds


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--uta-uri", required=True, help="postgresql://user@host:port/uta/<schema>")
    parser.add_argument("--out", help="facts CSV")
    parser.add_argument("--grch38-acs-out", help="CSV of the accessions splign-aligned to a GRCh38 chromosome")
    args = parser.parse_args()

    dsn, schema = args.uta_uri.rsplit("/", 1)
    with psycopg2.connect(dsn) as conn, conn.cursor() as cursor:
        cursor.execute(f"select distinct tx_ac, alt_ac, alt_aln_method from {schema}.tx_exon_aln_v")
        rows = cursor.fetchall()

    builds = contig_builds()
    transcripts = defaultdict(set)   # build -> accessions aligned to it
    unversioned_ensembl = set()      # (build, accession), left out of the count
    splign_chromosome = set()        # (build, accession): what the data build's UTA dumps hold
    for ac, contig, method in rows:
        for build in builds.get(contig, ()):
            if ac.startswith("ENS") and "." not in ac:
                unversioned_ensembl.add((build, ac))
                continue
            transcripts[build].add(ac)
            if method == "splign" and contig.startswith("NC_0000"):
                splign_chromosome.add((build, ac))

    facts = {"uta_version": schema}
    facts.update({f"{build}_count": len(transcripts[build]) for build in BUILDS.values()})
    facts["total_count"] = sum(len(acs) for acs in transcripts.values())
    facts["unversioned_ensembl_count"] = len(unversioned_ensembl)
    for build in ("grch37", "grch38"):
        facts[f"ensembl_{build}_count"] = sum(ac.startswith("ENS") for ac in transcripts[build])
    facts["splign_chromosome_count"] = len(splign_chromosome)
    # RefSeq on GRCh37 and GRCh38, which compute_coverage.py sets against cdot's RefSeq
    facts["refseq_grch37_grch38_count"] = sum(
        not ac.startswith("ENS") for build in ("grch37", "grch38") for ac in transcripts[build])
    if args.out:
        FACTS.write(args.out, facts)
    for field, value in facts.items():
        print(f"  {field}: {value}")
    if args.grch38_acs_out:
        with open(args.grch38_acs_out, "w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["ac"])
            writer.writerows([ac] for build, ac in sorted(splign_chromosome) if build == "grch38")


if __name__ == "__main__":
    main()
