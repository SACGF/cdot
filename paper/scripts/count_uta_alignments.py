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
"""

import argparse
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
    parser.add_argument("--out", required=True)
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
    facts["splign_chromosome_count"] = len(splign_chromosome)
    FACTS.write(args.out, facts)
    for field, value in facts.items():
        print(f"  {field}: {value}")


if __name__ == "__main__":
    main()
