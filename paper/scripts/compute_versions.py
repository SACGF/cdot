#!/usr/bin/env python3
"""The versions the paper's measurements were made with, as facts.

Reads the provenance sidecars of the facts CSVs given (each written by the script that made
the measurement) and writes one ``<tool>_version`` fact per tool, plus the genome ``build``
the runs were on. Stops if two sidecars name
different versions of a tool, since the paper states one version of each.

    python paper/scripts/compute_versions.py output/facts/clinvar_vcf.csv \\
        output/facts/clinvar_submitted.csv --build GRCh38 --out output/facts/versions.csv
"""
import argparse
import sys
from pathlib import Path

from vibepaper.provenance import read_provenance

sys.path.insert(0, str(Path(__file__).parent))
from facts_io import FACTS  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("facts_csvs", nargs="+", help="facts CSVs that have a provenance sidecar")
    ap.add_argument("--build", required=True, help="genome build of the runs, eg GRCh38")
    ap.add_argument("--out", default="output/facts/versions.csv")
    args = ap.parse_args()

    versions = {}
    for facts_csv in args.facts_csvs:
        prov = read_provenance(Path(facts_csv))
        if prov is None:
            raise SystemExit(f"{facts_csv} has no provenance sidecar")
        for tool, version in prov["tools"].items():
            if versions.setdefault(tool, version) != version:
                raise SystemExit(f"{facts_csv} was measured with {tool} {version}, "
                                 f"another of {args.facts_csvs} with {versions[tool]}")
    facts = {f"{tool}_version": version for tool, version in sorted(versions.items())}
    FACTS.write(args.out, facts | {"build": args.build})
    print(f"Written: {args.out}")


if __name__ == "__main__":
    main()
