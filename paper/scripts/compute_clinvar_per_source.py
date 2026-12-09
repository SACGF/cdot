#!/usr/bin/env python3
"""Per-source (RefSeq vs Ensembl) ClinVar resolution, cdot vs UTA (``clinvar.csv``).

Measured on the committed pairs in ``tests/test_data/clinvar_hgvs/`` so a referee can
reproduce it. The cdot rates are read from the ``--out`` JSON of ``benchmark_resolution.py``
run over each pairs file. UTA has no version fallback, so its rate is the share of pairs
whose exact accession.version is in the UTA alignment dump (``ac`` column).

The headline rates of the older seeded sample, which is not committed, are kept from the
existing ``clinvar.csv`` (``--keep-from``).

    python paper/scripts/compute_clinvar_per_source.py \\
        --refseq-pairs tests/test_data/clinvar_hgvs/clinvar_hgvs_500.tsv --refseq-json cdot_rs.json \\
        --ensembl-pairs tests/test_data/clinvar_hgvs/clinvar_hgvs_ensembl.tsv --ensembl-json cdot_en.json \\
        --uta-grch38 Homo_sapiens_GRCh38_UTA_20241220.csv \\
        --keep-from paper/empirical_results/clinvar.csv --out output/facts/clinvar.csv
"""
import argparse
import csv
import json
from pathlib import Path

from benchmark_resolution import load_pairs
from facts_io import FACTS, carry_over

KEPT_FACTS = ["n_variants", "cdot_resolution_pct", "uta_resolution_pct"]


def pct(n, d):
    return round(100 * n / d, 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for source in ("refseq", "ensembl"):
        ap.add_argument(f"--{source}-pairs", required=True, help=f"committed {source} pairs TSV")
        ap.add_argument(f"--{source}-json", required=True,
                        help="benchmark_resolution.py --out JSON for those pairs")
    ap.add_argument("--uta-grch38", required=True, help="UTA GRCh38 alignment dump CSV")
    ap.add_argument("--keep-from", required=True, help="existing clinvar.csv, for the headline facts")
    ap.add_argument("--out", default="output/facts/clinvar.csv")
    args = ap.parse_args()

    csv.field_size_limit(10**9)
    with open(args.uta_grch38, newline="") as fh:
        uta_accessions = {row["ac"] for row in csv.DictReader(fh)}

    facts = {}
    carry_over(facts, args.keep_from, KEPT_FACTS)
    n = {}
    rates = {}
    for source in ("refseq", "ensembl"):
        pairs = load_pairs(getattr(args, f"{source}_pairs"))
        counts = json.loads(Path(getattr(args, f"{source}_json")).read_text())["counts"]
        if sum(counts.values()) != len(pairs):
            raise SystemExit(f"the {source} JSON is not a run over all of the {source} pairs")
        n[source] = len(pairs)
        in_uta = sum(1 for _g, c_hgvs in pairs if c_hgvs.split(":", 1)[0] in uta_accessions)
        rates[f"cdot_{source}_pct"] = pct(counts["correct"] + counts["incorrect"], len(pairs))
        rates[f"uta_{source}_pct"] = pct(in_uta, len(pairs))
    total = sum(n.values())
    facts.update({
        "n_refseq": n["refseq"], "n_ensembl": n["ensembl"],
        "refseq_pct": pct(n["refseq"], total), "ensembl_pct": pct(n["ensembl"], total),
        "cdot_refseq_pct": rates["cdot_refseq_pct"], "cdot_ensembl_pct": rates["cdot_ensembl_pct"],
        "uta_refseq_pct": rates["uta_refseq_pct"], "uta_ensembl_pct": rates["uta_ensembl_pct"],
    })
    FACTS.write(args.out, facts)
    print(facts)
    print(f"Written: {args.out}")


if __name__ == "__main__":
    main()
