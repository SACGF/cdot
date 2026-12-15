#!/usr/bin/env python3
"""cdot, UTA and VVTA on the same sample of submitted ClinVar pairs that web_service_pass.py
sent to the public web services, so the services' figures sit beside theirs on the same
pairs. Reads the pairs from one service's pass table and their buckets from the
submitted-pair pass tables (the string as submitted, ``bucket``).

    python paper/scripts/score_web_sample.py web_pass_vv.csv \
        --pass cdot=submitted_pass_cdot.csv --pass uta=submitted_pass_uta.csv \
        --pass vvta=submitted_pass_vvta.csv --out web_sample_facts.csv
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from facts_io import FACTS  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("sample", help="a web_service_pass.py pass table (its g_hgvs, c_hgvs are the sample)")
    ap.add_argument("--pass", dest="passes", action="append", required=True, help="name=pass table CSV")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    with open(args.sample, newline="") as fh:
        sample = {(r["g_hgvs"], r["c_hgvs"]) for r in csv.DictReader(fh)}
    facts = {}
    for name, path in (p.split("=", 1) for p in args.passes):
        bucket_of = {}
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                if (r["g_hgvs"], r["c_hgvs"]) in sample:
                    bucket_of[(r["g_hgvs"], r["c_hgvs"])] = r["bucket"]
        if len(bucket_of) != len(sample):
            sys.exit(f"{name}: {len(sample) - len(bucket_of)} sampled pairs not in {path}")
        buckets = list(bucket_of.values())
        facts[f"sample_{name}_resolved_pct"] = round(100 * buckets.count("correct") / len(buckets), 1)
        facts[f"sample_{name}_incorrect_pct"] = round(100 * buckets.count("incorrect") / len(buckets), 1)
    FACTS.write(args.out, facts)


if __name__ == "__main__":
    main()
