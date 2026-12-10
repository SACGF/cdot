#!/usr/bin/env python3
"""Local-JSON throughput over every ClinVar pair (``benchmark_clinvar_pairs.csv``), averaged over runs.

Runs ``resolve_clinvar_pass.py`` over the whole ClinVar pair set ``--runs + 1`` times,
each in a fresh process. The first pass warms the OS sequence cache and is reported as
``cold_tps``; ``hot_tps`` is the mean of the remaining passes, with their range, since a
single 2 h pass on a shared VM varies by several percent between days.

The values the R3 wording is generated from (see derived()) are added from the public
remote UTA throughput in ``--benchmark-csv`` (Table 1): the percent difference between the
hot and cold passes, and how many days the same pass would take against that server. The
passes take hours, so they are measured on their own and the derived rows added afterwards:

    HGVS_SEQREPO_DIR=... SEQREPO_FD_CACHE_MAXSIZE=128 \\
    python paper/scripts/benchmark_clinvar_pairs.py clinvar_pairs.GRCh38.tsv \\
        --json cdot-0.2.39.refseq.GRCh38.json.gz --runs 3 --out benchmark_clinvar_pairs_measured.csv

    # add the derived rows (no resolution passes); run again after benchmark.csv changes
    python paper/scripts/benchmark_clinvar_pairs.py --derive-only --measured benchmark_clinvar_pairs_measured.csv \\
        --out output/facts/benchmark_clinvar_pairs.csv --benchmark-csv output/facts/benchmark.csv
"""
import argparse
import re
import subprocess
import sys
from pathlib import Path
from statistics import mean
from facts_io import FACTS  # noqa: E402
from vibepaper.facts import read_facts  # noqa: E402

PASS_SCRIPT = Path(__file__).with_name("resolve_clinvar_pass.py")


def run_pass(pairs_file, json_file):
    out = subprocess.run([sys.executable, str(PASS_SCRIPT), pairs_file, "--json", json_file,
                          "--out", "/dev/null"], check=True, capture_output=True, text=True).stdout
    print(out, flush=True)
    tps, wall = re.search(r"throughput\s*: ([\d.]+) HGVS/s\s+\(wall ([\d.]+)s\)", out).groups()
    resolved_pct = re.search(r"resolved \(any g\.\)\s*:\s*\d+\s+\(([\d.]+)%\)", out).group(1)
    n_pairs = re.search(r"\((\d+) rows\)", out).group(1)
    return {"tps": float(tps), "wall": float(wall), "resolved_pct": resolved_pct, "n_pairs": n_pairs}


def derived(n_pairs, cold_tps, hot_tps, benchmark_csv):
    uta_remote_tps = float(read_facts(benchmark_csv)["uta_remote_tps"])
    return {"hot_vs_cold_diff_pct": 100 * abs(hot_tps - cold_tps) / cold_tps,
            "uta_remote_days": int(n_pairs) / uta_remote_tps / 86400}


def derive_only(measured, path, benchmark_csv):
    row = read_facts(measured)
    row.update(derived(row["n_pairs"], float(row["cold_tps"]), float(row["hot_tps"]), benchmark_csv))
    FACTS.write(path, row)
    print(row)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pairs_file", nargs="?")
    ap.add_argument("--json", help="cdot RefSeq GRCh38 JSON.gz")
    ap.add_argument("--runs", type=int, default=3, help="timed passes after the warm-up pass")
    ap.add_argument("--out", required=True)
    ap.add_argument("--benchmark-csv",
                    help="Table 1 facts, for the public remote UTA throughput. Without it "
                         "only the measured rows are written")
    ap.add_argument("--derive-only", action="store_true",
                    help="no passes: add the derived rows to the measured rows of --measured")
    ap.add_argument("--measured", help="with --derive-only: CSV of measured rows (default: --out)")
    args = ap.parse_args()
    if args.derive_only:
        if not args.benchmark_csv:
            ap.error("--derive-only needs --benchmark-csv")
        derive_only(args.measured or args.out, args.out, args.benchmark_csv)
        return
    if not (args.pairs_file and args.json):
        ap.error("pairs_file and --json are required")

    cold = run_pass(args.pairs_file, args.json)
    hot = [run_pass(args.pairs_file, args.json) for _ in range(args.runs)]
    hot_tps = [h["tps"] for h in hot]
    row = {
        "n_pairs": cold["n_pairs"],
        "resolved_pct": cold["resolved_pct"],
        "cold_tps": round(cold["tps"]),
        "hot_tps": round(mean(hot_tps)),
        "hot_tps_min": round(min(hot_tps)),
        "hot_tps_max": round(max(hot_tps)),
        "n_runs": args.runs,
        "wall_min": round(mean(h["wall"] for h in hot) / 60),
    }
    if args.benchmark_csv:
        row.update(derived(cold["n_pairs"], cold["tps"], mean(hot_tps), args.benchmark_csv))
    FACTS.write(args.out, row)
    print(row)


if __name__ == "__main__":
    main()
