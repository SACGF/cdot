#!/usr/bin/env python3
"""Local-JSON throughput over every ClinVar pair (``benchmark_clinvar_pairs.csv``).

Runs ``resolve_clinvar_pass.py`` over the whole ClinVar pair set ``--runs`` times, each in
a fresh process, to time it and to show how far 2 passes of about 2 hours differ.
``mean_tps`` and ``wall_min`` are the mean of the passes, and ``runs_diff_pct`` is the
percent difference between the fastest and the slowest.

``uta_remote_days`` (see derived()) is how many days the same pass would take at the
public remote UTA throughput in ``--benchmark-csv`` (Table 1). The passes take hours, so
they are measured on their own and the derived row added afterwards:

    HGVS_SEQREPO_DIR=... SEQREPO_FD_CACHE_MAXSIZE=128 \\
    python paper/scripts/benchmark_clinvar_pairs.py clinvar_pairs.GRCh38.tsv \\
        --json cdot-0.2.39.refseq.GRCh38.json.gz --out benchmark_clinvar_pairs_measured.csv

    # add the derived row (no resolution passes); run again after benchmark.csv changes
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


def derived(n_pairs, benchmark_csv):
    uta_remote_tps = float(read_facts(benchmark_csv)["uta_remote_tps"])
    return {"uta_remote_days": int(n_pairs) / uta_remote_tps / 86400}


def derive_only(measured, path, benchmark_csv):
    row = read_facts(measured)
    row.update(derived(row["n_pairs"], benchmark_csv))
    FACTS.write(path, row)
    print(row)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pairs_file", nargs="?")
    ap.add_argument("--json", help="cdot RefSeq GRCh38 JSON.gz")
    ap.add_argument("--runs", type=int, default=2, help="passes over the pair set")
    ap.add_argument("--out", required=True)
    ap.add_argument("--benchmark-csv",
                    help="Table 1 facts, for the public remote UTA throughput. Without it "
                         "only the measured rows are written")
    ap.add_argument("--derive-only", action="store_true",
                    help="no passes: add the derived row to the measured rows of --measured")
    ap.add_argument("--measured", help="with --derive-only: CSV of measured rows (default: --out)")
    args = ap.parse_args()
    if args.derive_only:
        if not args.benchmark_csv:
            ap.error("--derive-only needs --benchmark-csv")
        derive_only(args.measured or args.out, args.out, args.benchmark_csv)
        return
    if not (args.pairs_file and args.json):
        ap.error("pairs_file and --json are required")

    runs = [run_pass(args.pairs_file, args.json) for _ in range(args.runs)]
    tps = [r["tps"] for r in runs]
    row = {
        "n_pairs": runs[0]["n_pairs"],
        "resolved_pct": runs[0]["resolved_pct"],
        "mean_tps": round(mean(tps)),
        "n_runs": args.runs,
        "wall_min": round(mean(r["wall"] for r in runs) / 60),
        "runs_diff_pct": 100 * (max(tps) - min(tps)) / min(tps),
    }
    if args.benchmark_csv:
        row.update(derived(row["n_pairs"], args.benchmark_csv))
    FACTS.write(args.out, row)
    print(row)


if __name__ == "__main__":
    main()
