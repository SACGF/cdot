#!/usr/bin/env python3
"""
Table S3 (``injection_benchmark.csv``): recovery per error class, from the JSON that
``lovd_head_to_head.py`` and ``vv_mutalyzer_head_to_head.py`` write beside their facts.

The error class names and examples are kept from the committed table, whose rows are in the
order of ``inject_and_clean.INJECTORS``.

Usage::

    python paper/scripts/make_injection_table.py lovd_comparison.json vv_mutalyzer_comparison.json \\
        --labels paper/empirical_results/injection_benchmark.csv --out output/facts/injection_benchmark.csv
"""

import argparse
import csv
import json
from pathlib import Path

import inject_and_clean as iac


def pct(value):
    return f"{value:.0f}%" if value in (0, 100) else f"{value:.1f}%"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("lovd", type=Path)
    ap.add_argument("vv_mutalyzer", type=Path)
    ap.add_argument("--labels", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    lovd = json.loads(args.lovd.read_text())
    services = json.loads(args.vv_mutalyzer.read_text())
    with open(args.labels) as f:
        header, *rows, total = csv.reader(f)
    out = [header]
    for (name, _), (error_class, example, *_) in zip(iac.INJECTORS, rows, strict=True):
        service = services["per_class"][name]
        values = lovd["per_class"][name]["lovd_top1_pct"], service["vv_pct"], service["mut_pct"]
        out.append([error_class, example, *map(pct, values)])
    values = lovd["lovd_top1_pct"], services["vv_pct"], services["mut_pct"]
    out.append([*total[:2], *(f"**{pct(v)}**" for v in values)])
    with open(args.out, "w") as f:
        csv.writer(f, lineterminator="\n").writerows(out)


if __name__ == "__main__":
    main()
