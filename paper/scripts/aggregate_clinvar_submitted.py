#!/usr/bin/env python3
"""cdot vs UTA over the submitted-HGVS ClinVar corpus (``clinvar_submitted.csv``) and the
causes of the pairs cdot does not match (``clinvar_submitted_residual.csv``, Table S8).

Joins, row by row, the submitted pairs TSV (``build_clinvar_submitted_pairs.py``) with the
cdot pass table (``resolve_clinvar_pass.py --json ... --with-fixes``) and the UTA pass table
(``resolve_clinvar_pass.py --uta``) over it:

    cdot and UTA each count a pair when its ``bucket`` (the string as submitted) is
    ``correct``, so the head-to-head has no cleaning or version substitution on either side
    rescued_by_fix   cdot ``bucket`` not ``correct`` but ``fixed_bucket`` (after
                     ``fix_hgvs``) ``correct``
    regressions      the reverse
    era_old/mid/recent  earliest SCV submission year 2008-2015 / 2016-2020 / 2021 on

``--by-year-out`` writes the same head-to-head by the year a pair was first submitted
(``clinvar_submitted_by_year.csv``, Figure 2): ``y<year>_n``, ``y<year>_cdot_pct`` and
``y<year>_uta_pct``, with the years to 2015 as one bucket, ``y2008_2015``.

The version-age facts come from ``compute_submitted_version_age.py`` and
``n_scv_tx_strings`` from ``submitter_attribution.py``. Every percentage is rounded once,
from the counts.

The residual is the cdot rows whose ``fixed_bucket`` is still not ``correct``. ``incorrect`` is
``coordinate_drift``. ``no_data`` is ``version_refused`` when cdot holds another version of
the accession and ``unknown_accession`` when it holds none. An ``error`` row is resolved
again to get its exception: ``HGVSInvalidIntervalError`` is ``position_out_of_bounds``,
``HGVSInvalidVariantError`` ``reference_mismatch`` and ``HGVSParseError``
``grammar_unsupported``. Rows raising anything else are printed and left out of the classes.

    python paper/scripts/aggregate_clinvar_submitted.py clinvar_submitted_pairs.GRCh38.tsv \\
        --cdot-pass submitted_pass_cdot.csv --uta-pass submitted_pass_uta.csv \\
        --version-age clinvar_submitted_version_age.csv \\
        --submitter-attribution submitter_attribution.csv \\
        --json cdot-0.2.39.refseq.GRCh38.json.gz --fasta GRCh38.fna.gz --clinvar 2026-10 \\
        --out clinvar_submitted.csv --residual-out clinvar_submitted_residual.csv
"""
import argparse
import csv
from collections import Counter

import hgvs.parser
from hgvs.assemblymapper import AssemblyMapper
from hgvs.exceptions import HGVSInvalidIntervalError, HGVSInvalidVariantError, HGVSParseError
from vibepaper.facts import read_facts

from cdot.hgvs.clean import VersionStrategy
from cdot.hgvs.dataproviders import FastaSeqFetcher, JSONDataProvider
from facts_io import FACTS, write_pass_provenance
from resolve_clinvar_pass import parse_tx_version, run_fix

ERAS = {"old": 2015, "mid": 2020}  # last submission year of each era; later years are "recent"
ERROR_CLASSES = {
    HGVSInvalidIntervalError: "position_out_of_bounds",
    HGVSInvalidVariantError: "reference_mismatch",
    HGVSParseError: "grammar_unsupported",
}
RESIDUAL_CLASSES = ["version_refused", "unknown_accession", "coordinate_drift",
                    *ERROR_CLASSES.values()]


def era_of(submit_date):
    year = int(submit_date[:4])
    return next((era for era, last_year in ERAS.items() if year <= last_year), "recent")


def year_bucket_of(submit_date):
    """The year of a submission date, with the years of the old era as one bucket."""
    year = int(submit_date[:4])
    return f"2008_{ERAS['old']}" if year <= ERAS["old"] else str(year)


def pct(n, d):
    return round(100 * n / d, 1)


def join_passes(pairs_tsv, cdot_csv, uta_csv):
    """Return (counts, residual): the head-to-head counts, and (c_hgvs, fixed_bucket) for
    each pair cdot does not match after ``fix_hgvs``."""
    counts = Counter()
    residual = []
    with open(pairs_tsv) as fp, open(cdot_csv) as fc, open(uta_csv) as fu:
        pairs = csv.DictReader(fp, delimiter="\t")
        cdot_rows = csv.DictReader(fc)
        uta_rows = csv.DictReader(fu)
        for pair, cdot_row, uta_row in zip(pairs, cdot_rows, uta_rows, strict=True):
            if not pair["c_hgvs"] == cdot_row["c_hgvs"] == uta_row["c_hgvs"]:
                raise SystemExit(f"pass tables are not row-aligned with {pairs_tsv} at {pair['c_hgvs']}")
            cdot_ok = cdot_row["bucket"] == "correct"
            fixed_ok = cdot_row["fixed_bucket"] == "correct"
            uta_ok = uta_row["bucket"] == "correct"
            era = era_of(pair["submit_date"])
            counts["n"] += 1
            counts["ensembl"] += pair["c_hgvs"].startswith("ENST")
            counts[f"cdot_{cdot_row['bucket']}"] += 1
            counts[f"uta_{uta_row['bucket']}"] += 1
            counts["cdot_only"] += cdot_ok and not uta_ok
            counts["uta_only"] += uta_ok and not cdot_ok
            counts["rescued_by_fix"] += fixed_ok and not cdot_ok
            counts["regressions"] += cdot_ok and not fixed_ok
            counts[f"era_{era}_n"] += 1
            counts[f"era_{era}_cdot"] += cdot_ok
            counts[f"era_{era}_uta"] += uta_ok
            year = year_bucket_of(pair["submit_date"])
            counts[f"y{year}_n"] += 1
            counts[f"y{year}_cdot"] += cdot_ok
            counts[f"y{year}_uta"] += uta_ok
            if not fixed_ok:
                residual.append((pair["c_hgvs"], cdot_row["fixed_bucket"]))
    return counts, residual


def classify_residual(residual, json_file, fasta):
    """Return (classes, unclassified): a Counter of RESIDUAL_CLASSES, and a Counter of the
    exception names of error rows that fit none of them."""
    provider = JSONDataProvider([json_file], seqfetcher=FastaSeqFetcher(fasta))
    am = AssemblyMapper(provider, assembly_name="GRCh38", alt_aln_method="splign",
                        replace_reference=False)
    hp = hgvs.parser.Parser()
    classes = Counter()
    unclassified = Counter()
    for c_hgvs, fixed_bucket in residual:
        if fixed_bucket == "incorrect":
            classes["coordinate_drift"] += 1
            continue
        fixed, _codes = run_fix(provider, "GRCh38", c_hgvs, VersionStrategy.UP_THEN_DOWN)
        if fixed_bucket == "no_data":
            accession, _version = parse_tx_version(fixed)
            versions = provider.get_tx_versions(accession) if accession else []
            classes["version_refused" if versions else "unknown_accession"] += 1
            continue
        try:
            var_c = hp.parse_hgvs_variant(fixed)
            am.c_to_g(var_c) if ":c." in fixed else am.n_to_g(var_c)
            unclassified["no_exception"] += 1
        except tuple(ERROR_CLASSES) as e:
            classes[ERROR_CLASSES[type(e)]] += 1
        except Exception as e:  # noqa: BLE001 - counted and reported
            unclassified[type(e).__name__] += 1
    return classes, unclassified


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pairs_file", help="submitted pairs TSV")
    ap.add_argument("--cdot-pass", required=True, help="cdot pass table (--with-fixes)")
    ap.add_argument("--uta-pass", required=True, help="UTA pass table")
    ap.add_argument("--version-age", required=True, help="compute_submitted_version_age.py facts")
    ap.add_argument("--submitter-attribution", required=True, help="submitter_attribution.py facts")
    ap.add_argument("--json", required=True, help="cdot JSON.gz the cdot pass used")
    ap.add_argument("--fasta", required=True, help="genome FASTA the cdot pass used")
    ap.add_argument("--clinvar", help="ClinVar release of the pairs (eg 2026-10), for the provenance")
    ap.add_argument("--out", required=True)
    ap.add_argument("--residual-out", required=True)
    ap.add_argument("--by-year-out", help="facts by year of first submission (Figure 2)")
    args = ap.parse_args()
    csv.field_size_limit(10**9)

    counts, residual = join_passes(args.pairs_file, args.cdot_pass, args.uta_pass)
    classes, unclassified = classify_residual(residual, args.json, args.fasta)
    age = read_facts(args.version_age)
    n = counts["n"]

    facts = {
        "n_scv_tx_strings": read_facts(args.submitter_attribution)["n_versioned_submissions"],
        "n_unique_pairs": n,
        "ensembl_pct": pct(counts["ensembl"], n),
        "version_not_current_pct": pct(age["n_version_not_current"], age["n_versioned"]),
        "scv_weighted_not_current_pct": round(float(age["scv_weighted_not_current_pct"]), 1),
        "base_retired_pct": pct(age["n_base_retired"], age["n_versioned"]),
        "not_current_in_cdot_pct": pct(age["n_not_current_in_cdot"], age["n_version_not_current"]),
        "not_current_in_uta_pct": pct(age["n_not_current_in_uta"], age["n_version_not_current"]),
        "absent_cdot_pct": pct(age["n_absent_cdot_grch38"], age["n_versioned"]),
        "full_n": n,
        "cdot_resolved_pct": pct(counts["cdot_correct"], n),
        "cdot_no_data": counts["cdot_no_data"],
        "cdot_incorrect": counts["cdot_incorrect"],
        "cdot_error": counts["cdot_error"],
        "uta_resolved_pct": pct(counts["uta_correct"], n),
        "uta_no_data_pct": pct(counts["uta_no_data"], n),
        "cdot_only": counts["cdot_only"],
        "cdot_only_pct": pct(counts["cdot_only"], n),
        "uta_only": counts["uta_only"],
        "rescued_by_fix": counts["rescued_by_fix"],
        "regressions": counts["regressions"],
        "residual_n": len(residual),
        "residual_pct": pct(len(residual), n),
    }
    for era in [*ERAS, "recent"]:
        era_n = counts[f"era_{era}_n"]
        facts[f"era_{era}_n"] = era_n
        facts[f"era_{era}_cdot_pct"] = pct(counts[f"era_{era}_cdot"], era_n)
        facts[f"era_{era}_uta_pct"] = pct(counts[f"era_{era}_uta"], era_n)
    FACTS.write(args.out, facts)
    write_pass_provenance(args.out, args.cdot_pass, args.uta_pass, clinvar=args.clinvar)

    FACTS.write(args.residual_out, {"n_residual": len(residual),
                                    **{c: classes[c] for c in RESIDUAL_CLASSES}})
    write_pass_provenance(args.residual_out, args.cdot_pass, clinvar=args.clinvar)

    if args.by_year_out:
        by_year = {}
        for year in sorted(key[1:-2] for key in counts if key.startswith("y") and key.endswith("_n")):
            year_n = counts[f"y{year}_n"]
            by_year[f"y{year}_n"] = year_n
            by_year[f"y{year}_cdot_pct"] = pct(counts[f"y{year}_cdot"], year_n)
            by_year[f"y{year}_uta_pct"] = pct(counts[f"y{year}_uta"], year_n)
        FACTS.write(args.by_year_out, by_year)

    print(facts)
    print({c: classes[c] for c in RESIDUAL_CLASSES}, "unclassified:", dict(unclassified))
    print(f"Written: {args.out}, {args.residual_out}")


if __name__ == "__main__":
    main()
