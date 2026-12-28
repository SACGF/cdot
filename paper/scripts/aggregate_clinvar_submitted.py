#!/usr/bin/env python3
"""cdot vs UTA and VVTA over the submitted-HGVS ClinVar corpus (``clinvar_submitted.csv``)
and the causes of the pairs cdot does not match (``clinvar_submitted_residual.csv``, Table S4).

Joins, row by row, the submitted pairs TSV (``build_clinvar_submitted_pairs.py``) with the
cdot pass table (``resolve_clinvar_pass.py --json ... --with-fixes``) and the UTA and VVTA
pass tables (``resolve_clinvar_pass.py --uta``, with ``UTA_DB_URL`` naming each) over it:

    cdot, UTA and VVTA each count a pair when its ``bucket`` (the string as submitted) is
    ``correct``, so the head-to-head has no cleaning or version substitution on any side
    rescued_by_fix   cdot ``bucket`` not ``correct`` but ``fixed_bucket`` (after
                     ``clean_hgvs_with_transcripts``) ``correct``
    regressions      the reverse
    era_old/mid/recent  earliest SCV submission year 2008-2015 / 2016-2020 / 2021 on
    uta_missed_2024_2025_*  pairs first submitted in 2024 or 2025 that UTA does not match, by
                     where UTA aligns the cited version: GRCh38, GRCh37 only, or no chromosome

``--by-year-out`` writes the same head-to-head by the year a pair was first submitted
(``clinvar_submitted_by_year.csv``): ``y<year>_n``, ``y<year>_cdot_pct``,
``y<year>_uta_pct`` and ``y<year>_vvta_pct``, with the years to 2015 as one bucket,
``y2008_2015``.

``--vvta-diff-out`` writes the pairs where cdot and VVTA disagree (a different ``bucket``,
or a different coordinate), with both results, for investigation: ``which`` is
``vvta_only`` (VVTA matches ClinVar, cdot does not), ``cdot_only`` or ``both_fail``.

``n_no_official_alignment`` (and ``no_official_alignment_pct``) counts the pairs whose
cited version has no official alignment to a GRCh38 chromosome in the cdot data: cdot
aligned it itself (``aligned_by``), its alignment is on a patch or alt scaffold only, or
cdot does not hold it.

The version-age facts come from ``compute_submitted_version_age.py`` and
``n_scv_tx_strings`` from ``submitter_attribution.py``. Every percentage is rounded once,
from the counts.

The residual is the cdot rows whose ``fixed_bucket`` is still not ``correct``. ``incorrect`` is
``coordinate_drift``. ``no_data`` is ``version_refused`` when cdot holds another version of
the accession and ``unknown_accession`` when it holds none. An ``error`` row is resolved
again, reading sequence as the pass did (SeqRepo, then the genome FASTA; set
``HGVS_SEQREPO_DIR``), and ``error_class`` gives the class of its exception:
``position_out_of_bounds`` (outside the transcript or CDS), ``position_unaligned`` (on a base of
the transcript that does not align to the genome), ``reference_mismatch``,
``grammar_unsupported`` (valid HGVS that biocommons cannot parse, by ``VALID_UNPARSED``) and
``malformed`` (any other string that does not parse, parts that contradict each other, or ``c.`` on
a non-coding transcript). Anything else is ``other``, and what it raised is printed.

    python paper/scripts/aggregate_clinvar_submitted.py clinvar_submitted_pairs.GRCh38.tsv \\
        --cdot-pass submitted_pass_cdot.csv --uta-pass submitted_pass_uta.csv \\
        --vvta-pass submitted_pass_vvta.csv \\
        --version-age clinvar_submitted_version_age.csv \\
        --submitter-attribution submitter_attribution.csv \\
        --json cdot-0.2.39.refseq.GRCh38.json.gz --fasta GRCh38.fna.gz --clinvar 2026-10 \\
        --out clinvar_submitted.csv --residual-out clinvar_submitted_residual.csv
"""
import argparse
import csv
import re
from collections import Counter

import hgvs.parser
from hgvs.assemblymapper import AssemblyMapper
from hgvs.dataproviders.seqfetcher import SeqFetcher
from hgvs.exceptions import HGVSParseError
from vibepaper.facts import read_facts

from cdot.hgvs.clean import VersionStrategy
from cdot.hgvs.dataproviders import ChainedSeqFetcher, FastaSeqFetcher, JSONDataProvider
from facts_io import FACTS, write_pass_provenance
from resolve_clinvar_pass import parse_tx_version, run_fix

ERAS = {"old": 2015, "mid": 2020}  # last submission year of each era; later years are "recent"
# Notation that is valid by the HGVS nomenclature (hgvs-nomenclature.org, DNA recommendations) but
# that biocommons cannot parse: repeats (68_82ATA[5], 68ATA[(11)]), uncertain breakpoints and
# insertions made of several parts. A single variant in brackets (c.[68A>G]), a del, dup or ins given
# by its length and a repeat with no sequence are not valid.
_POS = r"[-*]?\d+(?:[+-]\d+)?"
_COPIES = r"\[(?:\d+|\((?:\d+|\?)(?:_(?:\d+|\?))?\))\]"
VALID_UNPARSED = re.compile(
    rf"{_POS}(?:_{_POS})?(?:[ACGTN]+{_COPIES})+"
    rf"|\({_POS}_{_POS}\)_\({_POS}_{_POS}\)(?:del|dup)"
    rf"|{_POS}_{_POS}ins\[[^\[\];]+(?:;[^\[\];]+)+\]")

# The class of a biocommons error, by a part of its message
ERROR_MESSAGE_CLASSES = {
    "beyond the bounds of transcript record": "position_unaligned",
    "coordinate is out of bounds": "position_out_of_bounds",
    "base must be >=1": "position_out_of_bounds",
    "is outside CDS bounds": "position_out_of_bounds",
    "is outside the transcript bounds": "position_out_of_bounds",
    "does not agree with reference sequence": "reference_mismatch",
    "insertion length must be 1": "malformed",
    "start position must be <= end position": "malformed",
    "must equal sequence deletion length": "malformed",
    "appears to be for a non-coding transcript": "malformed",
}
RESIDUAL_CLASSES = ["version_refused", "unknown_accession", "coordinate_drift", "position_out_of_bounds",
                    "position_unaligned", "reference_mismatch", "grammar_unsupported", "malformed", "other"]


def era_of(submit_date):
    year = int(submit_date[:4])
    return next((era for era, last_year in ERAS.items() if year <= last_year), "recent")


def year_bucket_of(submit_date):
    """The year of a submission date, with the years of the old era as one bucket."""
    year = int(submit_date[:4])
    return f"2008_{ERAS['old']}" if year <= ERAS["old"] else str(year)


def pct(n, d):
    return round(100 * n / d, 1)


VVTA_DIFF_FIELDS = ["which", "c_hgvs", "g_hgvs", "submit_date", "cdot_bucket", "cdot_converted_g",
                    "cdot_fixed_bucket", "vvta_bucket", "vvta_converted_g"]


def vvta_diff_row(pair, cdot_row, vvta_row):
    """The row of ``--vvta-diff-out`` for a pair, or None when cdot and VVTA agree."""
    if (cdot_row["bucket"], cdot_row["converted_g"]) == (vvta_row["bucket"], vvta_row["converted_g"]):
        return None
    cdot_ok, vvta_ok = cdot_row["bucket"] == "correct", vvta_row["bucket"] == "correct"
    which = "vvta_only" if vvta_ok and not cdot_ok else "cdot_only" if cdot_ok and not vvta_ok else "both_fail"
    return [which, pair["c_hgvs"], cdot_row["g_hgvs"], pair["submit_date"], cdot_row["bucket"],
            cdot_row["converted_g"], cdot_row["fixed_bucket"], vvta_row["bucket"], vvta_row["converted_g"]]


def uta_chromosome_acs(dump_csv):
    """The accession.versions a UTA dump CSV aligns to a chromosome (an NC_ contig)."""
    with open(dump_csv) as fh:
        return {row["ac"] for row in csv.DictReader(fh) if row["contig"].startswith("NC_")}


def uta_alignment_of(tx_version, uta_acs):
    """Where UTA aligns a transcript version: grch38, grch37_only or no_chrom."""
    if tx_version in uta_acs["GRCh38"]:
        return "grch38"
    return "grch37_only" if tx_version in uta_acs["GRCh37"] else "no_chrom"


def join_passes(pairs_tsv, cdot_csv, uta_csv, vvta_csv, uta_acs, vvta_diff_writer=None):
    """Return (counts, residual, cited): the head-to-head counts, (c_hgvs, fixed_bucket) for
    each pair cdot does not match after ``clean_hgvs_with_transcripts``, and the number of
    pairs citing each transcript accession.version."""
    counts = Counter()
    residual = []
    cited = Counter()
    with open(pairs_tsv) as fp, open(cdot_csv) as fc, open(uta_csv) as fu, open(vvta_csv) as fv:
        pairs = csv.DictReader(fp, delimiter="\t")
        passes = {"cdot": csv.DictReader(fc), "uta": csv.DictReader(fu), "vvta": csv.DictReader(fv)}
        for pair, *rows in zip(pairs, *passes.values(), strict=True):
            row_of = dict(zip(passes, rows))
            if any(row["c_hgvs"] != pair["c_hgvs"] for row in rows):
                raise SystemExit(f"pass tables are not row-aligned with {pairs_tsv} at {pair['c_hgvs']}")
            ok = {name: row["bucket"] == "correct" for name, row in row_of.items()}
            cdot_row, cdot_ok = row_of["cdot"], ok["cdot"]
            fixed_ok = cdot_row["fixed_bucket"] == "correct"
            era = era_of(pair["submit_date"])
            year = year_bucket_of(pair["submit_date"])
            counts["n"] += 1
            accession, version = parse_tx_version(pair["c_hgvs"])
            if version is not None:
                cited[f"{accession}.{version}"] += 1
            counts["ensembl"] += pair["c_hgvs"].startswith("ENST")
            counts["rescued_by_fix"] += fixed_ok and not cdot_ok
            counts["regressions"] += cdot_ok and not fixed_ok
            counts[f"era_{era}_n"] += 1
            counts[f"y{year}_n"] += 1
            for name, row in row_of.items():
                counts[f"{name}_{row['bucket']}"] += 1
                counts[f"era_{era}_{name}"] += ok[name]
                counts[f"y{year}_{name}"] += ok[name]
                if name != "cdot":
                    counts[f"cdot_not_{name}"] += cdot_ok and not ok[name]
                    counts[f"{name}_only"] += ok[name] and not cdot_ok
            if year in ("2024", "2025") and not ok["uta"] and version is not None:
                counts["uta_missed_2024_2025_n"] += 1
                counts[f"uta_missed_2024_2025_{uta_alignment_of(f'{accession}.{version}', uta_acs)}"] += 1
            if vvta_diff_writer and (diff := vvta_diff_row(pair, cdot_row, row_of["vvta"])):
                vvta_diff_writer.writerow(diff)
            if not fixed_ok:
                residual.append((pair["c_hgvs"], cdot_row["fixed_bucket"]))
    return counts, residual, cited


def count_no_official_alignment(cited, provider):
    """Pairs whose cited version has no official alignment to a GRCh38 chromosome."""
    n = 0
    for tx_ac, n_pairs in cited.items():
        transcript = provider.transcripts.get(tx_ac)
        build = transcript.genome_builds.get("GRCh38") if transcript else None
        if not build or build.aligned_by or not build.contig.startswith("NC_"):
            n += n_pairs
    return n


def error_class(e, c_hgvs):
    """The RESIDUAL_CLASSES class of the exception raised by resolving ``c_hgvs``."""
    if isinstance(e, HGVSParseError):
        valid = VALID_UNPARSED.fullmatch(c_hgvs.partition(":")[2][2:])
        return "grammar_unsupported" if valid else "malformed"
    if isinstance(e, IndexError):  # biocommons, on a base that is not aligned
        return "position_unaligned"
    return next((cls for text, cls in ERROR_MESSAGE_CLASSES.items() if text in str(e)), "other")


def classify_residual(residual, provider):
    """Return (classes, other): a Counter of RESIDUAL_CLASSES, and a Counter of the exception
    names of the rows classed ``other``."""
    am = AssemblyMapper(provider, assembly_name="GRCh38", alt_aln_method="splign",
                        replace_reference=False)
    hp = hgvs.parser.Parser()
    classes = Counter()
    other = Counter()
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
            cls, raised = "other", "no_exception"
        except Exception as e:  # noqa: BLE001 - counted and reported
            cls, raised = error_class(e, fixed), type(e).__name__
        classes[cls] += 1
        if cls == "other":
            other[raised] += 1
    return classes, other


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pairs_file", help="submitted pairs TSV")
    ap.add_argument("--cdot-pass", required=True, help="cdot pass table (--with-fixes)")
    ap.add_argument("--uta-pass", required=True, help="UTA pass table")
    ap.add_argument("--vvta-pass", required=True, help="VVTA pass table")
    ap.add_argument("--uta-grch37", required=True, help="UTA GRCh37 dump CSV (the UTA the pass used)")
    ap.add_argument("--uta-grch38", required=True, help="UTA GRCh38 dump CSV")
    ap.add_argument("--version-age", required=True, help="compute_submitted_version_age.py facts")
    ap.add_argument("--submitter-attribution", required=True, help="submitter_attribution.py facts")
    ap.add_argument("--json", required=True, help="cdot JSON.gz the cdot pass used")
    ap.add_argument("--fasta", required=True, help="genome FASTA the cdot pass used")
    ap.add_argument("--clinvar", help="ClinVar release of the pairs (eg 2026-10), for the provenance")
    ap.add_argument("--out", required=True)
    ap.add_argument("--residual-out", required=True)
    ap.add_argument("--by-year-out", help="facts by year of first submission")
    ap.add_argument("--vvta-diff-out", help="CSV of the pairs where cdot and VVTA disagree")
    args = ap.parse_args()
    csv.field_size_limit(10**9)

    with open(args.vvta_diff_out or "/dev/null", "w", newline="") as f:
        diff_writer = csv.writer(f, lineterminator="\n")
        diff_writer.writerow(VVTA_DIFF_FIELDS)
        uta_acs = {"GRCh37": uta_chromosome_acs(args.uta_grch37), "GRCh38": uta_chromosome_acs(args.uta_grch38)}
        counts, residual, cited = join_passes(args.pairs_file, args.cdot_pass, args.uta_pass, args.vvta_pass,
                                              uta_acs, diff_writer)
    provider = JSONDataProvider([args.json], seqfetcher=ChainedSeqFetcher(SeqFetcher(), FastaSeqFetcher(args.fasta)))
    classes, other = classify_residual(residual, provider)
    n_no_official = count_no_official_alignment(cited, provider)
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
        "not_current_in_vvta_pct": pct(age["n_not_current_in_vvta"], age["n_version_not_current"]),
        "absent_cdot_pct": pct(age["n_absent_cdot_grch38"], age["n_versioned"]),
        "full_n": n,
        "cdot_resolved_pct": pct(counts["cdot_correct"], n),
        "cdot_no_data": counts["cdot_no_data"],
        "cdot_incorrect": counts["cdot_incorrect"],
        "cdot_error": counts["cdot_error"],
        "uta_resolved_pct": pct(counts["uta_correct"], n),
        "uta_no_data_pct": pct(counts["uta_no_data"], n),
        "cdot_only": counts["cdot_not_uta"],
        "cdot_only_pct": pct(counts["cdot_not_uta"], n),
        "uta_only": counts["uta_only"],
        "vvta_resolved_pct": pct(counts["vvta_correct"], n),
        "vvta_no_data_pct": pct(counts["vvta_no_data"], n),
        "cdot_not_vvta": counts["cdot_not_vvta"],
        "vvta_only": counts["vvta_only"],
        "rescued_by_fix": counts["rescued_by_fix"],
        "regressions": counts["regressions"],
        "residual_n": len(residual),
        "residual_pct": pct(len(residual), n),
        "n_no_official_alignment": n_no_official,
        "no_official_alignment_pct": pct(n_no_official, n),
        "uta_missed_2024_2025_n": counts["uta_missed_2024_2025_n"],
        **{f"uta_missed_2024_2025_{where}_pct": pct(counts[f"uta_missed_2024_2025_{where}"],
                                                     counts["uta_missed_2024_2025_n"])
           for where in ("grch38", "grch37_only", "no_chrom")},
    }
    for era in [*ERAS, "recent"]:
        era_n = counts[f"era_{era}_n"]
        facts[f"era_{era}_n"] = era_n
        facts[f"era_{era}_cdot_pct"] = pct(counts[f"era_{era}_cdot"], era_n)
        facts[f"era_{era}_uta_pct"] = pct(counts[f"era_{era}_uta"], era_n)
        facts[f"era_{era}_vvta_pct"] = pct(counts[f"era_{era}_vvta"], era_n)
    FACTS.write(args.out, facts)
    write_pass_provenance(args.out, args.cdot_pass, args.uta_pass, args.vvta_pass, clinvar=args.clinvar)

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
            by_year[f"y{year}_vvta_pct"] = pct(counts[f"y{year}_vvta"], year_n)
        FACTS.write(args.by_year_out, by_year)

    print(facts)
    print({c: classes[c] for c in RESIDUAL_CLASSES}, "other:", dict(other))
    print(f"Written: {args.out}, {args.residual_out}")


if __name__ == "__main__":
    main()
