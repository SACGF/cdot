#!/usr/bin/env python3
"""First pass of the Table S6 classification: give a class to each search query that still
fails to parse after clean_hgvs(), where a simple rule decides it.

The corpus is private (cdot_private `combined_search_hgvs.csv`, column `hgvs`). The
worksheet is written beside it: one row per unique failing string, with `class` and `rule`
filled in where a rule fires. Rows with no `rule` are classified by hand in the `class`
column, and a re-run keeps what has been typed there. Only the counts go into the facts.

    python paper/scripts/classify_search_residual.py ../cdot_private/combined_search_hgvs.csv \\
        --worksheet ../cdot_private/residual_to_classify.csv \\
        --facts-out output/facts/search_residual.csv
"""
import argparse
import csv
import re
from collections import Counter
from pathlib import Path

import hgvs.parser

from cdot.hgvs.clean import clean_hgvs
from facts_io import FACTS

POS = r"[-*]?\d+(?:[+-]\d+)?"
UNCERTAIN_RANGE = rf"\({POS}_{POS}\)".replace(r"\d+", r"(?:\d+|\?)")
ACCESSION = r"(?:N[MRCG]_\d+\.\d+|ENST\d+\.\d+|LRG_\d+(?:t\d+)?)"
REFERENCE = rf"(?:{ACCESSION}(?:\([A-Za-z0-9-]+\))?|[A-Za-z][A-Za-z0-9-]*)"
EDIT_PREFIX = "d|de|deli|delin|delins|du|i|in|ins"
VALID_REFERENCE = "NM_000059.4"

_parser = hgvs.parser.Parser()
_parses = {}


def parses(s):
    if s not in _parses:
        try:
            _parser.parse_hgvs_variant(s)
            _parses[s] = True
        except Exception:
            _parses[s] = False
    return _parses[s]


def parse_error(s):
    """ The parser's message with the position taken out, so that strings group by it """
    try:
        _parser.parse_hgvs_variant(s)
        return ""
    except Exception as e:
        msg = str(e).replace("\n", " ").strip()
    msg = re.sub(r"^.*?: (char \d+:)", r"\1", msg)
    return re.sub(r"char \d+", "char N", msg)


def classify(s):
    """ (class, rule) for a cleaned string, or ("", "") to leave it for classification by hand """
    if re.match(r"[cgmnpr]\.", s, re.IGNORECASE):
        return "No reference", "starts with the kind"
    if re.fullmatch(rf"{REFERENCE}:?[cgmnr]?", s):
        return "Truncated", "reference only"

    m = re.fullmatch(rf"({REFERENCE}):([cgmnr])\.(.*)", s)
    if not m:
        m = re.fullmatch(r"(.{0,30}?)[:;,.]?([cgmnr])\.(.+)", s)
        if m and not re.search(r"[A-Za-z0-9]", m.group(1)):
            return "No reference", "starts with the kind"
        # The reference is what is wrong if the same variant parses on a good one
        if m and parses(f"{VALID_REFERENCE}:{m.group(2)}.{m.group(3)}"):
            return "Bad accession", "parses with a valid reference"
        return "", ""

    body = m.group(3)
    if re.fullmatch(rf"[\d+\-*_()?]*(?:[ACGT]+>?|{EDIT_PREFIX})?", body):
        return "Truncated", "no complete edit"
    if re.fullmatch(rf"{POS}(?:_{POS})?(?:del)?ins\(?\d+\)?", body):
        return "Insertion (length only)", "ins and a number"
    if re.fullmatch(rf"{UNCERTAIN_RANGE}_{UNCERTAIN_RANGE}(?:del|dup)", body):
        return "Grammar gap", "uncertain range"
    if re.fullmatch(r"\[[^\[\]]+;[^\[\]]+\]", body):
        return "Grammar gap", "allele"
    if re.fullmatch(rf"{POS}[ACGT]+\[\d+\]", body):
        return "Grammar gap", "repeat"

    # A complete variant followed by punctuation, or by another variant
    for i in range(len(s) - 1, m.start(3), -1):
        if parses(s[:i]):
            if re.match(rf"[^A-Za-z0-9]|(?:{REFERENCE}:)?[cgmn]\.\d", s[i:]):
                return "Trailing / concatenated", "a prefix parses"
            break
    return "", ""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("corpus", help="CSV of the search queries, with an hgvs column")
    ap.add_argument("--worksheet", required=True, help="CSV to write, and to read the classes typed by hand from")
    ap.add_argument("--facts-out", help="write the search_residual.csv facts here")
    args = ap.parse_args()

    by_hand = {}
    if Path(args.worksheet).exists():
        with open(args.worksheet, newline="") as f:
            by_hand = {r["hgvs"]: r["class"] for r in csv.DictReader(f) if not r["rule"]}

    queries = Counter()
    with open(args.corpus, newline="") as f:
        for r in csv.DictReader(f):
            queries[r["hgvs"]] += 1

    n = Counter()
    with open(args.worksheet, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["hgvs", "cleaned", "queries", "parse_error", "class", "rule"])
        for string, count in queries.items():
            if parses(string):
                continue
            cleaned, _ = clean_hgvs(string)
            if parses(cleaned):
                continue
            cls, rule = classify(cleaned)
            who = "rule" if rule else "hand"
            cls = cls or by_hand.get(string, "")
            w.writerow([string, cleaned, count, parse_error(cleaned), cls, rule])
            n[f"{who}_n"] += count
            n[f"{who}_strings_n"] += 1
            if not cls:
                n["unclassified"] += 1

    facts = {
        "failing_n": n["rule_n"] + n["hand_n"],
        "rule_n": n["rule_n"],
        "rule_pct": round(100 * n["rule_n"] / (n["rule_n"] + n["hand_n"]), 1),
        "hand_n": n["hand_n"],
        "hand_strings_n": n["hand_strings_n"],
    }
    for field, value in facts.items():
        print(f"{field}: {value}")
    print(f"strings a rule classified: {n['rule_strings_n']}")
    print(f"strings still to classify by hand: {n['unclassified']}")
    if args.facts_out:
        FACTS.write(args.facts_out, facts)


if __name__ == "__main__":
    main()
