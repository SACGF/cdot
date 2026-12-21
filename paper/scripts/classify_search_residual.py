#!/usr/bin/env python3
"""First pass of the Table S6 classification: give a class to each search query that still
fails to parse after clean_hgvs(), where a simple rule decides it.

The corpus is private (cdot_private `combined_search_hgvs.csv`, column `hgvs`). The
worksheet is written beside it: one row per unique failing string, with
`rule_class` and `rule` filled in where a rule fires, and the rows with no rule first. Classes
typed by hand go in the `hand_class` column (one of CLASSES, or NON_HGVS to leave the query
out of the counts), which a re-run keeps. Where both are set the rule's class is counted, and
the rows where they differ are printed. Only the counts go into the facts.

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
# A position that may be unknown ("?", "68-?"), and a range end that may be uncertain ("(67+1_68-1)")
UNKNOWN_POS = rf"(?:[-*]?\d+(?:[+-](?:\d+|\?))?|\?|\*)"
UNCERTAIN_END = rf"(?:{UNKNOWN_POS}|\({UNKNOWN_POS}(?:_{UNKNOWN_POS})?\))"
ACCESSION = r"(?:N[MRCG]_\d+(?:\.\d+)?|ENST\d+(?:\.\d+)?|LRG_\d+(?:t\d+)?)"
REFERENCE = rf"(?:{ACCESSION}(?:\([A-Za-z0-9-]+\))?|[A-Za-z][A-Za-z0-9-]*)"
EDIT_PREFIX = "d|de|deli|delin|delins|du|i|in|ins"
VALID_REFERENCE = "NM_000059.4"
# The classes of Table S6, and NON_HGVS for a query typed by hand as not HGVS, which is left out
CLASSES = ["Truncated", "No reference", "Edit syntax", "Grammar gap", "Bad accession",
           "Concatenated", "Insertion (length only)", "Wrong character", "Brackets",
           "Other"]
NON_HGVS = "Non-HGVS"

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


# What a mistyped character should have been. Punctuation only, so that a missing position or
# base is not made up
PUNCTUATION = "._:>-+()[];"


def wrong_character(s):
    """ The rule if changing, removing or adding one character makes s parse, else "" """
    for i in range(len(s) + 1):
        if i < len(s) and parses(s[:i] + s[i + 1:]):
            return "one character extra"
        for c in PUNCTUATION:
            if i < len(s) and c != s[i] and parses(s[:i] + c + s[i + 1:]):
                return "one character wrong"
            if parses(s[:i] + c + s[i:]):
                return "one character missing"
    return ""


def classify(s):
    """ (class, rule) for a cleaned string, or ("", "") to leave it for classification by hand """
    cls, rule = classify_by_shape(s)
    # Brackets in the variant (not round a gene symbol) that are unbalanced or not needed
    kind = re.search(r":[cgmnr]\.", s)
    if not rule and kind and parses(s[:kind.end()] + re.sub(r"[()\[\]]", "", s[kind.end():])):
        cls, rule = "Brackets", "parses without the brackets"
    if not rule and (rule := wrong_character(s)):
        cls = "Wrong character"
    return cls, rule


def classify_by_shape(s):
    """ (class, rule) from the shape of the string, or ("", "") """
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
            ref = m.group(1)
            # Something in front of the accession, a protein description, or a genomic position
            if (re.search(rf"[^(]{ACCESSION}", ref) or re.search(r"p\.[A-Z]", ref)
                    or re.fullmatch(r"(?:(?:chr)?(?:\d{1,2}|X|Y|MT?):)?\d+", ref)):
                return "Concatenated", "something before a variant that parses"
            return "Bad accession", "parses with a valid reference"
        return "", ""

    body = m.group(3)
    if re.fullmatch(rf"[\d+\-*_()?]*(?:[ACGT]+>?|{EDIT_PREFIX})?", body):
        return "Truncated", "no complete edit"
    interval = rf"{POS}(?:_{POS})?"
    if re.fullmatch(rf"{interval}(?:del\d*)?ins\(?\d+\)?", body):
        return "Insertion (length only)", "ins and a number"
    if re.fullmatch(rf"{UNCERTAIN_END}_{UNCERTAIN_END}(?:del|dup)", body) and re.search(r"[?(]", body):
        return "Grammar gap", "uncertain range"
    if re.fullmatch(r"\[[^\[\]]+\]", body):
        return "Grammar gap", "allele"
    if re.fullmatch(rf"{interval}[ACGT]+\[\d+\]", body):
        return "Grammar gap", "repeat"
    if re.fullmatch(rf"{interval}(?:del)?ins\[[^\[\]]+\]", body):
        return "Grammar gap", "complex insertion"
    if re.fullmatch(rf"{interval}(?:del)?ins{POS}_{POS}", body):
        return "Grammar gap", "insertion of a range"

    if re.fullmatch(rf"{interval}[ACGT]+>[ACGT]+", body):
        return "Edit syntax", "substitution of more than one base"
    if re.fullmatch(rf"{POS}(?:[ACGT]<[ACGT]|>[ACGT])", body):
        return "Edit syntax", "substitution without a reference base or a >"
    if re.fullmatch(r"[ACGT]\d+[ACGT]", body):
        return "Edit syntax", "base before the position"
    if re.fullmatch(rf"{interval}[A-Za-z]+", body):
        return "Edit syntax", "not an edit"

    # A complete variant with something after it: punctuation, another variant, or characters
    # that are not more of the same edit
    for i in range(len(s) - 1, m.start(3), -1):
        if parses(s[:i]):
            tail = s[i:]
            if re.search(r"^[^A-Za-z0-9]|[cgmn]\.[-*\d]", tail) or not re.search(r">|del|ins|dup|inv|^[ACGT]+$", tail):
                return "Concatenated", "a prefix parses"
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
            by_hand = {r["hgvs"]: r["hand_class"] for r in csv.DictReader(f) if r["hand_class"]}

    queries = Counter()
    with open(args.corpus, newline="") as f:
        for r in csv.DictReader(f):
            queries[r["hgvs"]] += 1

    n = Counter()
    unknown = Counter()
    differ = []
    rows = []
    for string, count in queries.items():
        if parses(string):
            continue
        cleaned, _ = clean_hgvs(string)
        if parses(cleaned):
            continue
        rule_class, rule = classify(cleaned)
        hand_class = by_hand.get(string, "")
        rows.append([string, cleaned, count, parse_error(cleaned), hand_class, rule_class, rule])
        if hand_class and rule:
            n["compared"] += 1
            if hand_class != rule_class:
                differ.append((hand_class, rule_class, rule, cleaned))
        cls = NON_HGVS if hand_class == NON_HGVS else rule_class or hand_class
        if cls == NON_HGVS:
            n["nonhgvs_n"] += count
            continue
        if cls and cls not in CLASSES:
            unknown[cls] += 1
        who = "rule" if rule else "hand"
        n[f"{who}_n"] += count
        n[f"{who}_strings_n"] += 1
        if not cls:
            n["unclassified"] += 1

    # The rows to classify by hand first
    rows.sort(key=lambda row: bool(row[6]))
    with open(args.worksheet, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["hgvs", "cleaned", "queries", "parse_error", "hand_class", "rule_class", "rule"])
        w.writerows(rows)

    facts = {
        "failing_n": n["rule_n"] + n["hand_n"],
        "rule_n": n["rule_n"],
        "rule_pct": round(100 * n["rule_n"] / (n["rule_n"] + n["hand_n"]), 1),
        "hand_n": n["hand_n"],
        "hand_strings_n": n["hand_strings_n"],
    }
    for field, value in facts.items():
        print(f"{field}: {value}")
    print(f"left out as {NON_HGVS}: {n['nonhgvs_n']} queries")
    print(f"strings a rule classified: {n['rule_strings_n']}")
    print(f"strings still to classify by hand: {n['unclassified']}")
    print("classes:", ", ".join(CLASSES + [NON_HGVS]))
    print(f"hand and rule classes agree on {n['compared'] - len(differ)} of {n['compared']} strings with both")
    for hand_class, rule_class, rule, cleaned in sorted(differ):
        print(f"  hand {hand_class!r}, rule {rule_class!r} ({rule}): {cleaned}")
    for cls, count in unknown.items():
        print(f"WARNING: {count} strings have a class that is not one of these: {cls!r}")
    if args.facts_out:
        FACTS.write(args.facts_out, facts)


if __name__ == "__main__":
    main()
