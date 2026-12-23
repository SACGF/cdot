#!/usr/bin/env python3
"""Empirical ClinVar validation of safe transcript-version substitution (R5b).

compute_version_stability.py (R5) proves *structurally* that a version bump is
coordinate-preserving iff the version's intrinsic CDS structure is unchanged. This
script is the empirical complement: take every real ClinVar variant where another
version of its transcript exists and the safety check (is_version_substitution_safe_by_accession)
calls the V->W substitution safe, resolve the variant under W, and confirm the
genomic coordinate is byte-identical to resolving it under V. The structural Tier-1
claim then becomes an observed zero-error rate, the strongest reviewer defence of
the safe-version-fallback feature.

Consumes the per-variant table from resolve_clinvar_pass.py (paper infra A1): its
`converted_g` IS the under-V resolution (so V is not re-resolved here), and `tx` /
`version` give the candidate. For each safe W != V we resolve the same variant under
W and compare to that stored V coordinate. A VCF-format pass table (``converted_g`` is
``chrom-pos-ref-alt``) is compared as a VCF tuple via Babelfish, a g.HGVS-string table
as a g.HGVS string.

Headline fact: N safe substitutions tested, K coordinate changes (expect K = 0).
Any K > 0 is a real bug in the safety check to chase. Written to
output/facts/version_safety_validation.csv. The benchmark's degraded `absent_version`
mode forces fallbacks but does NOT isolate the safe-identified subset, so it cannot
make this claim; this script can.

Use the SAME provider/build that built the A1 table, so `converted_g` (the V side)
and the W resolution are produced identically.

Per AGENTS.md: never run against full datasets in development. Verify the logic
with a small table from tests/test_data/clinvar_hgvs/; the headline is a dedicated
run over the full-ClinVar A1 table.

Safe substitutions that do not resolve under W have no coordinate to compare. They are
counted (n_unresolved_under_w) and written to --unresolved-out with their failure bucket.

Usage:
    python paper/scripts/validate_safe_versions.py \
        output/clinvar_pass/refseq.csv --rest \
        --out output/facts/version_safety_validation.csv
"""
import argparse
import csv
import gc
import itertools
import logging
import multiprocessing
import re
import sys
from collections import Counter
from pathlib import Path

import hgvs.parser
from hgvs.assemblymapper import AssemblyMapper
from hgvs.extras.babelfish import Babelfish

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_resolution import build_provider, classify, classify_vcf  # noqa: E402
from cdot.hgvs.gene_hgvs import _cited_position  # noqa: E402
from cdot.hgvs.version_safety import is_version_substitution_safe_by_accession  # noqa: E402
from facts_io import FACTS  # noqa: E402
from vibepaper.provenance import write_provenance  # noqa: E402


def under_version(c_hgvs, tx, w):
    """Rewrite c_hgvs to cite version w of tx (keeps the c./n. body unchanged)."""
    rest = c_hgvs.split(":", 1)[1]
    return f"{tx}.{w}:{rest}"


AGG_KEYS = ("variants_with_alt", "safe_subs", "unsafe_subs",
            "resolved_under_w", "coordinate_changes", "unresolved_under_w")


def refusal_kind(reason):
    """The check's reason for a refusal with its numbers replaced by N, so that reasons
    which differ only in a version or a length count together ("5'UTR" keeps its 5)."""
    return re.sub(r"\d+(?!')", "N", reason)


def build_validator(args, vcf_table):
    """Return (validate, label). validate(rows) takes (tx, version, converted_g, c_hgvs)
    rows of the pass table and returns (counts, coordinate changes, unresolved, refusals
    by kind of reason)."""
    provider, label = build_provider(args)
    if not hasattr(provider, "get_tx_versions"):
        sys.exit(f"provider {label} cannot enumerate transcript versions")
    am = AssemblyMapper(provider, assembly_name=args.build, alt_aln_method="splign",
                        replace_reference=False)
    hp = hgvs.parser.Parser()
    bf = Babelfish(provider, args.build) if vcf_table else None

    versions_cache = {}

    def tx_versions(tx):
        if tx not in versions_cache:
            try:
                versions_cache[tx] = provider.get_tx_versions(tx, args.build)
            except Exception as e:  # noqa: BLE001
                logging.debug("get_tx_versions(%s): %s", tx, e)
                versions_cache[tx] = []
        return versions_cache[tx]

    def validate(rows):
        agg = dict.fromkeys(AGG_KEYS, 0)
        changes = []
        unresolved = []
        refusals = Counter()
        for tx, version, v_coord, c_hgvs in rows:
            v = int(version)
            others = [w for w in tx_versions(tx) if w != v]
            if not others:
                continue
            agg["variants_with_alt"] += 1
            cited_position = _cited_position(c_hgvs)
            for w in others:
                safe, reason = is_version_substitution_safe_by_accession(
                    provider, f"{tx}.{v}", f"{tx}.{w}", args.build, cited_position=cited_position)
                if not safe:
                    agg["unsafe_subs"] += 1
                    refusals[refusal_kind(reason)] += 1
                    continue
                agg["safe_subs"] += 1
                # V side reused from the table; resolve only the W side and compare.
                c_w = under_version(c_hgvs, tx, w)
                if bf:
                    bucket, w_coord = classify_vcf(am, hp, bf, v_coord.split("-", 3), c_w)
                else:
                    bucket, w_coord = classify(am, hp, v_coord, c_w)
                if w_coord is None:
                    agg["unresolved_under_w"] += 1
                    unresolved.append((tx, v, w, c_w, v_coord, bucket))
                    continue
                agg["resolved_under_w"] += 1
                if bucket != "correct":  # classify scores against v_coord, so != correct means moved
                    agg["coordinate_changes"] += 1
                    changes.append((tx, v, w, v_coord, w_coord))
        return agg, changes, unresolved, refusals

    return validate, label


# Pass table rows per task of a worker pool. Results come back in input order.
CHUNK_SIZE = 2000
_worker_validate = None


def _validate_chunk(rows):
    return _worker_validate(rows)


def iter_resolved(path):
    """(tx, version, converted_g, c_hgvs) of the pass table rows cdot resolved under the
    cited version V (converted_g is the V coordinate), with a version to substitute around.
    Streamed, so the table is never held in memory."""
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            if (row["bucket"] in ("correct", "incorrect") and row["converted_g"]
                    and row["version"] and row["tx"]):
                yield row["tx"], row["version"], row["converted_g"], row["c_hgvs"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", help="A1 per-variant table (resolve_clinvar_pass.py output)")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--rest", action="store_true", help="cdot REST (default)")
    g.add_argument("--rest-insecure", action="store_true")
    g.add_argument("--json", help="cdot JSON.gz file")
    g.add_argument("--uta", action="store_true")
    ap.add_argument("--build", default="GRCh38")
    ap.add_argument("--fasta", nargs="+", help="genome FASTA(s) for local sequence fetching")
    ap.add_argument("--out", default="output/facts/version_safety_validation.csv")
    ap.add_argument("--unresolved-out", default="output/version_safety_unresolved.csv",
                    help="safe substitutions that did not resolve under the substitute version")
    ap.add_argument("--refusals-out", default="output/version_safety_refusals.csv",
                    help="how many substitutions the check refused, by kind of reason")
    ap.add_argument("--show-changes", action="store_true",
                    help="print every coordinate change (each is a safety-check bug)")
    ap.add_argument("--workers", type=int, default=1,
                    help="processes to resolve with")
    ap.add_argument("--debug", action="store_true")
    args = ap.parse_args()
    logging.basicConfig(level=logging.DEBUG if args.debug else logging.WARNING)
    args.replace_reference = False  # build_provider reads this

    first = next(iter_resolved(args.results), None)
    vcf_table = first is not None and not first[2].startswith("NC_")
    records = iter_resolved(args.results)
    validate, label = build_validator(args, vcf_table)
    if args.workers > 1:
        # The workers are forked, so they share the memory of the provider.
        global _worker_validate
        _worker_validate = validate
        gc.freeze()  # keeps the collector from writing to the shared pages
        pool = multiprocessing.get_context("fork").Pool(args.workers)
        results = pool.imap(_validate_chunk, itertools.batched(records, CHUNK_SIZE))
    else:
        results = [validate(records)]

    agg = dict.fromkeys(AGG_KEYS, 0)
    changes = []
    unresolved = []
    refusals = Counter()
    for chunk_agg, chunk_changes, chunk_unresolved, chunk_refusals in results:
        for key, n in chunk_agg.items():
            agg[key] += n
        changes += chunk_changes
        unresolved += chunk_unresolved
        refusals += chunk_refusals
    if args.show_changes:
        for tx, v, w, v_coord, w_coord in changes:
            print(f"  CHANGE {tx} .{v}->.{w}: V={v_coord}  W={w_coord}")

    n_potential = agg["safe_subs"] + agg["unsafe_subs"]
    facts = {
        "n_variants_with_alt_version": agg["variants_with_alt"],
        "n_potential_substitutions":   n_potential,
        "n_safe_substitutions":        agg["safe_subs"],
        "n_unsafe_substitutions":      agg["unsafe_subs"],
        "unsafe_substitutions_pct":    round(100 * agg["unsafe_subs"] / n_potential, 1) if n_potential else 0.0,
        "n_resolved_under_w":          agg["resolved_under_w"],
        "n_coordinate_changes":        agg["coordinate_changes"],
        "n_unresolved_under_w":        agg["unresolved_under_w"],
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    FACTS.write(out, facts)
    write_provenance(out, tools=["cdot"])
    with open(args.unresolved_out, "w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["tx", "version", "substitute_version", "c_hgvs_substituted",
                         "coord_cited_version", "bucket"])
        writer.writerows(unresolved)
    with open(args.refusals_out, "w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["reason", "n_substitutions"])
        writer.writerows(sorted(refusals.items(), key=lambda kv: (-kv[1], kv[0])))

    print(f"  provider              : {label}")
    print(f"  variants w/ alt version: {agg['variants_with_alt']}")
    print(f"  safe substitutions     : {agg['safe_subs']}  (tested)")
    print(f"  unsafe (skipped)       : {agg['unsafe_subs']}")
    for reason, n in refusals.most_common():
        print(f"      {n:>9}  {reason}")
    print(f"  resolved under W       : {agg['resolved_under_w']}")
    print(f"  unresolved under W     : {agg['unresolved_under_w']}  (not a coord change)")
    print(f"  COORDINATE CHANGES (K) : {agg['coordinate_changes']}  (expect 0)")
    if changes:
        print("  !! safe substitutions that moved the coordinate (safety-check bugs):")
        for tx, v, w, vc, wc in changes[:20]:
            print(f"     {tx} .{v}->.{w}: {vc} -> {wc}")
    print(f"  Written: {out}, {args.unresolved_out}, {args.refusals_out}")


if __name__ == "__main__":
    main()
