#!/usr/bin/env python3
"""Single ClinVar resolution pass -> one per-variant results table (paper infra A1).

Several paper analyses each walk all of ClinVar and re-resolve the same (g.HGVS,
c.HGVS) pairs (benchmark_resolution.py, the planned R5b safe-version validation,
the R6 genomic-mismatch categorisation, the clinvar.csv aggregate). Resolving is
the slow part (one c_to_g per variant), so doing it once and writing the result
table that every downstream consumes is both faster and guarantees the sections
cannot drift out of sync.

This script does exactly one resolution pass and emits a per-variant table with:

    g_hgvs        ground-truth genomic HGVS (ClinVar CLNHGVS)
    c_hgvs        input transcript HGVS (as given)
    tx            transcript accession base (e.g. NM_000059), version stripped
    version       transcript version as an int (e.g. 4), or empty if versionless
    bucket        correct | incorrect | no_data | error
    converted_g   cdot's c_to_g output, or empty if it could not convert
    fix_codes     ';'-joined HGVSFix codes clean_hgvs_with_transcripts() would apply (empty on clean
                  input); only populated with --with-fixes (off by default)
    fixed_bucket  bucket of the clean_hgvs_with_transcripts()-cleaned string, scored the same way
                  (equals bucket when clean_hgvs_with_transcripts changes nothing); only populated
                  with --with-fixes

bucket is the BASELINE resolution of the c.HGVS exactly as given (no cleaning, no
version bump), scored against g_hgvs. That is what R5b (does a safe version bump
preserve converted_g?) and R6 (re-normalise the incorrect bucket) both build on.
fix_codes and fixed_bucket are recorded alongside so a recovery analysis can
attribute rescues (bucket != correct, fixed_bucket == correct) without a second
pass.

The versions the pass ran with (cdot client and data release, or UTA schema, and hgvs)
are written beside the table as ``<out stem>.provenance.json``; the scripts that compute
facts from the table pass them on.

Provider is pluggable (shared with benchmark_resolution.py): defaults to cdot REST
so it runs with no local data; pass --json a cdot release for the offline run.

Per AGENTS.md: never run against full datasets in development. Verify with the
committed pairs in tests/test_data/clinvar_hgvs/; the full pass is a dedicated run.

Usage:
    # quick: REST over the committed test pairs
    python paper/scripts/resolve_clinvar_pass.py \
        tests/test_data/clinvar_hgvs/clinvar_hgvs_100.tsv --rest \
        --out output/clinvar_pass/refseq_100.csv

    # offline over a downloaded release (fast, no network)
    python paper/scripts/resolve_clinvar_pass.py pairs.tsv \
        --json cdot.refseq.grch38.json.gz --fasta GRCh38.fa \
        --out output/clinvar_pass/refseq.csv

Input file: TSV with two columns  g.HGVS <TAB> c.HGVS  (one variant per line).
"""
import argparse
import csv
import gc
import itertools
import logging
import multiprocessing
import os
import re
import sys
import time
from pathlib import Path

import hgvs.parser
from hgvs.assemblymapper import AssemblyMapper
from vibepaper.provenance import write_provenance

# Reuse the provider construction, pair loader and classifier from the sibling
# benchmark script so the two stay in lock-step (same buckets, same provider flags).
sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_resolution import (  # noqa: E402
    build_provider, build_seqfetcher, classify, classify_vcf, set_seqfetcher,
    is_vcf_pairs, iter_pairs, iter_vcf_pairs,
)

import cdot  # noqa: E402
from cdot.hgvs.clean import HGVSFixSeverity, VersionStrategy  # noqa: E402
from cdot.hgvs.gene_hgvs import clean_hgvs_with_transcripts  # noqa: E402


# Accession base + version from "NM_000059.4:c.123A>T" (version optional).
_TX_VERSION = re.compile(r"^([A-Za-z]+_?\d+)(?:\.(\d+))?:")


def parse_tx_version(c_hgvs):
    """Return (tx_base, version_int_or_None) for a transcript HGVS string."""
    m = _TX_VERSION.match(c_hgvs)
    if not m:
        return "", None
    return m.group(1), (int(m.group(2)) if m.group(2) else None)


def run_fix(provider, build, c_hgvs, version_fallback):
    """Return (fixed_string, ';'-joined WARNING-level HGVSFix codes) from
    clean_hgvs_with_transcripts() (codes empty when nothing fires, e.g. already-clean input)."""
    try:
        fixed, fixes = clean_hgvs_with_transcripts(c_hgvs, provider, build, version_fallback=version_fallback)
    except Exception as e:  # noqa: BLE001 - keep the pass going
        logging.debug("clean_hgvs_with_transcripts error on %s: %s", c_hgvs, e)
        return c_hgvs, ""
    return fixed, ";".join(f.code.name for f in fixes if f.severity == HGVSFixSeverity.WARNING)


def pass_tools(args, provider):
    """The versions this pass ran with, for the provenance sidecar beside its table."""
    tools = {"hgvs": None}
    if args.uta:
        schema = os.environ.get("UTA_DB_URL", "").rsplit("/", 1)[-1] or "public"
        tools["vvta" if schema.startswith("vvta") else "uta"] = schema
    else:
        tools["cdot"] = cdot.__version__
        if data_version := getattr(provider, "cdot_data_version", None):
            tools["cdot_data"] = ".".join(str(v) for v in data_version)
    return tools


FIELDNAMES = ["g_hgvs", "c_hgvs", "tx", "version", "bucket", "converted_g",
              "fix_codes", "fixed_bucket"]


def _row(g_hgvs, c_hgvs, bucket, converted, fix_codes, fixed_bucket):
    tx, version = parse_tx_version(c_hgvs)
    return {
        "g_hgvs": g_hgvs,
        "c_hgvs": c_hgvs,
        "tx": tx,
        "version": version if version is not None else "",
        "bucket": bucket,
        "converted_g": converted if converted is not None else "",
        "fix_codes": fix_codes,
        "fixed_bucket": fixed_bucket,
    }


def gen_rows(am, hp, provider, build, pairs, with_fixes, version_fallback):
    """Yield one result row per (g.HGVS, c.HGVS) pair (g.HGVS-string scoring)."""
    for g_hgvs, c_hgvs in pairs:
        bucket, converted = classify(am, hp, g_hgvs, c_hgvs)
        fix_codes = fixed_bucket = ""
        if with_fixes:
            fixed, fix_codes = run_fix(provider, build, c_hgvs, version_fallback)
            fixed_bucket = bucket if fixed == c_hgvs else classify(am, hp, g_hgvs, fixed)[0]
        yield _row(g_hgvs, c_hgvs, bucket, converted, fix_codes, fixed_bucket)


def gen_rows_vcf(am, hp, bf, provider, build, vcf_pairs, with_fixes, version_fallback):
    """Yield one result row per VCF pair: scores cdot's c_to_g as a VCF tuple against
    the ClinVar VCF ground truth (representation-robust; handles repeat/identity HGVS).
    g_hgvs holds the reference CLNHGVS, converted_g holds cdot's VCF call (chrom-pos-ref-alt)."""
    for gt, g_hgvs, c_hgvs in vcf_pairs:
        bucket, converted = classify_vcf(am, hp, bf, gt, c_hgvs)
        fix_codes = fixed_bucket = ""
        if with_fixes:
            fixed, fix_codes = run_fix(provider, build, c_hgvs, version_fallback)
            fixed_bucket = bucket if fixed == c_hgvs else classify_vcf(am, hp, bf, gt, fixed)[0]
        yield _row(g_hgvs, c_hgvs, bucket, converted, fix_codes, fixed_bucket)


def build_resolver(args, vcf_mode):
    """Return (resolve, provider, label). resolve(pairs) yields one result row per pair."""
    provider, label = build_provider(args)
    am = AssemblyMapper(provider, assembly_name=args.build, alt_aln_method="splign",
                        replace_reference=args.replace_reference)
    hp = hgvs.parser.Parser()
    strategy = VersionStrategy.UP_THEN_DOWN
    if vcf_mode:
        from hgvs.extras.babelfish import Babelfish
        bf = Babelfish(provider, args.build)

        def resolve(pairs):
            return gen_rows_vcf(am, hp, bf, provider, args.build, pairs, args.with_fixes, strategy)
    else:
        def resolve(pairs):
            return gen_rows(am, hp, provider, args.build, pairs, args.with_fixes, strategy)
    return resolve, provider, label


# Pairs per task of a worker pool. Rows come back in input order, one chunk at a time.
CHUNK_SIZE = 2000
_worker_resolve = None
_worker_provider = None


def _init_worker(args, vcf_mode):
    """A UTA connection and an open SeqRepo cannot be shared across a fork, so each worker
    opens its own."""
    global _worker_resolve
    if args.uta:
        _worker_resolve = build_resolver(args, vcf_mode)[0]
    elif args.seqrepo:
        set_seqfetcher(_worker_provider, build_seqfetcher(args)[0])


def _resolve_chunk(pairs):
    return list(_worker_resolve(pairs))


def gen_rows_parallel(args, vcf_mode, resolve, provider, pairs):
    """The rows of `pairs` in input order, resolved by args.workers processes. The
    workers are forked, so they share the memory of the provider `resolve` has loaded."""
    global _worker_resolve, _worker_provider
    _worker_resolve = resolve
    _worker_provider = provider
    gc.freeze()  # keeps the collector from writing to the shared pages
    with multiprocessing.get_context("fork").Pool(args.workers, _init_worker, (args, vcf_mode)) as pool:
        for rows in pool.imap(_resolve_chunk, itertools.batched(pairs, CHUNK_SIZE)):
            yield from rows


def stream_to_csv(rows, out_path):
    """Write rows (an iterable of dicts) to CSV one at a time; return (counts, total,
    wall_seconds). Holds only one row in memory, so a full-ClinVar pass peaks at the
    provider index, not the whole result set."""
    from collections import Counter
    counts = Counter()
    total = 0
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDNAMES, lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(row)
            counts[row["bucket"]] += 1
            total += 1
    return counts, total, time.perf_counter() - t0


def pct(n, d):
    return f"{100 * n / d:.1f}%" if d else "n/a"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pairs_file", help="TSV: g.HGVS <TAB> c.HGVS")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--rest", action="store_true", help="cdot REST (default)")
    g.add_argument("--rest-insecure", action="store_true")
    g.add_argument("--json", help="cdot JSON.gz file")
    g.add_argument("--uta", action="store_true")
    ap.add_argument("--build", default="GRCh38")
    ap.add_argument("--fasta", nargs="+", help="genome FASTA(s) for local sequence fetching")
    ap.add_argument("--seqrepo", action="store_true",
                    help="read sequence from SeqRepo (HGVS_SEQREPO_DIR) first, and from --fasta "
                         "only what it lacks. --uta always does")
    ap.add_argument("--replace-reference", action="store_true",
                    help="validate ref base (needs a seqfetcher); off = pure coordinate projection")
    ap.add_argument("--with-fixes", dest="with_fixes", action="store_true", default=False,
                    help="also run clean_hgvs_with_transcripts() per variant and record its codes (off by "
                         "default: it doubles the resolution work and fires nothing on "
                         "already-clean ClinVar input)")
    ap.add_argument("--workers", type=int, default=1,
                    help="processes to resolve with. The table is the same for any "
                         "number (a timing run uses 1)")
    ap.add_argument("--out", required=True, help="per-variant results table (.csv; streamed row by row)")
    ap.add_argument("--debug", action="store_true")
    args = ap.parse_args()
    logging.basicConfig(level=logging.DEBUG if args.debug else logging.WARNING)

    if Path(args.out).suffix == ".parquet":
        sys.exit("--out streams to CSV; pass a .csv path (the full pass is too large "
                 "to hold in memory for parquet).")
    vcf_mode = is_vcf_pairs(args.pairs_file)

    t0 = time.perf_counter()
    resolve, provider, label = build_resolver(args, vcf_mode)
    load_time = time.perf_counter() - t0

    compare = "VCF coordinate" if vcf_mode else "g.HGVS string"
    print(f"== ClinVar pass: {label}  |  {args.build}  |  compare={compare}  "
          f"|  with_fixes={args.with_fixes} ==")
    pairs = iter_vcf_pairs(args.pairs_file) if vcf_mode else iter_pairs(args.pairs_file)
    rows = gen_rows_parallel(args, vcf_mode, resolve, provider, pairs) if args.workers > 1 else resolve(pairs)
    counts, total, wall = stream_to_csv(rows, args.out)
    if args.out != "/dev/null":
        write_provenance(args.out, tools=pass_tools(args, provider))

    resolved = counts.get("correct", 0) + counts.get("incorrect", 0)
    print(f"  load_time         : {load_time:.2f}s")
    for b in ("correct", "incorrect", "no_data", "error"):
        print(f"  {b:<17} : {counts.get(b, 0):>5}  ({pct(counts.get(b, 0), total)})")
    print(f"  resolved (any g.) : {resolved:>5}  ({pct(resolved, total)})")
    print(f"  throughput        : {total / wall:.1f} HGVS/s  (wall {wall:.2f}s)")
    print(f"  Written: {args.out}  ({total} rows)")


if __name__ == "__main__":
    main()
