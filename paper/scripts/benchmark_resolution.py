#!/usr/bin/env python3
"""Resolution / recovery / speed benchmark for cdot.

Answers the three paper questions over real ClinVar (g.HGVS, c.HGVS) pairs:

  1. RESOLUTION  - of real c.HGVS, how many convert to the correct genomic coord?
  2. RECOVERY    - how many failing strings does clean_hgvs_with_transcripts() rescue, and via which mode?
  3. SPEED       - throughput (HGVS/s) and provider load time.

Ground truth: the g.HGVS column (from ClinVar CLNHGVS). A c->g conversion is "correct"
if it reproduces that g.HGVS.

Recovery (--recovery) routes every string through the single combined entry point
clean_hgvs_with_transcripts() (clean_hgvs -> resolve_gene_hgvs -> version-bump fallback) and attributes
each rescue to a failure mode by reading the HGVSFix codes it returns. Two passes:
  * as-is    - run clean_hgvs_with_transcripts() on the pairs unchanged; rescues + false-rescues + a
               regression guard. This is the production-mode measurement: on clean
               input nothing fires, so feed messy data to see real per-mode numbers.
  * degraded - degrade each clean pair per mode (inject a formatting error / request
               an absent transcript version), then clean_hgvs_with_transcripts() -> resolve and score
               against ground truth, with a false-rescue count. Exercises the rescue
               path on the (already-clean) committed test data.
Note: the "more transcripts" (coverage) mode is NOT string cleaning - it needs a
provider swap (run with --uta vs cdot and compare no_data), not clean_hgvs_with_transcripts().

Provider is pluggable so we isolate the data-layer contribution (the biocommons engine
is held constant). Defaults to cdot REST (cdotlib.org) so it runs with no local data.

Usage:
    # quick: REST over the committed test pairs
    python paper/scripts/benchmark_resolution.py tests/test_data/clinvar_hgvs/clinvar_hgvs_100.tsv --rest

    # local JSON (after downloading a release json.gz)
    python paper/scripts/benchmark_resolution.py pairs.tsv --json cdot-X.refseq.grch38.json.gz

    # add the unified clean_hgvs_with_transcripts() recovery passes (as-is + degraded)
    python paper/scripts/benchmark_resolution.py pairs.tsv --rest --recovery

Input file: TSV with two columns  g.HGVS <TAB> c.HGVS  (one variant per line).
"""
import argparse
import json
import logging
import os
import re
import time
from pathlib import Path

import hgvs.dataproviders.uta
import hgvs.parser
from hgvs.assemblymapper import AssemblyMapper
from hgvs.dataproviders.seqfetcher import SeqFetcher
from hgvs.exceptions import HGVSDataNotAvailableError, HGVSInvalidVariantError

from cdot.hgvs.dataproviders import ChainedSeqFetcher, FastaSeqFetcher, JSONDataProvider, RESTDataProvider
from cdot.hgvs.clean import HGVSFixCode, HGVSFixSeverity, VersionStrategy
from cdot.hgvs.gene_hgvs import UnsafeVersionPolicy
from cdot.hgvs.gene_hgvs import clean_hgvs_with_transcripts


def build_seqfetcher(args):
    """Return (seqfetcher, label) for the flags. --fasta alone reads everything from the
    genome FASTA (transcripts spliced from their exons). --uta, or --seqrepo, reads from
    biocommons SeqFetcher (SeqRepo when HGVS_SEQREPO_DIR is set, otherwise NCBI over the
    network), and with --fasta as well falls back to the FASTA for what that lacks. With
    none of them the seqfetcher is None and the provider uses its default."""
    fasta = FastaSeqFetcher(*args.fasta) if args.fasta else None
    if not (args.uta or getattr(args, "seqrepo", False)):
        return fasta, "fasta" if fasta else "ncbi"
    seqrepo = SeqFetcher()
    label = "seqrepo" if os.environ.get("HGVS_SEQREPO_DIR") else "ncbi"
    if fasta:
        return ChainedSeqFetcher(seqrepo, fasta), f"{label}+fasta"
    return seqrepo, label


def set_seqfetcher(provider, seqfetcher):
    """Make provider read sequence from seqfetcher. A seqfetcher that splices transcripts
    from the genome reads their exons from the provider, so it is given the provider."""
    if hasattr(seqfetcher, "set_data_provider"):
        seqfetcher.set_data_provider(provider)
    provider.seqfetcher = seqfetcher


def build_provider(args):
    """Return (provider, label). replace_reference is handled by the caller."""
    seqfetcher, seq_label = build_seqfetcher(args)
    if args.uta:
        provider = hgvs.dataproviders.uta.connect()
        set_seqfetcher(provider, seqfetcher)
        uta_url = os.environ.get("UTA_DB_URL", "")
        loc = "local" if ("localhost" in uta_url or "127.0.0.1" in uta_url) else "remote"
        return provider, f"uta_{loc}/{seq_label}"
    if args.json:
        return JSONDataProvider([args.json], seqfetcher=seqfetcher), f"cdot_json({Path(args.json).name})/{seq_label}"
    # default: REST
    return RESTDataProvider(secure=not args.rest_insecure, seqfetcher=seqfetcher), f"cdot_rest(cdotlib.org)/{seq_label}"


_REFSEQ_PREFIXES = ("NM_", "NR_", "XM_", "XR_")


def source_of(c_hgvs):
    """RefSeq vs Ensembl vs other, from the transcript accession in a c./n. HGVS string."""
    tx = c_hgvs.split(":", 1)[0]
    if tx.startswith(_REFSEQ_PREFIXES):
        return "refseq"
    if tx.startswith("ENST"):
        return "ensembl"
    return "other"


def load_pairs(path):
    pairs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) >= 2:
                pairs.append((parts[0], parts[1]))
    return pairs


def classify(am, hp, g_hgvs, c_hgvs):
    """Return (bucket, converted_or_None). buckets: correct/incorrect/no_data/error."""
    try:
        var_c = hp.parse_hgvs_variant(c_hgvs)
        if ":c." in c_hgvs:
            converted = str(am.c_to_g(var_c))
        else:
            converted = str(am.n_to_g(var_c))
    except HGVSDataNotAvailableError:
        return "no_data", None
    except HGVSInvalidVariantError:
        return "error", None
    except Exception as e:  # noqa: BLE001 - benchmark wants to keep going
        logging.debug("error on %s: %s", c_hgvs, e)
        return "error", None
    return ("correct" if converted == g_hgvs else "incorrect"), converted


# --- VCF-coordinate comparison (preferred over g.HGVS string matching) ----------
#
# Comparing the c_to_g result as a VCF tuple (chrom, pos, ref, alt) via biocommons
# Babelfish is representation-robust (3'-shift, equivalent del/dup spellings collapse
# to one form) and is defined even for the ClinVar variants whose CLNHGVS uses
# tandem-repeat ``ref[N]`` or identity ``=`` notation the HGVS parser cannot read -
# the ground truth there comes from the VCF's own CHROM/POS/REF/ALT columns, never
# from parsing the HGVS string.

def normalize_vcf(chrom, pos, ref, alt):
    """Trim a VCF allele to parsimonious form for comparison: (chrom, pos, ref, alt).

    Both Babelfish output and the ClinVar VCF are left-aligned, so trimming the shared
    prefix/suffix (and advancing pos) is enough to make equivalent calls compare equal.
    """
    pos = int(pos)
    ref = (ref or "").upper()
    alt = (alt or "").upper()
    if alt in (".", "", "*") or not ref:  # symbolic / identity: nothing to trim
        return (str(chrom), pos, ref, alt)
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return (str(chrom), pos, ref, alt)


def classify_vcf(am, hp, bf, gt, c_hgvs):
    """VCF-coordinate variant of classify(). ``gt`` is the ground-truth (chrom, pos,
    ref, alt) from the ClinVar VCF; ``bf`` is a biocommons Babelfish for this assembly.
    Returns (bucket, converted_vcf_str_or_None) with the same buckets as classify()."""
    try:
        var_c = hp.parse_hgvs_variant(c_hgvs)
        var_g = am.c_to_g(var_c) if ":c." in c_hgvs else am.n_to_g(var_c)
        chrom, pos, ref, alt, _typ = bf.hgvs_to_vcf(var_g)
        conv = normalize_vcf(chrom, pos, ref, alt)
    except HGVSDataNotAvailableError:
        return "no_data", None
    except HGVSInvalidVariantError:
        return "error", None
    except Exception as e:  # noqa: BLE001 - benchmark wants to keep going
        logging.debug("error on %s: %s", c_hgvs, e)
        return "error", None
    conv_str = "-".join(str(x) for x in conv)
    return ("correct" if conv == normalize_vcf(*gt) else "incorrect"), conv_str


def iter_pairs(path):
    """Stream a legacy 2-column (g.HGVS, c.HGVS) pairs file one record at a time."""
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) >= 2:
                yield parts[0], parts[1]


def iter_vcf_pairs(path):
    """Stream a VCF-format pairs TSV (header ``chrom pos ref alt g_hgvs c_hgvs``) one
    record at a time, yielding ((chrom, pos, ref, alt), g_hgvs, c_hgvs). Streaming so a
    full-ClinVar pass holds only the provider index in RAM, not the whole pair set."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            gt = (f[idx["chrom"]], f[idx["pos"]], f[idx["ref"]], f[idx["alt"]])
            yield gt, f[idx["g_hgvs"]], f[idx["c_hgvs"]]


def load_vcf_pairs(path):
    """Eager list form of :func:`iter_vcf_pairs` (small inputs / tests)."""
    return list(iter_vcf_pairs(path))


def is_vcf_pairs(path):
    """True if the pairs file is the VCF format (detected by its header)."""
    with open(path) as fh:
        return fh.readline().startswith("chrom\t")


def _empty_counts():
    return {"correct": 0, "incorrect": 0, "no_data": 0, "error": 0}


def run_resolution(am, hp, pairs, show_incorrect=False):
    counts = _empty_counts()
    # Per-source (RefSeq vs Ensembl) counts so a single provider run reports how it does
    # on each annotation source. Run for cdot and for UTA and the two by_source blocks are
    # the evidence behind "the cdot-vs-UTA gap is Ensembl" (UTA resolves 0% of ENST) and
    # the RefSeq-parity claim, rather than asserting it.
    by_source = {"refseq": _empty_counts(), "ensembl": _empty_counts(), "other": _empty_counts()}
    times = []
    t0 = time.perf_counter()
    for g_hgvs, c_hgvs in pairs:
        s = time.perf_counter()
        bucket, converted = classify(am, hp, g_hgvs, c_hgvs)
        times.append(time.perf_counter() - s)
        counts[bucket] += 1
        by_source[source_of(c_hgvs)][bucket] += 1
        if show_incorrect and bucket == "incorrect":
            print(f"  INCORRECT {c_hgvs}: expected {g_hgvs} got {converted}")
        if bucket == "no_data":
            logging.debug("no_data: %s", c_hgvs)
    wall = time.perf_counter() - t0
    return counts, by_source, times, wall


def _source_summary(by_source):
    """Compact per-source {n, resolved, resolved_pct, matched, matched_pct, no_data} for facts."""
    out = {}
    for src, c in by_source.items():
        n = sum(c.values())
        if not n:
            continue
        resolved = c["correct"] + c["incorrect"]
        out[src] = {
            "n": n,
            "resolved": resolved, "resolved_pct": round(100 * resolved / n, 1),
            "matched": c["correct"], "matched_pct": round(100 * c["correct"] / n, 1),
            "no_data": c["no_data"], "error": c["error"],
        }
    return out


# ---- unified recovery via clean_hgvs_with_transcripts ------------------------------------------
#
# clean_hgvs_with_transcripts() is the single combined entry point: clean_hgvs -> resolve_gene_hgvs
# -> resolve_transcript_version (version bump). It returns the cleaned string
# plus the list of HGVSFix applied, so we attribute each rescue to a failure
# mode just by reading the fix codes returned — no separate per-mode pipeline.

# WARNING-level fix codes grouped by the failure mode they address.
_VERSION_CODES = {HGVSFixCode.USED_ADJACENT_VERSION}
_GENE_CODES = {HGVSFixCode.RESOLVED_GENE_TO_TRANSCRIPT, HGVSFixCode.UPPERCASED_GENE_SYMBOL}


def _mode_of(code):
    if code in _VERSION_CODES:
        return "version_bump"
    if code in _GENE_CODES:
        return "gene_resolution"
    return "cleaning"  # every other WARNING code is a clean_hgvs() string fix


def _fix_and_classify(am, hp, provider, build, g_hgvs, c_input, version_fallback, **fix_kwargs):
    """Run clean_hgvs_with_transcripts() then resolve. Returns (bucket, fixed_string, modes_fired)."""
    try:
        fixed, fixes = clean_hgvs_with_transcripts(c_input, provider, build, version_fallback=version_fallback,
                                                   **fix_kwargs)
    except Exception as e:  # noqa: BLE001 - benchmark keeps going
        logging.debug("clean_hgvs_with_transcripts error on %s: %s", c_input, e)
        return "error", c_input, set()
    modes = {_mode_of(f.code) for f in fixes if f.severity == HGVSFixSeverity.WARNING}
    bucket, _converted = classify(am, hp, g_hgvs, fixed)
    return bucket, fixed, modes


def run_asis(am, hp, provider, build, pairs, version_fallback):
    """Production-mode pass: run clean_hgvs_with_transcripts() on each pair as-is and read what the
    returned fixes rescued. Also guards against regressions (a string that
    resolved correctly before clean_hgvs_with_transcripts but not after)."""
    agg = {"n": len(pairs), "baseline_correct": 0, "fixed_correct": 0,
           "rescued": 0, "regressed": 0, "false_rescue": 0,
           "by_mode": {}}
    for g_hgvs, c_hgvs in pairs:
        base_bucket, _ = classify(am, hp, g_hgvs, c_hgvs)
        fbucket, _fixed, modes = _fix_and_classify(
            am, hp, provider, build, g_hgvs, c_hgvs, version_fallback)
        if base_bucket == "correct":
            agg["baseline_correct"] += 1
        if fbucket == "correct":
            agg["fixed_correct"] += 1
        for m in modes:
            agg["by_mode"].setdefault(m, {"fired": 0, "rescued": 0, "false_rescue": 0})["fired"] += 1
        if base_bucket != "correct" and fbucket == "correct":
            agg["rescued"] += 1
            for m in modes:
                agg["by_mode"][m]["rescued"] += 1
        if base_bucket == "correct" and fbucket != "correct":
            agg["regressed"] += 1
        if fbucket == "incorrect":
            agg["false_rescue"] += 1
            for m in modes:
                agg["by_mode"][m]["false_rescue"] += 1
    return agg


def _degrade(c_hgvs):
    """Yield (mode, category, degraded_string) — only degradations that keep the
    SAME transcript, so the ground-truth g.HGVS still applies after cleaning."""
    m = re.match(r"([A-Za-z]+_?\d+)\.(\d+):(c\..+)", c_hgvs)
    if not m:
        return
    base, ver, rest = m.group(1), m.group(2), m.group(3)
    tx = f"{base}.{ver}"
    # cleaning — string-formatting damage clean_hgvs() should fully reverse
    yield "cleaning", "whitespace", f"{tx} {rest}"
    yield "cleaning", "lowercase_tx", f"{tx.lower()}:{rest}"
    yield "cleaning", "missing_kind", f"{tx}:{rest[2:]}"   # drop the "c."
    yield "cleaning", "double_colon", f"{tx}::{rest}"
    # version bump — request a version that is (almost certainly) absent, forcing
    # the adjacent-version fallback; correct iff the chosen version reproduces g.
    # The safety check cannot verify a version it has no structure for, so it refuses
    # these; "absent_version_unchecked" substitutes anyway (UnsafeVersionPolicy.SUBSTITUTE).
    yield "version_bump", "absent_version", f"{base}.99:{rest}"
    yield "version_bump", "absent_version_unchecked", f"{base}.99:{rest}"


def run_degraded(am, hp, provider, build, pairs, version_fallback):
    """Exercise the clean_hgvs_with_transcripts() rescue path on (clean) test data by degrading each
    pair per mode, then scoring the cleaned string against the ground-truth g."""
    cats = {}
    for g_hgvs, c_hgvs in pairs:
        for mode, cat, broken in _degrade(c_hgvs):
            d = cats.setdefault((mode, cat),
                                {"n": 0, "resolved": 0, "correct": 0, "false_rescue": 0})
            d["n"] += 1
            fix_kwargs = ({"on_unsafe_version": UnsafeVersionPolicy.SUBSTITUTE}
                          if cat == "absent_version_unchecked" else {})
            bucket, _fixed, _modes = _fix_and_classify(
                am, hp, provider, build, g_hgvs, broken, version_fallback, **fix_kwargs)
            if bucket in ("correct", "incorrect"):
                d["resolved"] += 1
            if bucket == "correct":
                d["correct"] += 1
            elif bucket == "incorrect":
                d["false_rescue"] += 1
    return cats


def pct(n, d):
    return f"{100 * n / d:.1f}%" if d else "n/a"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pairs_file", help="TSV: g.HGVS <TAB> c.HGVS")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--rest", action="store_true", help="cdot REST (default)")
    g.add_argument("--rest-insecure", action="store_true")
    g.add_argument("--json", help="cdot JSON.gz file")
    g.add_argument("--uta", action="store_true")
    ap.add_argument("--build", default="GRCh38")
    ap.add_argument("--fasta", nargs="+", help="genome FASTA(s) for local sequence fetching (avoids remote NCBI)")
    ap.add_argument("--seqrepo", action="store_true",
                    help="read sequence from SeqRepo (HGVS_SEQREPO_DIR) first, and from --fasta "
                         "only what it lacks. --uta always does")
    ap.add_argument("--replace-reference", action="store_true",
                    help="validate ref base (needs a seqfetcher); off = pure coordinate projection")
    ap.add_argument("--prefetch", action="store_true", help="(REST) warm the transcript cache concurrently before resolving")
    ap.add_argument("--prefetch-workers", type=int, default=10)
    ap.add_argument("--recovery", action="store_true", help="also run cleaning + version-bump experiments")
    ap.add_argument("--show-incorrect", action="store_true")
    ap.add_argument("--out", help="write JSON results here")
    ap.add_argument("--version-removal-facts-out", metavar="CSV",
                    help="with --recovery: write the counts of the degraded pass's absent-version "
                         "categories (each cited version replaced by one the data does not hold, with "
                         "the safety check and with substitution forced) as facts")
    ap.add_argument("--debug", action="store_true")
    args = ap.parse_args()
    logging.basicConfig(level=logging.DEBUG if args.debug else logging.WARNING)

    pairs = load_pairs(args.pairs_file)

    t0 = time.perf_counter()
    provider, label = build_provider(args)
    load_time = time.perf_counter() - t0

    am = AssemblyMapper(provider, assembly_name=args.build, alt_aln_method="splign",
                        replace_reference=args.replace_reference)
    hp = hgvs.parser.Parser()

    prefetch_time = None
    if args.prefetch:
        if not hasattr(provider, "prefetch"):
            print(f"  (provider {label} has no prefetch(); ignoring --prefetch)")
        else:
            tx_acs = sorted({c.split(":", 1)[0] for _g, c in pairs if ":" in c})
            t0 = time.perf_counter()
            n = provider.prefetch(tx_acs, max_workers=args.prefetch_workers)
            prefetch_time = time.perf_counter() - t0
            print(f"  prefetched {n}/{len(tx_acs)} transcripts in {prefetch_time:.2f}s "
                  f"({args.prefetch_workers} workers)")

    print(f"== Resolution: {label}  |  {len(pairs)} pairs  |  {args.build}  "
          f"|  replace_reference={args.replace_reference} ==")
    counts, by_source, times, wall = run_resolution(am, hp, pairs, args.show_incorrect)
    resolved = counts["correct"] + counts["incorrect"]
    total = len(pairs)
    print(f"  load_time         : {load_time:.2f}s")
    print(f"  correct           : {counts['correct']:>5}  ({pct(counts['correct'], total)})")
    print(f"  incorrect         : {counts['incorrect']:>5}  ({pct(counts['incorrect'], total)})")
    print(f"  no_data (missing) : {counts['no_data']:>5}  ({pct(counts['no_data'], total)})")
    print(f"  error             : {counts['error']:>5}  ({pct(counts['error'], total)})")
    print(f"  resolved (any g.) : {resolved:>5}  ({pct(resolved, total)})")
    print(f"  throughput        : {total / wall:.1f} HGVS/s  (wall {wall:.2f}s)")

    source_summary = _source_summary(by_source)
    if len(source_summary) > 1:
        print("  by source (RefSeq vs Ensembl):")
        for src, d in source_summary.items():
            print(f"    {src:<8} n={d['n']:<6} resolved={d['resolved_pct']:>5}%  "
                  f"matched={d['matched_pct']:>5}%  no_data={d['no_data']}")

    results = {"provider": label, "build": args.build, "n": total,
               "replace_reference": args.replace_reference,
               "load_time_s": round(load_time, 2), "counts": counts,
               "by_source": source_summary,
               "prefetch_s": round(prefetch_time, 2) if prefetch_time is not None else None,
               "throughput_hgvs_per_s": round(total / wall, 1), "wall_s": round(wall, 2)}

    if args.recovery:
        vf = VersionStrategy.UP_THEN_DOWN

        print("\n== Recovery (as-is): clean_hgvs_with_transcripts() on each pair, attributed by the fixes returned ==")
        asis = run_asis(am, hp, provider, args.build, pairs, vf)
        print(f"  baseline correct  : {asis['baseline_correct']:>5}  ({pct(asis['baseline_correct'], asis['n'])})")
        print(f"  after cleaning    : {asis['fixed_correct']:>5}  ({pct(asis['fixed_correct'], asis['n'])})")
        print(f"  rescued by fix    : {asis['rescued']:>5}  ({pct(asis['rescued'], asis['n'])})")
        print(f"  false-rescue      : {asis['false_rescue']:>5}  (resolved, but to the wrong g.)")
        print(f"  regressed         : {asis['regressed']:>5}  (was correct, broken by clean_hgvs_with_transcripts)")
        for mode, d in sorted(asis["by_mode"].items()):
            print(f"    mode {mode:<16} fired={d['fired']:<4} rescued={d['rescued']:<4} false_rescue={d['false_rescue']}")
        if not asis["by_mode"]:
            print("    (no fixes fired — test pairs are already clean; see the degraded pass below)")
        results["recovery_asis"] = asis

        print("\n== Recovery (degraded): degrade per mode -> clean_hgvs_with_transcripts() -> resolve vs ground truth ==")
        degraded = run_degraded(am, hp, provider, args.build, pairs, vf)
        for (mode, cat), d in sorted(degraded.items()):
            print(f"  {mode:<14} {cat:<16} n={d['n']:<4} "
                  f"correct={pct(d['correct'], d['n']):>6} "
                  f"false_rescue={pct(d['false_rescue'], d['n']):>6}")
        results["recovery_degraded"] = {f"{m}/{c}": d for (m, c), d in degraded.items()}
        if args.version_removal_facts_out:
            from facts_io import FACTS
            checked = degraded["version_bump", "absent_version"]
            d = degraded["version_bump", "absent_version_unchecked"]
            FACTS.write(args.version_removal_facts_out, {
                "n_pairs": d["n"],
                "n_refused_by_check": checked["n"] - checked["resolved"],
                "n_unchecked_resolved": d["resolved"],
                "n_unchecked_correct": d["correct"],
                "n_unchecked_incorrect": d["false_rescue"],
                "unchecked_correct_pct": round(100 * d["correct"] / d["n"], 1),
            })

    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(json.dumps(results, indent=2))
        print(f"\nWritten: {args.out}")


if __name__ == "__main__":
    main()
