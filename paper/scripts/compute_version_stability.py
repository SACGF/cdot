#!/usr/bin/env python3
"""Compute transcript-version stability facts from cdot release JSON.gz files.

Populates ``output/facts/version_stability.csv`` for the paper's R5 section
("Transcript-version stability and safe version fallback"). This is the
reproducible (Tier-1) write-up of the C2 experiment: how often a transcript
version bump is coordinate-preserving, and the pivotal result that a build-
independent intrinsic-CDS-structure change is (almost exactly) equivalent to a
genomic-coordinate drift — which is what makes cdot's safe-version-fallback check
near-deterministic (see cdot.hgvs.version_safety / is_version_substitution_safe).

The drift / concentration / per-variant numbers come from the single-build GRCh38
files (which keep every historical version as a separate key); the cross-build
structure-portability and structure⇔drift-equivalence numbers come from the
all-builds files (each version record spans GRCh37/GRCh38/T2T). All measurement
reuses the packaged cdot.hgvs.version_safety helpers, so the facts and the shipped
safety check are computed by the same code.

Every accession with 2 or more coding versions is measured. Only CDS bases with a genomic
coordinate in both versions are compared. Structure portability is over
every coding version aligned to 2 or more builds, and a version counts as portable only
when its structure is the same on all of them.

A second facts file, ``output/facts/positional_drift.csv``, bins preserved and
total coding bases by relative CDS position (deciles, 5'→3') across the same
version-bump pairs. Because drift is overwhelmingly whole-CDS (a relocation,
position independent), the positional curve is emitted both conditioned on the
partial-drift pairs (where any positional effect must live) and unconditioned.

Per AGENTS.md, run this only against production release files on a dedicated run,
never the GTF/GFF generation pipeline. It takes a few minutes.

Usage:
    python paper/scripts/compute_version_stability.py \
        --refseq-grch38   cdot-0.2.34.refseq.GRCh38.json.gz \
        --ensembl-grch38  cdot-0.2.34.ensembl.GRCh38.json.gz \
        --refseq-allbuilds  cdot-0.2.34.all-builds-refseq-...json.gz \
        --ensembl-allbuilds cdot-0.2.34.all-builds-ensembl-...json.gz \
        --build GRCh38
"""

import argparse
import gzip
import json
import re
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path


from cdot.hgvs.version_safety import (
    _cds_gaps_safe,
    _cds_placement_safe,
    _cds_structure_safe,
    _GAP_OP,
    intrinsic_cds_structure,
)
from facts_io import FACTS  # noqa: E402

ACC_RE = re.compile(r"^(?P<acc>[A-Z]+_?\d+|ENST\d+)\.(?P<ver>\d+)$")


def _load(path):
    with gzip.open(path, "rt") as fh:
        return json.load(fh)["transcripts"]


def _by_acc(transcripts):
    """Group coding (NM_/XM_/ENST) version records by versionless accession."""
    out = defaultdict(dict)
    for key, t in transcripts.items():
        m = ACC_RE.match(key)
        if not m:
            continue
        acc, ver = m.group("acc"), int(m.group("ver"))
        if not acc.startswith(("NM_", "XM_", "ENST")):
            continue
        if t.get("start_codon") is None or t.get("stop_codon") is None:
            continue
        out[acc][ver] = t
    return out


def _gapped_cds_map(t, build):
    """The genomic coordinate of every CDS base of a version in one build, or None.

    ``runs`` is a sorted list of ``(start, end, genomic)``: CDS offsets (0-based, end
    exclusive) of bases aligned without a gap, and the genomic coordinate of the first.
    Bases with no genomic coordinate (insertions in the transcript, or transcript bases no
    exon aligns) are in no run.
    """
    gb = t["genome_builds"].get(build)
    if gb is None or t["stop_codon"] <= t["start_codon"]:
        return None
    sign = 1 if gb["strand"] == "+" else -1
    cds_len = t["stop_codon"] - t["start_codon"]
    runs = []
    for g_start, g_end, _exon_id, tx_start, tx_end, gap in gb["exons"]:
        if None in (g_start, g_end, tx_start, tx_end):
            return None
        offset = tx_start - 1 - t["start_codon"]
        genomic = g_start if sign == 1 else g_end - 1
        for op, length in _GAP_OP.findall(gap or f"M{tx_end - tx_start + 1}"):
            length = int(length)
            if op == "M":
                start, end = max(offset, 0), min(offset + length, cds_len)
                if start < end:
                    runs.append((start, end, genomic + sign * (start - offset)))
            if op != "D":  # D is genome only
                offset += length
            if op != "I":  # I is transcript only
                genomic += sign * length
    if not runs:
        return None
    return {"contig": gb["contig"], "sign": sign, "cds_len": cds_len, "runs": sorted(runs)}


def _compared_runs(a, b):
    """List of (start, end, same) over the CDS offsets that have a genomic coordinate in both
    versions. Both maps are unit slope within a run, so one base decides each."""
    same_place = (a["contig"], a["sign"]) == (b["contig"], b["sign"])
    compared = []
    i = j = 0
    while i < len(a["runs"]) and j < len(b["runs"]):
        a_start, a_end, a_genomic = a["runs"][i]
        b_start, b_end, b_genomic = b["runs"][j]
        start, end = max(a_start, b_start), min(a_end, b_end)
        if start < end:
            same = same_place and (a_genomic + a["sign"] * (start - a_start)
                                   == b_genomic + b["sign"] * (start - b_start))
            compared.append((start, end, same))
        if a_end <= b_end:
            i += 1
        else:
            j += 1
    return compared


def _preserved_fraction(compared):
    """Fraction of the compared CDS bases with the same genomic coordinate (None if none are)."""
    total = sum(end - start for start, end, _same in compared)
    if not total:
        return None
    return sum(end - start for start, end, same in compared if same) / total


N_BINS = 10


def _preserved_by_decile(compared, overlap, n_bins=N_BINS):
    """Per-decile (preserved, total) counts of compared bases over the shared CDS.

    Runs are split at the decile edges. Bin 0 is the 5'-most tenth of the shared CDS, bin
    ``n_bins - 1`` the 3'-most.
    """
    edges = [i * overlap // n_bins for i in range(1, n_bins)]
    pres = [0] * n_bins
    tot = [0] * n_bins
    for start, end, same in compared:
        points = [start] + [e for e in sorted(set(edges)) if start < e < end] + [end]
        for x0, x1 in zip(points, points[1:]):
            bin_ = bisect_right(edges, x0)
            tot[bin_] += x1 - x0
            if same:
                pres[bin_] += x1 - x0
    return pres, tot


def drift_stats(transcripts, build):
    """Single-build drift, per-variant safety and concentration for one consortium."""
    by_acc = _by_acc(transcripts)
    multi = {a: v for a, v in by_acc.items() if len(v) > 1}

    pairs = 0
    preserving = full_drift = partial_drift = 0
    bases_pres = bases_total = 0
    deciles = {
        "all_pres": [0] * N_BINS, "all_tot": [0] * N_BINS,
        "partial_pres": [0] * N_BINS, "partial_tot": [0] * N_BINS,
    }
    acc_drifts = Counter()
    acc_seen = set()
    for acc in sorted(multi):
        vs = sorted(multi[acc])
        maps = {v: _gapped_cds_map(multi[acc][v], build) for v in vs}
        maps = {v: m for v, m in maps.items() if m is not None}
        vs = sorted(maps)
        for lo, hi in zip(vs, vs[1:]):
            a, b = maps[lo], maps[hi]
            compared = _compared_runs(a, b)
            frac = _preserved_fraction(compared)
            if frac is None:
                continue
            pairs += 1
            acc_seen.add(acc)
            overlap = min(a["cds_len"], b["cds_len"])
            dec_pres, dec_tot = _preserved_by_decile(compared, overlap)
            bases_total += sum(dec_tot)
            bases_pres += sum(dec_pres)
            for i in range(N_BINS):
                deciles["all_pres"][i] += dec_pres[i]
                deciles["all_tot"][i] += dec_tot[i]
                if 0.0 < frac < 1.0:
                    deciles["partial_pres"][i] += dec_pres[i]
                    deciles["partial_tot"][i] += dec_tot[i]
            if frac == 1.0:
                preserving += 1
            elif frac == 0.0:
                full_drift += 1
                acc_drifts[acc] += 1
            else:
                partial_drift += 1
                acc_drifts[acc] += 1

    n_acc = len(acc_seen)
    n_drift_acc = len(acc_drifts)
    total_drift = sum(acc_drifts.values())
    ranked = sorted(acc_drifts.values(), reverse=True)
    top5 = max(1, int(0.05 * n_acc))
    top5_share = (sum(ranked[:top5]) / total_drift * 100) if total_drift else 0.0

    def pct(x):
        return round(100 * x / pairs, 1) if pairs else 0.0

    stats = {
        "accessions": n_acc,
        "pairs": pairs,
        "moved_pairs": full_drift + partial_drift,
        "moved_pct": pct(full_drift + partial_drift),
        "full_drift_pct": pct(full_drift),
        "partial_drift_pct": pct(partial_drift),
        "pervariant_safety": round(bases_pres / bases_total, 3) if bases_total else 0.0,
        "accessions_drift_pct": round(100 * n_drift_acc / n_acc, 1) if n_acc else 0.0,
        "top5_drift_share_pct": round(top5_share, 1),
    }
    deciles["partial_pairs"] = partial_drift
    return stats, deciles


def positional_facts(label, deciles):
    """Flatten one consortium's decile accumulators into positional-drift facts.

    ``{label}_partial_decile{i}_pct`` is the preserved fraction of coding bases in
    decile i (1 = 5'-most tenth of the shared CDS, 10 = 3'-most) across the
    partial-drift pairs only; ``{label}_all_decile{i}_pct`` is the unconditioned
    curve over every compared pair. Halves summarise monotonicity.
    """
    def curve(pres, tot, prefix):
        out = {}
        for i in range(N_BINS):
            out[f"{prefix}_decile{i + 1}_pct"] = (
                round(100 * pres[i] / tot[i], 1) if tot[i] else 0.0)
        h = N_BINS // 2
        p5, t5 = sum(pres[:h]), sum(tot[:h])
        p3, t3 = sum(pres[h:]), sum(tot[h:])
        out[f"{prefix}_5p_half_pct"] = round(100 * p5 / t5, 1) if t5 else 0.0
        out[f"{prefix}_3p_half_pct"] = round(100 * p3 / t3, 1) if t3 else 0.0
        return out

    facts = {f"{label}_partial_pairs": deciles["partial_pairs"],
             f"{label}_partial_bases": sum(deciles["partial_tot"])}
    facts.update(curve(deciles["partial_pres"], deciles["partial_tot"],
                       f"{label}_partial"))
    facts.update(curve(deciles["all_pres"], deciles["all_tot"], f"{label}_all"))
    return facts


def crossbuild_stats(transcripts, build):
    """Structure portability (X2), the share of drift each step of the shipped check refuses
    (X4), and how many of the pairs that did not move the check refuses."""
    by_acc = _by_acc(transcripts)

    portable = portable_total = 0
    portable_builds = set()
    drift = drift_struct_flagged = drift_flagged = 0
    unmoved = unmoved_flagged = 0
    same_struct = same_struct_preserved = 0
    for acc in sorted(by_acc):
        vmap = by_acc[acc]
        for t in vmap.values():
            structures = {b: intrinsic_cds_structure(t, b) for b in t["genome_builds"]}
            structures = {b: s for b, s in structures.items() if s is not None}
            if len(structures) > 1:
                portable_builds |= structures.keys()
                portable_total += 1
                first, *rest = structures.values()
                portable += all(s == first for s in rest)
        vs = sorted(vmap)
        for lo, hi in zip(vs, vs[1:]):
            a = _gapped_cds_map(vmap[lo], build)
            b = _gapped_cds_map(vmap[hi], build)
            if a is None or b is None:
                continue
            compared = _compared_runs(a, b)
            frac = _preserved_fraction(compared)
            if frac is None:
                continue
            # The check is per position and refuses every position after one it refuses for a
            # gap. So a pair that moved is judged at the first base that moved (refused there,
            # refused at all of them), one that did not at the last shared CDS base (accepted
            # there, accepted everywhere).
            first_moved = next((start + 1 for start, _end, same in compared if not same), None)
            cited_position = f"{first_moved or min(a['cds_len'], b['cds_len'])}="
            # The steps of the shipped check (cdot.hgvs.version_safety), in its order.
            pair = (vmap[lo], vmap[hi], build)
            struct_safe = _cds_structure_safe(*pair)[0]
            safe = struct_safe and _cds_gaps_safe(*pair, cited_position)[0] and _cds_placement_safe(*pair)[0]
            if frac < 1.0:
                drift += 1
                drift_struct_flagged += not struct_safe
                drift_flagged += not safe
            else:
                unmoved += 1
                unmoved_flagged += not safe
            if struct_safe:
                same_struct += 1
                if frac == 1.0:
                    same_struct_preserved += 1

    return {
        "struct_portable_pct": round(100 * portable / portable_total, 1) if portable_total else 0.0,
        "struct_portable_n": portable_total,
        "struct_portable_builds": len(portable_builds),
        "drift_struct_flagged_pct": round(100 * drift_struct_flagged / drift, 1) if drift else 0.0,
        "drift_flagged_pct": round(100 * drift_flagged / drift, 1) if drift else 0.0,
        "check_moved_pairs": drift,
        "check_moved_refused_pairs": drift_flagged,
        "check_unmoved_pairs": unmoved,
        "check_unmoved_refused_pairs": unmoved_flagged,
        "unmoved_refused_pct": round(100 * unmoved_flagged / unmoved, 2) if unmoved else 0.0,
        "struct_unchanged_preserved_pct": (
            round(100 * same_struct_preserved / same_struct, 1) if same_struct else 0.0),
    }


def main():
    ap = argparse.ArgumentParser(description="cdot transcript-version stability facts.")
    ap.add_argument("--refseq-grch38", default="")
    ap.add_argument("--ensembl-grch38", default="")
    ap.add_argument("--refseq-allbuilds", default="")
    ap.add_argument("--ensembl-allbuilds", default="")
    ap.add_argument("--build", default="GRCh38")
    args = ap.parse_args()

    facts = {"build": args.build}
    pos_facts = {"build": args.build}

    for label, path in (("refseq", args.refseq_grch38), ("ensembl", args.ensembl_grch38)):
        if path and Path(path).exists():
            print(f"drift: loading {path} ...", flush=True)
            d, deciles = drift_stats(_load(path), args.build)
            for k, v in d.items():
                facts[f"{label}_{k}"] = v
            pos_facts.update(positional_facts(label, deciles))

    for label, path in (("refseq", args.refseq_allbuilds), ("ensembl", args.ensembl_allbuilds)):
        if path and Path(path).exists():
            print(f"crossbuild: loading {path} ...", flush=True)
            d = crossbuild_stats(_load(path), args.build)
            for k, v in d.items():
                facts[f"{label}_{k}"] = v

    out = Path("output/facts/version_stability.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    FACTS.write(out, facts)
    print(f"Written: {out}")
    for k, v in facts.items():
        print(f"  {k}: {v}")

    if len(pos_facts) > 1:  # got at least one single-build file
        pos_out = Path("output/facts/positional_drift.csv")
        FACTS.write(pos_out, pos_facts)
        print(f"Written: {pos_out}")
        for k, v in pos_facts.items():
            print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
