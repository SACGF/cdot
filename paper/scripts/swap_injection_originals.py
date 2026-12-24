#!/usr/bin/env python3
"""
Swap out the originals of the injection sample that VariantValidator or Mutalyzer reject
before any error is injected, so that ``vv_mutalyzer_head_to_head.py`` tests the fixing of an
error and not whether a service holds a transcript or accepts an intronic position.

An original is swapped when either service returns no description for it. Its replacement is
taken in seeded order from public ClinVar strings (``--refseq-pairs``, a ``build_clinvar_pairs.py``
TSV, and the committed Ensembl pairs), and must have the same accession type, be open to the
same injectors (so that the other cases are the same), and be accepted unchanged by both
services.

Writes the swaps to ``injection_sample_swaps.tsv`` (original, reason, replacement), then the
sample file with them applied.

Usage::

    python paper/scripts/swap_injection_originals.py --refseq-pairs clinvar_pairs.GRCh38.tsv
"""

import argparse
import csv
import random
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import hgvs.parser

import inject_and_clean as iac
import vv_mutalyzer_head_to_head as vvm

ENSEMBL_PAIRS = iac.REPO / "tests/test_data/clinvar_hgvs/clinvar_hgvs_ensembl.tsv"
N_CANDIDATES = 30_000  # RefSeq strings drawn from the pairs file


def signature(c_hgvs):
    """Accession type, and which injectors apply."""
    prefix = re.match(r"[A-Z]+", c_hgvs).group()
    return prefix, tuple(injector(c_hgvs, "BRCA2") is not None for _, injector in iac.INJECTORS)


def read_c_hgvs(path):
    with open(path) as f:
        rows = (line.rstrip("\n").split("\t") for line in f)
        return sorted({row[-1].strip() for row in rows if ":" in row[-1]})


def rejected(c_hgvs, vv_cache, mut_cache):
    """The reason a service rejects the string, or None if both accept it unchanged."""
    vv, mut = vv_cache.data[c_hgvs], mut_cache.data[c_hgvs]
    if not vvm.vv_hit(vv, c_hgvs):
        return "VariantValidator: " + (vv["warnings"] or ["no result"])[0]
    if not vvm.mut_hit(mut, c_hgvs):
        return "Mutalyzer: " + ",".join(mut["errors"] or ["changed"])
    return None


def candidates_by_signature(parser, pool, refseq_pairs):
    rng = random.Random(iac.SEED)
    refseq = [c for c in read_c_hgvs(refseq_pairs) if not c.startswith("ENST")]
    refseq = rng.sample(refseq, min(N_CANDIDATES, len(refseq)))
    ensembl = read_c_hgvs(ENSEMBL_PAIRS)
    rng.shuffle(ensembl)
    used = set(pool)
    by_signature = {}
    for c in refseq + ensembl:
        if c not in used and not vvm.is_intronic(c) and iac.parses(parser, c):
            by_signature.setdefault(signature(c), []).append(c)
    return by_signature


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refseq-pairs", type=Path, required=True)
    args = ap.parse_args()

    parser = hgvs.parser.Parser()
    pool = iac.build_sample(parser)
    vv_cache = vvm.Cache(vvm.CACHE_DIR / "vv.jsonl")
    mut_cache = vvm.Cache(vvm.CACHE_DIR / "mutalyzer.jsonl")

    def fetch(strings):
        with ThreadPoolExecutor() as executor:
            mut = executor.submit(vvm.mut_fetch_all, mut_cache, strings)
            executor.submit(vvm.vv_fetch_all, vv_cache, [(s, s) for s in strings]).result()
            mut.result()

    fetch(pool)
    reasons = {o: r for o in pool if (r := rejected(o, vv_cache, mut_cache))}
    by_signature = candidates_by_signature(parser, pool, args.refseq_pairs)

    swaps = {}
    while todo := [o for o in reasons if o not in swaps]:
        tries = {o: by_signature[signature(o)].pop(0) for o in todo}
        fetch(list(tries.values()))
        swaps.update({o: c for o, c in tries.items() if not rejected(c, vv_cache, mut_cache)})
        print(f"{len(swaps)} of {len(reasons)} swapped", flush=True)

    with open(iac.SWAPS_FILE, "w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["original", "reason", "replacement"])
        writer.writerows((o, reasons[o], swaps[o]) for o in reasons)
    iac.load_sample(parser, regenerate=True)


if __name__ == "__main__":
    main()
