#!/usr/bin/env python3
"""Resolve ClinVar submitted c.HGVS through public web services and score them, as the
cdot, UTA and VVTA passes are scored (Table 2 and the ClinVar comparison).

Services, one GET per string, one at a time:

- ``vv``: VariantValidator REST, ``/variantvalidator/GRCh38/{hgvs}/{transcript}``; the
  answer is the GRCh38 ``hgvs_genomic_description`` of the submitted transcript.
- ``mutalyzer``: Mutalyzer ``/api/normalize/{NC}({hgvs})``. Mutalyzer only gives a genomic
  description when the input names the chromosome, so the input is wrapped in the
  ClinVar variant's own chromosome accession (Mutalyzer is given that much help).
- ``clingen``: ClinGen Allele Registry ``/allele?hgvs={hgvs}``, which looks an allele up
  (or computes it) without registering it; the answer is its GRCh38 genomic HGVS. The
  registry imports ClinVar, so many of these alleles are already registered.

Accuracy mode (default) runs a seeded sample of the pairs and caches every answer to
JSONL keyed by the input, so a re-run only re-scores (answers depend only on the input).
A string the service rejects is ``no_data``; a network failure or 5xx is ``error`` and is
fetched again on the next run. A returned GRCh38 description is ``correct`` when its VCF
form (via Babelfish on a genome FASTA) equals ClinVar's CHROM/POS/REF/ALT.

``--timing --batch`` times the same pairs sent through the service's batch request
(VariantValidator: up to 10 pipe-delimited variants per GET; ClinGen: one anonymous bulk
POST); Mutalyzer has none. A pass where any pair has no answer is run again.

``--timing`` instead runs the first ``--limit`` pairs ``--passes`` times, uncached, and
writes the median and IQR throughput (HGVS/s), as compute_benchmark.py does for the public
UTA. The services also validate and normalise and return other builds and the protein, so
this is what a user of the service waits for, not a transcript lookup alone.

    python paper/scripts/web_service_pass.py vv pairs.GRCh38.tsv --fasta GRCh38.fna.gz \
        --cache output/rest_cache/web_vv.jsonl --sample 1000 --out pass_vv.csv --facts-out vv_acc.csv
    python paper/scripts/web_service_pass.py vv tests/test_data/clinvar_hgvs/clinvar_hgvs_500.tsv \
        --timing --limit 25 --passes 5 --out timing_vv.csv
"""
import argparse
import csv
import json
import random
import statistics
import sys
import time
import urllib.parse
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_resolution import is_vcf_pairs, iter_pairs, iter_vcf_pairs, normalize_vcf  # noqa: E402
from facts_io import FACTS  # noqa: E402

USER_AGENT = "cdot-paper-benchmark (github.com/SACGF/cdot)"
TIMEOUT = 120


def _get(url):
    r = requests.get(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"}, timeout=TIMEOUT)
    if r.status_code == 500 and "Unknown reference" in r.text:  # ClinGen rejects an unknown version with a 500
        return r.status_code, {}
    if r.status_code >= 500:
        r.raise_for_status()
    return r.status_code, r.json()


def ask_vv(c_hgvs, g_hgvs):
    tx = c_hgvs.split(":")[0]
    url = ("https://rest.variantvalidator.org/VariantValidator/variantvalidator/GRCh38/"
           f"{urllib.parse.quote(c_hgvs)}/{tx}?content-type=application%2Fjson")
    _, data = _get(url)
    for key, obj in data.items():
        if isinstance(obj, dict) and obj.get("submitted_variant") is not None:
            loci = (obj.get("primary_assembly_loci") or {}).get("grch38") or {}
            if loci.get("hgvs_genomic_description"):
                return loci["hgvs_genomic_description"]
    return None


def ask_mutalyzer(c_hgvs, g_hgvs):
    nc = g_hgvs.split(":")[0]
    ac, rest = c_hgvs.split(":", 1)
    url = "https://mutalyzer.nl/api/normalize/" + urllib.parse.quote(f"{nc}({ac}):{rest}")
    _, data = _get(url)
    for g in (data.get("equivalent_descriptions") or {}).get("g", []):
        return g["description"]
    return None


def ask_clingen(c_hgvs, g_hgvs):
    _, data = _get("https://reg.genome.network/allele?hgvs=" + urllib.parse.quote(c_hgvs))
    for allele in data.get("genomicAlleles", []):
        if allele.get("referenceGenome") == "GRCh38":
            return next((h for h in allele["hgvs"] if h.startswith("NC_")), None)
    return None


SERVICES = {"vv": ask_vv, "mutalyzer": ask_mutalyzer, "clingen": ask_clingen}

VV_BATCH = 10  # VariantValidator's recommended maximum per request


def batch_vv(c_hgvs_list):
    """Answered GRCh38 descriptions, up to VV_BATCH pipe-delimited variants per GET."""
    answers = []
    for i in range(0, len(c_hgvs_list), VV_BATCH):
        chunk = c_hgvs_list[i:i + VV_BATCH]
        variants = urllib.parse.quote("|".join(chunk))
        transcripts = urllib.parse.quote("|".join(c.split(":")[0] for c in chunk))
        _, data = _get("https://rest.variantvalidator.org/VariantValidator/variantvalidator/GRCh38/"
                       f"{variants}/{transcripts}?content-type=application%2Fjson")
        for obj in data.values():
            if isinstance(obj, dict) and obj.get("submitted_variant") is not None:
                answers.append(((obj.get("primary_assembly_loci") or {}).get("grch38") or {})
                               .get("hgvs_genomic_description"))
    return answers


def batch_clingen(c_hgvs_list):
    """Answered GRCh38 descriptions from one anonymous bulk query (POST, does not register)."""
    r = requests.post("https://reg.genome.network/alleles?file=hgvs", data="\n".join(c_hgvs_list),
                      headers={"User-Agent": USER_AGENT}, timeout=TIMEOUT)
    r.raise_for_status()
    return [next((h for a in allele.get("genomicAlleles", []) if a.get("referenceGenome") == "GRCh38"
                  for h in a["hgvs"] if h.startswith("NC_")), None) for allele in r.json()]


BATCH = {"vv": batch_vv, "clingen": batch_clingen}  # Mutalyzer has no batch endpoint


def ask(service, c_hgvs, g_hgvs):
    """Return (record, seconds): record has ``g`` (the GRCh38 answer or None) or ``error``."""
    start = time.perf_counter()
    try:
        rec = {"g": SERVICES[service](c_hgvs, g_hgvs)}
    except Exception as e:  # noqa: BLE001 - a benchmark keeps going
        rec = {"error": f"{type(e).__name__}: {e}"[:300]}
    return rec, time.perf_counter() - start


def load_pairs(path):
    """[(gt or None, g_hgvs, c_hgvs)] from either pairs format."""
    if is_vcf_pairs(path):
        return list(iter_vcf_pairs(path))
    return [(None, g, c) for g, c in iter_pairs(path)]


class Scorer:
    """VCF form of a GRCh38 g.HGVS, with the sequence from a genome FASTA."""

    def __init__(self, fasta):
        import hgvs.parser
        from hgvs.extras.babelfish import Babelfish
        from cdot.hgvs.dataproviders import FastaSeqFetcher

        seqfetcher = FastaSeqFetcher(fasta)

        class SeqOnly:  # Babelfish reads only genomic sequence for a g. variant
            def __init__(self):
                self.seqfetcher = seqfetcher

            def get_seq(self, ac, start_i=None, end_i=None):
                return seqfetcher.fetch_seq(ac, start_i, end_i)

        self.hp = hgvs.parser.Parser()
        self.bf = Babelfish(SeqOnly(), "GRCh38")

    def vcf(self, g):
        chrom, pos, ref, alt, _ = self.bf.hgvs_to_vcf(self.hp.parse_hgvs_variant(g))
        return normalize_vcf(chrom, pos, ref, alt)

    def bucket(self, rec, gt, g_hgvs):
        if "error" in rec:
            return "error"
        if not rec["g"]:
            return "no_data"
        if rec["g"] == g_hgvs:
            return "correct"
        try:
            truth = normalize_vcf(*gt) if gt else self.vcf(g_hgvs)
            return "correct" if self.vcf(rec["g"]) == truth else "incorrect"
        except Exception:  # noqa: BLE001 - an answer that cannot be read is wrong
            return "incorrect"


def run_accuracy(args, pairs):
    if args.sample and args.sample < len(pairs):
        pairs = random.Random(args.seed).sample(pairs, args.sample)
    cache = {}
    cache_path = Path(args.cache)
    if cache_path.exists():
        for line in cache_path.read_text().splitlines():
            rec = json.loads(line)
            if "error" not in rec:
                cache[rec["input"]] = rec
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    scorer = Scorer(args.fasta)
    counts = {}
    with open(cache_path, "a") as cache_fh, open(args.out, "w", newline="") as out_fh:
        writer = csv.writer(out_fh, lineterminator="\n")
        writer.writerow(["g_hgvs", "c_hgvs", "bucket", "converted_g"])
        for gt, g_hgvs, c_hgvs in pairs:
            rec = cache.get(c_hgvs)
            if rec is None:
                rec, _ = ask(args.service, c_hgvs, g_hgvs)
                rec.update(input=c_hgvs, date=time.strftime("%Y-%m-%d"))
                cache_fh.write(json.dumps(rec) + "\n")
                cache_fh.flush()
                time.sleep(args.delay)
            bucket = scorer.bucket(rec, gt, g_hgvs)
            counts[bucket] = counts.get(bucket, 0) + 1
            writer.writerow([g_hgvs, c_hgvs, bucket, rec.get("g") or ""])
    print(args.service, counts)
    n = sum(counts.values())
    svc = args.service
    FACTS.write(args.facts_out, {
        f"{svc}_accuracy_n": n,
        f"{svc}_resolved_pct": round(100 * counts.get("correct", 0) / n, 1),
        f"{svc}_incorrect_pct": round(100 * counts.get("incorrect", 0) / n, 1),
        f"{svc}_no_data_pct": round(100 * counts.get("no_data", 0) / n, 1),
        f"{svc}_error_pct": round(100 * counts.get("error", 0) / n, 1),
    })


def run_timing(args, pairs):
    pairs = pairs[:args.limit]
    tps = []
    failed = 0
    while len(tps) < args.passes:
        start = time.perf_counter()
        if args.batch:
            try:
                answers = BATCH[args.service]([c for _, _, c in pairs])
                errors = len(pairs) - sum(bool(a) for a in answers)
            except Exception as e:  # noqa: BLE001 - counted as a failed pass
                print(f"{args.service} batch: {type(e).__name__}: {e}"[:300])
                errors = len(pairs)
        else:
            errors = sum("error" in ask(args.service, c, g)[0] for _, g, c in pairs)
        seconds = time.perf_counter() - start
        print(f"{args.service} pass {len(tps) + 1}: {len(pairs) / seconds:.3f} HGVS/s, {errors} errors")
        if errors:  # a failed request is not a throughput: run the pass again, up to 3 times
            failed += 1
            if failed == 3:
                sys.exit(f"{args.service}: 3 passes had failed requests")
            continue
        tps.append(len(pairs) / seconds)
    q1, _, q3 = statistics.quantiles(tps, n=4)
    key = f"{args.service}_batch" if args.batch else args.service
    FACTS.write(args.out, {
        f"{key}_tps": round(statistics.median(tps), 3),
        f"{key}_tps_q1": round(q1, 3),
        f"{key}_tps_q3": round(q3, 3),
        f"{key}_n": len(pairs),
        f"{key}_service_date": time.strftime("%Y-%m-%d"),
    })


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("service", choices=SERVICES)
    ap.add_argument("pairs")
    ap.add_argument("--out", required=True, help="pass table (accuracy) or facts CSV (--timing)")
    ap.add_argument("--facts-out", help="facts CSV (accuracy mode)")
    ap.add_argument("--fasta", help="GRCh38 genome FASTA (NC_ contig names), for scoring")
    ap.add_argument("--cache", help="JSONL answer cache (accuracy mode)")
    ap.add_argument("--sample", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--delay", type=float, default=1.0, help="seconds between uncached requests")
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--batch", action="store_true", help="time the service's batch request (vv, clingen)")
    ap.add_argument("--limit", type=int, default=25)
    ap.add_argument("--passes", type=int, default=5)
    args = ap.parse_args()
    pairs = load_pairs(args.pairs)
    if args.batch and (not args.timing or args.service not in BATCH):
        ap.error("--batch is a --timing mode, for vv or clingen")
    if args.timing:
        run_timing(args, pairs)
    else:
        if not (args.fasta and args.cache and args.facts_out):
            ap.error("accuracy mode needs --fasta, --cache and --facts-out")
        run_accuracy(args, pairs)


if __name__ == "__main__":
    main()
