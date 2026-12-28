#!/usr/bin/env python3
"""Throughput benchmark for Table 1: HGVS resolution speed by transcript backend.

Every configuration resolves the SAME fixed set of committed ClinVar (g.HGVS, c.HGVS)
pairs (tests/test_data/clinvar_hgvs/clinvar_hgvs_500.tsv) through the identical
biocommons/hgvs engine, with the sequence layer held constant: one shared local SeqRepo
SeqFetcher instance (file-descriptor caching enabled) is passed to every provider, so
the only thing that varies between configurations is the transcript-data layer.

Methodology (Results R3 / Methods):
  * N_REPEATS timed passes per configuration over the identical pair set.
  * Timed: the resolution loop (parse + c_to_g per string, fresh AssemblyMapper per
    pass) and, for the REST prefetch row, the prefetch() call before it. Untimed:
    provider construction/load, and one warm-up pass per configuration (OS page cache,
    SeqRepo file handles).
  * The engine-side memo (the 100-entry LRU biocommons hgvs wraps around provider
    methods) is cleared before every timed pass - see clear_engine_caches().
  * Reported: median and IQR (Q1-Q3) of per-pass throughput.
  * Public remote UTA is ~0.1 HGVS/s, so a full-size pass is impractical; it is
    measured on the first UTA_REMOTE_N pairs of the same set (documented in Methods).
    Its speed differs between days, so its row is the median and IQR of the medians of
    several runs (see pooled_uta_remote()).
  * The local JSON file's size on disk and the memory the provider holds once loaded
    (see file_facts()).
  * For the network rows: round trips per HGVS (HTTP requests for REST, SQL queries for
    UTA, counted over every pass of the row), the share of the timed passes spent waiting
    in those calls (timed around each call, so network plus server time), and the time of
    one round trip from this client to cdotlib.org and to the public UTA (see
    round_trip_facts()).
  * A pass with an 'error' result (eg the connection to the public UTA dropped) is not
    counted: it is run again on a new provider, up to MAX_PASS_RETRIES times.

Writes output/facts/benchmark.csv (or --out), including the ratios and percent difference that the
R3 wording is generated from (see derived()).

Usage:
    python paper/scripts/compute_benchmark.py \
        --refseq-grch38 cdot.refseq.grch38.json.gz \
        [--uta-uri postgresql://postgres@127.0.0.1:5433/uta/uta_20241220] \
        [--uta-remote-runs paper/empirical_results/benchmark_uta_remote_runs.csv]

    # only the public remote UTA rows: one run, to add as a row of benchmark_uta_remote_runs.csv
    python paper/scripts/compute_benchmark.py --only-uta-remote --out uta_remote.csv

    # recompute only the derived facts of an existing benchmark.csv (no benchmarking), after
    # pooling the public remote UTA runs again if --uta-remote-runs is given
    python paper/scripts/compute_benchmark.py --derive-only paper/empirical_results/benchmark.csv

Requires: hgvs, cdot, a local SeqRepo (HGVS_SEQREPO_DIR).
"""

import argparse
import csv
import functools
import os
import socket
import statistics
import subprocess
import sys
import time
from pathlib import Path
from urllib.parse import urlparse

# The sequence layer must be identical (and fast) for every configuration: enable
# SeqRepo file-descriptor caching before biocommons.seqrepo is imported. Without it
# every fetch re-opens a bgzf file (~1ms) and the sequence layer, not the transcript
# layer, dominates every row.
os.environ.setdefault("SEQREPO_FD_CACHE_MAXSIZE", "128")

from facts_io import FACTS  # noqa: E402
from vibepaper.facts import read_facts  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PAIRS = REPO_ROOT / "tests/test_data/clinvar_hgvs/clinvar_hgvs_500.tsv"

N_REPEATS = 5
UTA_REMOTE_URL = "postgresql://anonymous:anonymous@uta.biocommons.org/uta/uta_20241220"
UTA_REMOTE_N = 25   # public remote UTA is ~0.1 HGVS/s; a 500-pair pass is impractical
# The connection to the public UTA has gone silent mid-run and never come back. TCP keepalives and a
# user timeout make a dead socket fail within about a minute, and statement_timeout bounds a query, so a
# stuck query raises (hgvs reconnects and retries it once) and the pair counts as an error
UTA_REMOTE_CONNECT_ARGS = {"keepalives": 1, "keepalives_idle": 30, "keepalives_interval": 10,
                           "keepalives_count": 3, "tcp_user_timeout": 60_000,
                           "options": "-c statement_timeout=120000"}
N_ROUND_TRIPS = 20
MAX_PASS_RETRIES = 3


def derived(tps):
    """The values the R3 and Methods wording is generated from, given the facts (median
    throughputs such as cdot_local_tps, round trip times and round trips per HGVS): how many
    times faster local JSON is than local UTA, REST (one request per transcript, and after
    one batch prefetch) than the public remote UTA, prefetched REST's throughput as a
    percent of local JSON's, for the 2 network rows the time per HGVS and how much of
    it is spent waiting on the server, how much of the public UTA's is round trips, and an estimate of the REST rows with cdotlib.org as far from the
    client as the public UTA is (each request takes that much longer)."""
    out = {}
    for row, calls, unit, per_s in (("uta_remote", "queries", "s", 1), ("cdot_rest", "requests", "ms", 1000)):
        if f"{row}_tps" in tps:
            out[f"{row}_{unit}_per_hgvs"] = per_s / tps[f"{row}_tps"]
        if f"{row}_tps" in tps and f"{row}_wait_pct" in tps:
            out[f"{row}_wait_{unit}_per_hgvs"] = tps[f"{row}_wait_pct"] / 100 * per_s / tps[f"{row}_tps"]
    far_keys = ("uta_remote_round_trip_ms", "cdot_rest_round_trip_ms", "cdot_rest_tps", "cdot_rest_prefetch_tps",
                "cdot_rest_requests_per_hgvs", "cdot_rest_prefetch_requests_per_hgvs")
    if all(k in tps for k in far_keys):
        extra_ms = tps["uta_remote_round_trip_ms"] - tps["cdot_rest_round_trip_ms"]
        out["cdot_rest_far_slowdown_ratio"] = (
            1 + extra_ms * tps["cdot_rest_requests_per_hgvs"] * tps["cdot_rest_tps"] / 1000)
        out["cdot_rest_prefetch_far_slower_pct"] = (
            100 * extra_ms * tps["cdot_rest_prefetch_requests_per_hgvs"] * tps["cdot_rest_prefetch_tps"] / 1000)
    # The public UTA's round trips: its `select 1` time is network only, and its queries
    # take far longer on the server, so the time waiting in them (wait_pct) is not the network's
    keys = ("uta_remote_tps", "uta_remote_round_trip_ms", "uta_remote_queries_per_hgvs")
    if all(k in tps for k in keys):
        round_trips = tps["uta_remote_round_trip_ms"] * tps["uta_remote_queries_per_hgvs"] / 1000
        out["uta_remote_round_trip_s_per_hgvs"] = round_trips
        out["uta_remote_round_trip_pct"] = 100 * round_trips * tps["uta_remote_tps"]
    if "cdot_local_tps" in tps and "uta_local_tps" in tps:
        out["cdot_local_vs_uta_local_ratio"] = tps["cdot_local_tps"] / tps["uta_local_tps"]
    if "cdot_rest_tps" in tps and "uta_remote_tps" in tps:
        out["cdot_rest_vs_uta_remote_ratio"] = tps["cdot_rest_tps"] / tps["uta_remote_tps"]
    if "cdot_rest_far_slowdown_ratio" in out and "uta_remote_tps" in tps:
        out["cdot_rest_far_vs_uta_remote_ratio"] = (
            tps["cdot_rest_tps"] / out["cdot_rest_far_slowdown_ratio"] / tps["uta_remote_tps"])
    if "cdot_rest_prefetch_tps" in tps and "uta_remote_tps" in tps:
        out["cdot_rest_prefetch_vs_uta_remote_ratio"] = tps["cdot_rest_prefetch_tps"] / tps["uta_remote_tps"]
    if "cdot_rest_prefetch_tps" in tps and "cdot_local_tps" in tps:
        out["rest_prefetch_vs_local_pct"] = 100 * tps["cdot_rest_prefetch_tps"] / tps["cdot_local_tps"]
    return out


def pooled_uta_remote(runs_csv):
    """The public remote UTA rows from every run in runs_csv (a row per run, tps being the
    median of its passes; a blank was not measured): the median and IQR of the runs."""
    with open(runs_csv, newline="") as f:
        runs = list(csv.DictReader(f))
    tps = [float(run["tps"]) for run in runs]
    q1, median, q3 = statistics.quantiles(tps, n=4, method="inclusive")
    facts = {"uta_remote_tps": round(median, 4), "uta_remote_tps_q1": round(q1, 4),
             "uta_remote_tps_q3": round(q3, 4), "uta_remote_n": UTA_REMOTE_N,
             "uta_remote_runs_n": len(runs),
             "uta_remote_first_date": min(run["date"] for run in runs),
             "uta_remote_last_date": max(run["date"] for run in runs)}
    for name in ("queries_per_hgvs", "round_trip_ms", "tcp_connect_ms", "wait_pct"):
        facts[f"uta_remote_{name}"] = round(statistics.median(float(run[name]) for run in runs if run[name]), 3)
    return facts


def derive_only(csv_path, uta_remote_runs=None):
    """Rewrite csv_path with its derived facts recomputed from the (rounded) medians
    it holds. A full run derives them from the unrounded medians instead."""
    facts = read_facts(csv_path)
    if uta_remote_runs:
        facts.update(pooled_uta_remote(uta_remote_runs))
    facts.update(derived({k: float(v) for k, v in facts.items()
                          if k.endswith(("_tps", "_round_trip_ms", "_per_hgvs", "_wait_pct"))}))
    FACTS.write(csv_path, facts)
    print(f"Written: {csv_path}")


def clear_engine_caches(hdp):
    """biocommons hgvs wraps every data-provider method (get_tx_exons, get_seq, ...)
    in a per-instance 100-entry LRU at Interface construction. Clear that engine-side
    memo before each timed pass, so a pass measures the provider itself, including any
    internal caching the provider ships (cdot's in-memory transcript dict and exon
    cache, REST's prefetched transcript cache), rather than the engine memo. Without
    this, a working set smaller than 100 transcripts (the remote-UTA subset) is served
    entirely from the engine memo after the first pass and the backend is never hit."""
    for name in ("get_seq", "get_tx_exons", "get_tx_info", "get_tx_identity_info",
                 "get_tx_mapping_options", "get_pro_ac_for_tx_ac", "get_gene_info",
                 "get_acs_for_protein_seq", "get_tx_for_gene", "get_tx_for_region"):
        cache_clear = getattr(getattr(hdp, name, None), "cache_clear", None)
        if cache_clear is not None:
            cache_clear()


def count_calls(obj, method_names, calls):
    """Wrap these methods of obj so that each call adds 1 to calls[0] and the seconds it took
    to calls[1]."""
    for name in method_names:
        def counted(*args, _method=getattr(obj, name), **kwargs):
            calls[0] += 1
            t0 = time.perf_counter()
            try:
                return _method(*args, **kwargs)
            finally:
                calls[1] += time.perf_counter() - t0
        setattr(obj, name, counted)


def median_ms(fn, n=N_ROUND_TRIPS):
    """Median time of fn() in milliseconds over n calls, after one call that is not timed."""
    fn()
    times = []
    for _ in range(n):
        t0 = time.perf_counter()
        fn()
        times.append(1000 * (time.perf_counter() - t0))
    return round(statistics.median(times), 1)


def tcp_connect_ms(host, port):
    return median_ms(lambda: socket.create_connection((host, port), timeout=30).close())


def rest_round_trip_facts(url):
    """One round trip to the cdot REST server: the smallest request it answers, on an open
    connection. The server is behind Cloudflare, so the TCP connect time is to the
    Cloudflare edge (named by the cf-ray header), and only the request reaches the origin."""
    import requests
    session = requests.Session()
    response = session.get(url + "/capabilities", timeout=30)
    parsed = urlparse(url)
    return {
        "cdot_rest_round_trip_ms": median_ms(lambda: session.get(url + "/capabilities", timeout=30)),
        "cdot_rest_tcp_connect_ms": tcp_connect_ms(parsed.hostname, parsed.port or 443),
        "cdot_rest_cloudflare_edge": response.headers.get("cf-ray", "-none").rsplit("-", 1)[-1],
    }


def uta_round_trip_facts(hdp):
    """One round trip to the public UTA: `select 1` on the provider's open connection."""
    return {
        "uta_remote_round_trip_ms": median_ms(lambda: hdp._fetchone("select 1")),
        "uta_remote_tcp_connect_ms": tcp_connect_ms(hdp.url.hostname, hdp.url.port or 5432),
    }


# Run in a fresh interpreter: resident set size (VmRSS of /proc/self/status, in kB) before
# JSONDataProvider loads the file and after, with the garbage collected.
LOADED_MEMORY_CODE = """
import gc, sys
from cdot.hgvs.dataproviders import JSONDataProvider

def rss_kb():
    with open("/proc/self/status") as f:
        return next(int(line.split()[1]) for line in f if line.startswith("VmRSS:"))

before = rss_kb()
provider = JSONDataProvider([sys.argv[1]])
gc.collect()
print(rss_kb() - before)
"""


def file_facts(json_gz):
    """Size on disk of the file the local JSON row loads, and the memory JSONDataProvider
    holds once it has loaded it (measured in a process of its own)."""
    out = subprocess.run([sys.executable, "-c", LOADED_MEMORY_CODE, json_gz],
                         capture_output=True, text=True, check=True)
    return {
        "grch38_file_size_mb": round(os.path.getsize(json_gz) / 1e6, 1),
        "grch38_loaded_memory_gb": round(int(out.stdout.split()[-1]) * 1024 / 1e9, 2),
    }


def resolve_pass(hdp, hp, pairs, build="GRCh38", setup=None):
    """One timed pass: setup(hdp) if given, then parse + project every pair; fresh
    AssemblyMapper per pass. Returns (throughput_hgvs_per_s, counts, setup_seconds, elapsed_seconds)."""
    from hgvs.assemblymapper import AssemblyMapper
    from benchmark_resolution import classify

    am = AssemblyMapper(hdp, assembly_name=build, alt_aln_method="splign",
                        replace_reference=False)
    counts = {}
    t0 = time.perf_counter()
    if setup:
        setup(hdp)
    setup_s = time.perf_counter() - t0
    for g_hgvs, c_hgvs in pairs:
        bucket, _ = classify(am, hp, g_hgvs, c_hgvs)
        counts[bucket] = counts.get(bucket, 0) + 1
    elapsed = time.perf_counter() - t0
    return len(pairs) / elapsed, counts, setup_s, elapsed


def run_config(name, make_provider, hp, pairs, repeats=N_REPEATS,
               fresh_provider_per_repeat=False, warmup=True, setup=None, calls=None):
    """Run one configuration: optional untimed warm-up pass, then `repeats` timed
    passes. `make_provider` is called once for persistent-provider configs, or once
    per repeat when the configuration is defined by a cold provider cache (REST).
    `setup(hdp)` runs inside each pass's timing. A pass with an 'error' result is
    discarded and run again on a new provider. `calls` is the [count, seconds] counter
    the provider's network methods add to (count_calls): the result's
    `round_trips_per_hgvs` is the count over every kept pass, the warm-up included,
    divided by the pairs resolved, and `wait_pct` the seconds spent in those calls as a
    percent of the kept timed passes' time."""
    print(f"== {name} ==")
    provider = None
    if not fresh_provider_per_repeat:
        provider = make_provider()
    n_calls = 0
    wait_s = 0.0
    timed_s = 0.0

    def kept_pass(label):
        nonlocal provider, n_calls
        for attempt in range(MAX_PASS_RETRIES + 1):
            hdp = provider if provider is not None else make_provider()
            clear_engine_caches(hdp)
            before = list(calls) if calls is not None else None
            tps, counts, setup_s, elapsed = resolve_pass(hdp, hp, pairs, setup=setup)
            print(f"  {label}: {tps:7.1f} HGVS/s  {counts}" + (f"  setup {setup_s:.2f}s" if setup else ""))
            if not counts.get("error"):
                if calls is not None:
                    n_calls += calls[0] - before[0]
                    return tps, setup_s, elapsed, calls[1] - before[1]
                return tps, setup_s, elapsed, 0.0
            print(f"  discarded ({counts['error']} errors), new provider")
            if provider is not None:
                provider = make_provider()
        sys.exit(f"{name}: {MAX_PASS_RETRIES + 1} passes in a row had errors")

    n_passes = repeats
    if warmup:
        n_passes += 1
        kept_pass("warm-up (untimed)")
    tps_values = []
    setup_values = []
    for i in range(repeats):
        tps, setup_s, elapsed, pass_wait_s = kept_pass(f"repeat {i + 1}/{repeats}")
        tps_values.append(tps)
        setup_values.append(setup_s)
        timed_s += elapsed
        wait_s += pass_wait_s
    med = statistics.median(tps_values)
    q1, _q2, q3 = statistics.quantiles(tps_values, n=4, method="inclusive")
    print(f"  median {med:.1f}  IQR {q1:.1f}-{q3:.1f}")
    result = {"median": med, "q1": q1, "q3": q3, "repeats": tps_values,
              "setup_s": statistics.median(setup_values)}
    if calls is not None:
        result["round_trips_per_hgvs"] = round(n_calls / (n_passes * len(pairs)), 3)
        result["wait_pct"] = round(100 * wait_s / timed_s, 1)
        print(f"  round trips per HGVS: {result['round_trips_per_hgvs']}  waiting in them: {result['wait_pct']}%")
    return result


def uta_remote_facts(hp, pairs, seqfetcher, repeats):
    """The public remote UTA rows, measured on the first UTA_REMOTE_N pairs. Raises (or
    exits, from run_config) if the server cannot be reached or keeps dropping the
    connection. Also returns the unrounded median as uta_remote_median."""
    import psycopg2
    import hgvs.dataproviders.uta as uta
    remote_pairs = pairs[:UTA_REMOTE_N]
    facts = {}
    calls = [0, 0.0]

    # hgvs passes no connection options, and reconnects through psycopg2.connect after a
    # failure. The remote rows run last, so later connections in this process get them too
    psycopg2.connect = functools.partial(psycopg2.connect, **UTA_REMOTE_CONNECT_ARGS)

    def make_uta_remote():
        hdp = uta.connect(db_url=UTA_REMOTE_URL)
        hdp.seqfetcher = seqfetcher
        facts.update(uta_round_trip_facts(hdp))
        count_calls(hdp, ["_fetchone", "_fetchall"], calls)
        return hdp

    print(f"(public remote UTA measured on the first {len(remote_pairs)} pairs of the same set)")
    r = run_config("UTA public remote", make_uta_remote, hp, remote_pairs,
                   repeats, warmup=False, calls=calls)
    facts.update(uta_remote_tps=round(r["median"], 4),
                 uta_remote_tps_q1=round(r["q1"], 4),
                 uta_remote_tps_q3=round(r["q3"], 4),
                 uta_remote_n=len(remote_pairs),
                 uta_remote_queries_per_hgvs=r["round_trips_per_hgvs"],
                 uta_remote_wait_pct=r["wait_pct"],
                 uta_remote_median=r["median"])
    return facts


def main():
    parser = argparse.ArgumentParser(description="Benchmark HGVS resolution throughput by backend.")
    parser.add_argument("--refseq-grch38", help="cdot GRCh38 RefSeq JSON.gz")
    parser.add_argument("--uta-uri", default=None, help="local UTA PostgreSQL URI")
    parser.add_argument("--pairs", default=str(DEFAULT_PAIRS), help="fixed (g.HGVS, c.HGVS) pair set")
    parser.add_argument("--repeats", type=int, default=N_REPEATS)
    parser.add_argument("--uta-remote-runs", metavar="CSV",
                        help="do not measure the (slow, ~25 min) public remote UTA rows, which do not "
                             "depend on cdot: pool the runs in this CSV")
    parser.add_argument("--only-uta-remote", action="store_true",
                        help="measure only the public remote UTA rows (one run, for a row of --uta-remote-runs)")
    parser.add_argument("--skip-rest", action="store_true", help="skip the REST configurations")
    parser.add_argument("--out", default="output/facts/benchmark.csv")
    parser.add_argument("--derive-only", metavar="CSV",
                        help="only recompute the derived facts of an existing benchmark.csv")
    args = parser.parse_args()
    if args.derive_only:
        derive_only(args.derive_only, args.uta_remote_runs)
        return
    if not args.refseq_grch38 and not args.only_uta_remote:
        parser.error("--refseq-grch38 is required")

    sys.path.insert(0, str(Path(__file__).resolve().parent))

    import hgvs.parser
    from hgvs.dataproviders.seqfetcher import SeqFetcher
    from cdot.hgvs.dataproviders import JSONDataProvider, RESTDataProvider
    from benchmark_resolution import load_pairs

    if not os.environ.get("HGVS_SEQREPO_DIR"):
        sys.exit("Set HGVS_SEQREPO_DIR to a local SeqRepo: the sequence layer must be "
                 "local and identical for every configuration.")

    pairs = load_pairs(args.pairs)
    hp = hgvs.parser.Parser()
    # One shared SeqRepo seqfetcher for every provider: SeqRepo's fd cache is
    # per-instance, so per-provider seqfetchers would give configurations
    # differently-warmed sequence layers.
    shared_seqfetcher = SeqFetcher()

    if args.only_uta_remote:
        r = uta_remote_facts(hp, pairs, shared_seqfetcher, args.repeats)
        r.pop("uta_remote_median")
        FACTS.write(Path(args.out), {"measured_date": time.strftime("%Y-%m-%d"), **r})
        print(f"Written: {args.out}")
        return

    facts = {"n_pairs": len(pairs), "n_repeats": args.repeats, "n_round_trips": N_ROUND_TRIPS,
             "measured_date": time.strftime("%Y-%m-%d")}
    facts.update(file_facts(args.refseq_grch38))
    medians = {}  # unrounded, for derived()

    # --- cdot local JSON -------------------------------------------------------
    t0 = time.perf_counter()
    json_provider = JSONDataProvider([args.refseq_grch38], seqfetcher=shared_seqfetcher)
    load_time_s = time.perf_counter() - t0
    print(f"cdot local JSON load: {load_time_s:.1f}s")
    r = run_config("cdot local JSON", lambda: json_provider, hp, pairs, args.repeats)
    medians["cdot_local_tps"] = r["median"]
    facts.update(cdot_local_tps=round(r["median"]), cdot_local_tps_q1=round(r["q1"]),
                 cdot_local_tps_q3=round(r["q3"]), grch38_load_time_s=round(load_time_s, 1))

    # --- cdot REST -------------------------------------------------------------
    if not args.skip_rest:
        def make_rest(calls):
            hdp = RESTDataProvider(seqfetcher=shared_seqfetcher)
            count_calls(hdp.session, ["request"], calls)
            return hdp

        facts.update(rest_round_trip_facts(make_rest([0, 0.0]).url))

        calls = [0, 0.0]
        r = run_config("cdot REST (cold cache, one request per transcript)", lambda: make_rest(calls),
                       hp, pairs, args.repeats, fresh_provider_per_repeat=True, calls=calls)
        medians["cdot_rest_tps"] = r["median"]
        facts.update(cdot_rest_tps=round(r["median"]), cdot_rest_tps_q1=round(r["q1"]),
                     cdot_rest_tps_q3=round(r["q3"]),
                     cdot_rest_requests_per_hgvs=r["round_trips_per_hgvs"],
                     cdot_rest_wait_pct=r["wait_pct"])

        tx_acs = sorted({c.split(":", 1)[0] for _g, c in pairs if ":" in c})
        calls = [0, 0.0]
        r = run_config("cdot REST (one batch prefetch(), timed, then the pairs)", lambda: make_rest(calls),
                       hp, pairs, args.repeats, fresh_provider_per_repeat=True, calls=calls,
                       setup=lambda hdp: hdp.prefetch(tx_acs))
        medians["cdot_rest_prefetch_tps"] = r["median"]
        facts.update(cdot_rest_prefetch_tps=round(r["median"]),
                     cdot_rest_prefetch_tps_q1=round(r["q1"]),
                     cdot_rest_prefetch_tps_q3=round(r["q3"]),
                     cdot_rest_prefetch_call_s=round(r["setup_s"], 2),
                     cdot_rest_prefetch_requests_per_hgvs=r["round_trips_per_hgvs"],
                     cdot_rest_prefetch_wait_pct=r["wait_pct"])

    # --- UTA local -------------------------------------------------------------
    import hgvs.dataproviders.uta as uta
    if args.uta_uri:
        calls = [0, 0.0]

        def make_local():
            hdp = uta.connect(db_url=args.uta_uri)
            hdp.seqfetcher = shared_seqfetcher  # identical sequence layer
            count_calls(hdp, ["_fetchone", "_fetchall"], calls)
            return hdp

        r = run_config("UTA local PostgreSQL", make_local, hp, pairs, args.repeats, calls=calls)
        medians["uta_local_tps"] = r["median"]
        facts.update(uta_local_tps=round(r["median"]), uta_local_tps_q1=round(r["q1"]),
                     uta_local_tps_q3=round(r["q3"]),
                     uta_local_queries_per_hgvs=r["round_trips_per_hgvs"])

    # --- UTA public remote (subset: ~0.1 HGVS/s) -------------------------------
    if args.uta_remote_runs:
        facts.update(pooled_uta_remote(args.uta_remote_runs))
    else:
        facts.update(uta_remote_facts(hp, pairs, shared_seqfetcher, args.repeats))
        medians["uta_remote_tps"] = facts["uta_remote_median"]
    facts.pop("uta_remote_median", None)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    facts.update(derived({**facts, **medians}))
    FACTS.write(out, facts)
    print(f"Written: {out}")


if __name__ == "__main__":
    main()
