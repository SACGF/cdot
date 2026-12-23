# Advanced usage

Two things you'll likely want once you're past the [basic examples](../README.md#examples):

1. [Fixing messy HGVS input](#fixing-messy-hgvs-input) before handing it to biocommons HGVS.
2. [Read-ahead batch retrieval](#read-ahead-batch-retrieval) to make bulk processing fast over the
   REST data provider.

## Fixing messy HGVS input

Real-world HGVS strings - from spreadsheets, lab reports, literature, decades-old archives - are
frequently *almost* valid: stray whitespace, a `p.` suffix glued on, an uppercase `DEL`, a missing
underscore (`NM000059`), or just a gene symbol instead of a transcript (`BRCA2:c.36del`). biocommons
HGVS will reject these. cdot's `cdot.hgvs` module fixes the common cases and tells you what it changed.

### `clean_hgvs_with_transcripts` - the one-call entry point

`clean_hgvs_with_transcripts()` is the recommended function. It chains string cleaning and (optionally) gene→transcript
resolution, returning the cleaned string plus a list of `HGVSFix` records describing every change:

```python
from cdot.hgvs import clean_hgvs_with_transcripts
from cdot.hgvs.dataproviders import JSONDataProvider

hdp = JSONDataProvider(["./cdot-0.2.42.refseq.GRCh38.json.gz"])

# Gene-only input → resolved to the MANE/canonical transcript
result, fixes = clean_hgvs_with_transcripts("BRCA2:c.36DEL", hdp, "GRCh38")
# result = "NM_000059.4:c.36del"
# fixes  = [HGVSFix(WARNING, LOWERCASED_MUTATION_TYPE, ...),
#           HGVSFix(WARNING, RESOLVED_GENE_TO_TRANSCRIPT, ...)]

for fix in fixes:
    print(fix.severity.value, fix.code.value, fix.message)
```

Each [`HGVSFix`](../cdot/hgvs/clean.py) has a `severity` (`WARNING` = fixed something unambiguously,
`ERROR` = could not fix), a `code` (`HGVSFixCode`), a human-readable `message`, and the
`original`/`fixed` values. Inspect the list to decide whether to trust the result, log a warning,
or reject the variant.

**Cleaning only (no data provider).** If your input already names a transcript, omit the provider and
build - only string normalisation runs, so no data load is needed:

```python
result, fixes = clean_hgvs_with_transcripts("NM_000059.4 c.316+5G>A")
# result = "NM_000059.4:c.316+5G>A"
```

Useful options:

| Argument | Default | Effect |
|----------|---------|--------|
| `raise_on_errors` | `False` | Raise `HGVSInputError` on the first ERROR-level fix instead of returning it. |
| `annotation_consortium` | `Consortium.REFSEQ` | Hard-filter resolved transcripts to RefSeq (default) or `ENSEMBL`; pass `None` to allow either. (`prefer_consortium` is a deprecated alias.) |
| `fallback_to_longest` | `False` | If no tagged/canonical transcript exists for a gene, fall back to the longest (by spliced transcript length). |
| `tag_priority` | MANE_Select > MANE_Plus_Clinical > RefSeq_Select > Ensembl_canonical | Order used when resolving a gene to a transcript. |
| `ops` | `None` (all) | Restrict which cleaning operations run (see below). |
| `version_fallback` | `None` (off) | Opt in to adjacent transcript-version fallback (see below). |
| `on_unsafe_version` | `UnsafeVersionPolicy.REFUSE` | What to do when a version substitution isn't verified coordinate-safe (see below). |

### Transcript version fallback

Real-world HGVS often names a transcript version your data release doesn't have (e.g. a report cites
`NM_000059.2` but you only ship `.3`/`.4`). This is **off by default** - pass a `VersionStrategy` to
opt in. When set, `clean_hgvs_with_transcripts` picks the best available version and then checks that substituting it
is coordinate-safe (the variant still maps to the same genomic position) before using it. See
[transcript_version_safety.md](transcript_version_safety.md) for how the check works.

```python
from cdot.hgvs import clean_hgvs_with_transcripts, VersionStrategy, UnsafeVersionPolicy

result, fixes = clean_hgvs_with_transcripts("NM_000059.2:c.36del", hdp, "GRCh38",
                                            version_fallback=VersionStrategy.UP_THEN_DOWN)
# .2 absent, only .3/.4 loaded: the substitution can't be verified, so by default
# result = "NM_000059.2:c.36del"   (unchanged)
# fixes[-1].code == HGVSFixCode.REFUSED_UNSAFE_VERSION   (ERROR)

result, fixes = clean_hgvs_with_transcripts("NM_000059.2:c.36del", hdp, "GRCh38",
                                            version_fallback=VersionStrategy.UP_THEN_DOWN,
                                            on_unsafe_version=UnsafeVersionPolicy.SUBSTITUTE)
# result = "NM_000059.3:c.36del"
# fixes[-1].code == HGVSFixCode.USED_ADJACENT_VERSION_COORD_UNVERIFIED   (WARNING)
```

Every cdot data provider (`JSONDataProvider`, `RESTDataProvider` and other `LocalDataProvider`
subclasses) implements the safety check, so one of these codes is reported:

| Situation | `result` | `HGVSFix` code | Severity |
|---|---|---|---|
| Substitute verified coordinate-safe | rewritten | `USED_ADJACENT_VERSION_COORD_SAFE` | WARNING |
| Not verified, `on_unsafe_version=REFUSE` (default) | unchanged | `REFUSED_UNSAFE_VERSION` | ERROR |
| Not verified, `on_unsafe_version=SUBSTITUTE` | rewritten | `USED_ADJACENT_VERSION_COORD_UNVERIFIED` | WARNING |

The plain `USED_ADJACENT_VERSION` WARNING only appears with a third-party provider that implements
`get_tx_versions` but cannot return transcript records (no `_get_transcript`), so the safety check
(`is_version_substitution_safe_by_accession`) has nothing to compare.

Pass a `genome_build` as well as the `data_provider`. The safety check can only be verified when
the requested version's structure is known (it is loaded in some build, eg from an all-builds JSON
file or the REST server), or, when it is absent from all loaded data, by checking that the held
versions on either side of it agree in `genome_build`. A single-build JSON file doesn't hold the
requested version, so without a `genome_build` every substitution is reported as unverified and,
under the default policy, refused. Even with a build, a requested version older than everything
loaded (as above) has nothing below it to compare and is refused. The strategies are:

| `VersionStrategy` | Behaviour |
|-------------------|-----------|
| `UP_THEN_DOWN` | Prefer higher versions first, then lower (default for the helper). |
| `CLOSEST` | Nearest version by absolute distance (ties prefer the higher one). |
| `LATEST` | Always the highest available, ignoring the requested version. |

If the requested version exists it's left untouched (non-destructive); if the accession has no
versions at all an ERROR fix is returned. Call `resolve_transcript_version()` directly for the same
behaviour outside `clean_hgvs_with_transcripts`. Both rely on the data provider's `get_tx_versions(accession)`
(implemented by `JSONDataProvider` and `RESTDataProvider`; the REST version uses the versionless
`/transcript/<ac>` lookup and warms the cache with every returned version).

A transcript accession with no version (`NM_000059:c.36del`) gets its latest version, with a
`RESOLVED_VERSIONLESS_TRANSCRIPT` WARNING, but only if every version held gives the same coordinate
at the cited position. Otherwise it is left unchanged with a `REFUSED_UNSAFE_VERSION` ERROR listing
the versions that differ (`on_unsafe_version` does not apply). It never switches to another
transcript of the gene.

### `clean_hgvs` - string cleaning with op selection

`clean_hgvs_with_transcripts` calls `clean_hgvs()` for the string-fixing half. Call it directly when you want only the
pure-string normalisation (no provider, no gene resolution) and fine control over which operations
run via the `ops` set of `HGVSCleanOp`:

```python
from cdot.hgvs.clean import clean_hgvs, HGVSCleanOp, ALL_CLEAN_OPS

# Allowlist: only strip whitespace
cleaned, fixes = clean_hgvs(messy, ops={HGVSCleanOp.STRIP_WHITESPACE})

# Blocklist via set algebra: everything except stripping the protein suffix
cleaned, fixes = clean_hgvs(messy, ops=ALL_CLEAN_OPS - {HGVSCleanOp.STRIP_PROTEIN_SUFFIX})
```

Ops always run in the canonical pipeline order regardless of set order. Some ops rely on the output
of an earlier one, eg `LOWERCASE_MUTATION_TYPE` only looks after the colon, which
`RECONSTRUCT_STRUCTURE` inserts when it is missing. Selecting an op without the ops it relies on still
runs it, but warns with `HGVSCleanOpWarning`, as some inputs it would otherwise fix are left alone.
Silence it with the standard `warnings` filters if that is what you want. Pass `validate=False` to skip
the ERROR-level validation pass when you only want normalisation.

#### Operations

The `HGVSCleanOp` members, in the order they run. Each records an `HGVSFix` when it changes the string.

| Operation | What it does | Example |
|-----------|--------------|---------|
| `STRIP_SURROUNDING_PUNCTUATION` | Strip wrapping quotes and backticks, and trailing punctuation | `"NM_000059.4:c.68del"` → `NM_000059.4:c.68del` |
| `REPLACE_UNICODE_DASH` | Replace a typographic dash from a word processor with `-` | `NM_000059.4:c.67–2A>G` → `NM_000059.4:c.67-2A>G` |
| `STRIP_PROTEIN_SUFFIX` | Drop a protein description after the variant | `NM_000059.4:c.316+5G>A p.Arg106*` → `NM_000059.4:c.316+5G>A` |
| `STRIP_CONTIG_NAME` | Drop a chromosome name before its own accession (one that doesn't match the accession is left) | `chr13 NC_000013.11:g.32316528del` → `NC_000013.11:g.32316528del` |
| `STRIP_BUILD_NAME` | Drop a genome build name before the accession | `GRCh38.p2 NM_000059.4:c.68del` → `NM_000059.4:c.68del` |
| `STRIP_LEADING_JUNK` | Drop stray characters before the accession | `#NM_000059.4:c.68del` → `NM_000059.4:c.68del` |
| `FIX_SYMBOL_BEFORE_ACCESSION` | Put a gene symbol written before the accession in parentheses after it | `BRCA2 NM_000059.4:c.68del` → `NM_000059.4(BRCA2):c.68del` |
| `FIX_SPACE_BEFORE_KIND` | Replace a space before the kind with a colon | `BRCA2 c.68del` → `BRCA2:c.68del` |
| `STRIP_WHITESPACE` | Remove all whitespace and non-printable characters | `NM_000059.4: c.68del` → `NM_000059.4:c.68del` |
| `ADD_N_PREFIX` | Restore a missing `N` in the accession prefix | `M_000059.4:c.68del` → `NM_000059.4:c.68del` |
| `ADD_TRANSCRIPT_UNDERSCORE` | Restore a missing underscore in the accession | `NM000059.4:c.68del` → `NM_000059.4:c.68del` |
| `FIX_MULTIPLE_COLON` | Collapse a doubled colon | `NM_000059.4::c.68del` → `NM_000059.4:c.68del` |
| `FIX_GENE_WRAPPER` | Fix a gene symbol between extra colons or stray parentheses | `NM_000059.4:(BRCA2):c.68del` → `NM_000059.4(BRCA2):c.68del` |
| `FIX_MULTIPLE_DOT` | Collapse a doubled dot | `NM_000059..4:c.68del` → `NM_000059.4:c.68del` |
| `FIX_MULTIPLE_UNDERSCORE` | Collapse a doubled underscore | `NM__000059.4:c.68del` → `NM_000059.4:c.68del` |
| `FIX_PREFIX_COLON` | Fix a colon in the accession prefix | `NM:_000059.4:c.68del` → `NM_000059.4:c.68del` |
| `FIX_MULTIPLE_KIND` | Collapse a doubled kind | `NM_000059.4:c.c.68del` → `NM_000059.4:c.68del` |
| `FIX_SEPARATOR_TYPO` | Fix the wrong character in place of the colon, the kind's dot or the `>` of a substitution | `NM_000059.4;c.68del` → `NM_000059.4:c.68del` |
| `DROP_EMPTY_VERSION` | Drop the dot of an empty transcript version | `NM_000059.:c.68del` → `NM_000059:c.68del` |
| `DROP_DEL_DUP_COUNT` | Drop a redundant base count after a ranged del/dup (one that contradicts the range is an error, and left) | `NM_000059.4:c.1315_1337dup23` → `NM_000059.4:c.1315_1337dup` |
| `STRIP_UNBALANCED_BRACKETS` | Strip unbalanced brackets (balanced ones are valid, eg uncertain ranges) | `NM_000059.4:c.68del)` → `NM_000059.4:c.68del` |
| `RECONSTRUCT_STRUCTURE` | Rebuild `transcript(gene):kind.variant`: insert a missing `:` or `.`, fix the case of the accession and kind | `nm_000059.4C.68del` → `NM_000059.4:c.68del` |
| `LOWERCASE_MUTATION_TYPE` | Lowercase the mutation type, leaving gene symbols alone | `NM_000059.4:c.68DEL` → `NM_000059.4:c.68del` |
| `UPPERCASE_BASES` | Uppercase the bases of an edit | `NM_000059.4:c.123delg` → `NM_000059.4:c.123delG` |
| `FIX_LEGACY_SUBSTITUTION` | Rewrite a legacy substitution, with the reference base before the position | `NM_000059.4:c.G68A` → `NM_000059.4:c.68G>A` |
| `ADD_MISSING_KIND` | Add a missing kind where the accession type makes it unambiguous | `NM_000059.4:68del` → `NM_000059.4:c.68del` |
| `FIX_GENE_TRANSCRIPT` | Swap a gene symbol and transcript that are the wrong way round | `BRCA2(NM_000059.4):c.68del` → `NM_000059.4(BRCA2):c.68del` |
| `DROP_GENOMIC_REF_IN_PARENS` | Drop a genomic accession in the gene symbol's parentheses (or the transcript, for a `g.` description) | `NM_000059.4(NC_000013.11):c.68del` → `NM_000059.4:c.68del` |

Restoring an accession prefix that was dropped completely (`000059.4:c.68del` → `NM_000059.4:c.68del`)
needs transcript data, so only `clean_hgvs_with_transcripts` does it, when it is given a data provider.

## Read-ahead batch retrieval

The biocommons HGVS `Interface` is **one transcript at a time**: each `c_to_g` (etc.) triggers a
single `/transcript/<ac>` lookup that's then reused for `get_tx_info` / `get_tx_exons` / .... For a
local `JSONDataProvider` that's all in memory, so it's already fast. But for the `RESTDataProvider`,
processing N variants means N sequential HTTP round-trips - the latency dominates.

When you know the transcripts up front (bulk processing a file of variants), warm the cache first
with `prefetch()`. Every later lookup is then a cache hit - **no change to how you call biocommons HGVS**:

```python
from cdot.hgvs.dataproviders import RESTDataProvider

hdp = RESTDataProvider()  # cdotlib.org

# Warm the cache in one round-trip
hdp.prefetch(["NM_001637.3", "NM_000059.4", "NM_007294.4"])

# ... now run your AssemblyMapper / c_to_g loop as usual; all cache hits
```

### From a list of HGVS strings

If you have HGVS strings rather than bare accessions, `prefetch_from_hgvs()` extracts the accessions
for you (running `clean_hgvs` first so messy input still yields a usable accession). Gene-only HGVS
and genomic `NC_` references are skipped:

```python
variants = ["NM_001637.3:c.1582G>A", "NM_000059.4:c.316+5G>A", "BRCA2:c.36del"]
hdp.prefetch_from_hgvs(variants)   # prefetches NM_001637.3 and NM_000059.4; skips the gene-only one
```

### How it fetches (batch vs concurrent)

`prefetch()` has two strategies:

- **Batch (default).** POSTs the whole accession list to the cdot_rest batch `POST /transcripts`
  endpoint in a **single round-trip**. Versionless accessions (e.g. `NM_000059`) are expanded
  server-side to *every* available version - handy for warming the version-bump path.
- **Concurrent fallback.** Servers without the batch endpoint (older cdot_rest) automatically fall
  back to a thread-pool of single `/transcript/<ac>` requests, turning N sequential round-trips into
  `ceil(N / max_workers)` waves. Force this with `batch=False`; tune the pool with `max_workers`
  (default 10). Note: the fallback does **not** expand versionless accessions - pass exact versions.

```python
hdp.prefetch(accessions, batch=False, max_workers=20)
```

Already-cached accessions are skipped, missing/404 transcripts are cached as `None` (matching normal
lookup behaviour, so a prefetch miss is never fatal), and the call returns the number of transcripts
added to the cache.

> Batch prefetch needs a cdot_rest server with the `POST /transcripts` endpoint
> ([SACGF/cdot_rest#9](https://github.com/SACGF/cdot_rest/pull/9)). Older servers transparently use
> the concurrent fallback.

## See also

- [Biocommons HGVS examples](examples_biocommons.md)
- [JSON data format reference](json_data_format.md)
- [Coordinates & exon alignments](coordinates_and_exons.md)
