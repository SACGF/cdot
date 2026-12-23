# Transcript-version safety: the safe version fallback

When an HGVS string cites a transcript version you don't have loaded (e.g. a report says
`NM_000059.2:c.36del` but your data only has `NM_000059.4`), cdot can fall back to the
nearest available version. That is only safe if the substitution is *coordinate-preserving*
— i.e. the coding `c.` position still maps to the **same** genomic coordinate under the
substitute. If it doesn't, the substitution silently changes what the variant means.

This document explains how cdot decides whether a version substitution is safe, the public
API, and the empirical study that the check is built on.

- API entry points: [`clean_hgvs_with_transcripts` / `resolve_transcript_version`](advanced_usage.md), and in
  `cdot.hgvs.version_safety`: `is_version_substitution_safe` (two transcript records) and
  `is_version_substitution_safe_by_accession` (two versioned accessions, via a data provider).
- Reproducible analysis: `paper/scripts/compute_version_stability.py`, which writes the numbers below
  (and in the paper) to `paper/empirical_results/version_stability.csv`.

## The check, in one sentence

> A version bump is accepted as coordinate-preserving when the version's *intrinsic CDS structure*
> (its CDS length plus the lengths of its coding-exon segments in transcript coordinates) is
> unchanged, its alignment gaps match up to the variant's position, and, when both versions are on
> the requested build, their genomic CDS placement is the same.

The structure is almost always the same on every build (98.5% of RefSeq versions, 99.8% of
Ensembl), so it can be read for the requested version from *any* build that holds it, even when
that version is absent from the build you're mapping in. Comparing the requested version's
structure to the substitute's needs no flanking pair, and catches the transient-revert versions
(a coordinate that goes A→B→A) that a genomic-neighbour check is blind to.

## Using it

The fallback is **opt-in** and never silent. Through the one-call entry point:

```python
from cdot.hgvs import clean_hgvs_with_transcripts, VersionStrategy, UnsafeVersionPolicy

result, fixes = clean_hgvs_with_transcripts(
    "NM_000059.2:c.36del",
    data_provider=dp,            # JSONDataProvider or RESTDataProvider
    genome_build="GRCh38",
    version_fallback=VersionStrategy.UP_THEN_DOWN,
)
```

What happens when `.2` is absent:

| Situation | `result` | `HGVSFix` code | Severity |
|---|---|---|---|
| Substitute is structure-verified safe | rewritten to the substitute | `USED_ADJACENT_VERSION_COORD_SAFE` | WARNING |
| Not safe, **`on_unsafe_version=REFUSE`** (default) | **unchanged** | `REFUSED_UNSAFE_VERSION` | ERROR |
| Not safe, `on_unsafe_version=SUBSTITUTE` | rewritten (coordinate may have moved) | `USED_ADJACENT_VERSION_COORD_UNVERIFIED` | WARNING |
| Provider can't assess safety | rewritten | `USED_ADJACENT_VERSION` | WARNING |

The default refuses a substitution that isn't verified coordinate-safe, preserving
exact-variant semantics; pass `on_unsafe_version=UnsafeVersionPolicy.SUBSTITUTE` to apply it
anyway with a "coordinate may have moved" warning. With `raise_on_errors=True`, a refusal is
raised as `HGVSInputError`.

### Lower-level pieces

```python
# Build-independent structure of a transcript record (dict or models.Transcript).
from cdot.hgvs import intrinsic_cds_structure
intrinsic_cds_structure(record)                 # -> ("+", 10257, (228, 4932, ...)) or None

# Verdict for a specific substitution, on the two versions' records (pure).
from cdot.hgvs.version_safety import is_version_substitution_safe
transcript = dp._get_transcript("NM_000059.2")
substitute_transcript = dp._get_transcript("NM_000059.4")
safe, reason = is_version_substitution_safe(transcript, substitute_transcript, genome_build="GRCh38")

# The same on two versioned accessions, fetching the records from a data provider;
# this is what resolve_transcript_version uses, and it adds the genomic-bracket fallback.
from cdot.hgvs.version_safety import is_version_substitution_safe_by_accession
safe, reason = is_version_substitution_safe_by_accession(
    dp, "NM_000059.2", "NM_000059.4", genome_build="GRCh38")
```

(`dp.is_version_substitution_safe(...)` still works but is deprecated and warns.)

`is_version_substitution_safe` reads the requested version's structure from any build that
holds it (cdot all-builds JSON files, or the REST `/transcript/<ac>` view, return every
version across builds). Only when the requested version exists in **no** build does
`is_version_substitution_safe_by_accession` fall back to a probabilistic genomic-bracket check
(`genomic_bracket_safe`: do the held versions either side of the gap agree?). `get_tx_versions(accession, genome_build=...)` restricts the substitution candidate
pool to versions placeable in the target build.

## The evidence

Measured on GRCh38 over consecutive versions of every accession with 2 or more coding versions, in
data release 0.2.42 with cdot 0.3.0: 187,510 RefSeq pairs (104,489 accessions) and 170,081 Ensembl
pairs (164,827 accessions). cdot stores the genome *alignment*, not the sequence, so a version bump
can only move a coordinate if it changes that alignment, which is what is measured. Coding bases are
compared when they have a genomic coordinate in both versions. Anchoring at the start codon means
UTR-only edits count as preserving: drift is reported only when the *coding* alignment moves.

**How often a bump is coordinate-preserving**

| | RefSeq | Ensembl |
|---|---|---|
| coordinate-preserving (every coding base) | **94.2%** | **97.6%** |
| per-variant safety (a random coding base) | 0.959 | 0.986 |
| partial drift (some variants move, some don't) | 1.8% | 0.5% |
| whole-CDS drift | 4.0% | 1.9% |

When a coordinate does move it is usually the **whole CDS** (a re-annotation of the coding region).
*Partial* drift, which moves some variants and not others, is rarer. Drift is concentrated: 8.4% of
RefSeq accessions and 2.4% of Ensembl ever drift, and the 5% of accessions with the most drifting
pairs hold 66.9% (RefSeq) and 100% (Ensembl) of them.

**What the check catches**

| | RefSeq | Ensembl |
|---|---|---|
| drifting bumps refused on the CDS structure alone | 96.6% | 99.7% |
| structure-unchanged bumps that are genomically preserved | 99.8% | 100.0% |
| drifting bumps refused by the whole check | **100%** | **100%** |
| bumps that didn't drift but are refused (false positives) | 1.1% | 0.92% |

The CDS structure does most of the work. The alignment gap and genomic placement steps catch the
drifting bumps it misses. As cdot returns every version in every build, the requested version's
structure is usually readable even when it's absent from the target build.

## Why structural, and not the alternatives

Several other signals were considered and rejected as the *primary* check:

- **Genomic bracketing** ("hold v2 and v4; if they agree, v3 is safe"): a strong signal,
  but it needs a flanking pair and is capped by
  **transient-revert** versions (A→B→A): the two stable flanks agree with each other while
  the requested middle version differs, and a bracket can't see a version it doesn't hold.
  The structural check reads that middle version's changed structure from another build and
  catches it.
- **Single-version alignment-gap flag**: a gapped cDNA→genome alignment is more likely to drift on
  the next bump, but Ensembl transcripts have no gaps, so it says nothing about them. The check
  compares the two versions' gaps instead.
- **Known-unstable blocklist**: as drift is concentrated, a precomputed blocklist is a cheap extra
  defence, but the worst 5% of RefSeq accessions hold only two thirds of it, and it's a denylist, not a
  positive safety proof.
- **Stored-odds model** (`P(safe | features)`): useful for triage and transparency, but a
  *global* probability smears over the dangerous partial-drift case and is never
  deterministic.

The structural check subsumes the useful part of all of these: it is build-independent,
needs no flanking pair, is near-deterministic, and catches the transient reverts bracketing
misses. The genomic bracket survives only as the fallback for the residual case where the
requested version is in no build at all.

## Limitations

- Measured on GRCh38 from a single cdot release; the concentration/percentages are an
  empirical prior, not a guarantee. GRCh37/T2T replication is future work.
- Measures **alignment** drift, not sequence identity — correct for the coordinate question
  (a bump can change sequence without moving a coordinate; those are the safe "identical map"
  cases), but it is not a statement about sequence equality.
- A bump that only *extends* the CDS (same shared region, longer) counts as a structure
  change and is conservatively refused even though a variant in the shared region is fine —
  an acceptable false-negative for a safety gate.
- Structure is not build-portable for 1.5% of RefSeq versions and 0.2% of Ensembl versions.
- Identical CDS structure is not sufficient. An alignment gap (a
  transcript-vs-genome indel) present in one version and not the other shifts every coding
  base downstream of it, so the check also requires the two versions' CDS alignment gaps to
  match (`cds_alignment_gaps`). Gaps are build-specific, so this is exact when both versions
  are placed in the target build and conservative across builds. Given a coding or
  CDS-intronic position, only the gaps before it are compared, as a later one can't move it.
- The check is position-aware. Coding (`c.`) and CDS-intronic positions are covered by the
  CDS structure plus alignment gaps. A 5'UTR (`c.-N`) or 3'UTR (`c.*N`) position additionally
  requires the matching UTR *length* to be unchanged (`utr_lengths`), since UTR annotations
  change between versions far more often than the CDS. A residual edge case remains: two
  versions with the same total UTR length but a different UTR exon *split* could still move a
  UTR-intronic position; covering that needs full non-coding exon structure, not just length.
  Uncertain ranges are handled too (`c.(-30_5)del` touches the 5'UTR).
- Non-coding transcripts (`NR_`, `n.` positions) have no CDS, so they are compared on their
  whole exon structure instead (`intrinsic_exon_structure`: strand plus per-exon transcript
  coordinates), with matching alignment gaps across all exons and, when both
  versions are placed in the target build, the same genomic exon spans. A pair where one
  version is coding and the other is not is never safe. This path has not been measured
  against real releases the way the coding check has.
- The intrinsic structure is build-independent and so is blind to genomic *placement*: a rare
  version re-aligns the same CDS structure to a different locus (eg NM_018263, a ~9.75 kb
  jump). When both versions are loaded this is caught by comparing their genomic CDS maps; for
  the case where the requested version is absent from all loaded data (nothing to compare) a
  small precomputed blocklist of known re-placements is shipped
  (`generate_transcript_data/generate_version_replacement_blocklist.py`). Re-placement is a
  genomic property and so build-specific (a pair can re-place in one build but not the other),
  and the blocklist is keyed without a build and applied in every build, so it is generated as
  the union of re-placements found across GRCh37 and GRCh38. On the 0.2.33 RefSeq release this
  is 74 substitutions across 22 transcripts.

## Reproduce

```bash
python paper/scripts/compute_version_stability.py \
    --refseq-grch38 cdot-0.2.42.refseq.GRCh38.json.gz \
    --ensembl-grch38 cdot-0.2.42.ensembl.GRCh38.json.gz \
    --refseq-allbuilds ... --ensembl-allbuilds ...
```
