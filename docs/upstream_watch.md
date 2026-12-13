# Upstream watch: things we carry until upstream catches up

Each row is a copy, workaround or pin that exists only because an upstream fix has not shipped. The SessionStart hook
(`.claude/hooks/session_start.sh`) prints a line when any `Next check` date has passed; the agent that sees it runs the
row's check, records the date and outcome, and either pushes `Next check` out a month or carries out `When resolved` and
deletes the row. Dates are ISO (`YYYY-MM-DD`) and the hook reads the `Next check` column (the fifth `|`-separated
field), so keep the table shape.

| Item | Waiting on | Last checked | Next check |
|---|---|---|---|
| PAR table | a bioutils release with `bioutils.par` that installs on every Python cdot supports (0.6.2 is `>=3.11,<3.14`, biocommons/bioutils#97) | 2026-12-13 | 2027-01-13 |

## PAR table

`generate_transcript_data/splign_alignments.py:PSEUDOAUTOSOMAL_REGIONS` (added by #329 for #325) hardcodes the chrX and
chrY pseudoautosomal regions of GRCh37 and GRCh38. `bioutils.par` (biocommons/bioutils#88, first released in 0.6.2)
has the same regions, interbase like ours, for GRCh37, GRCh38 and T2T-CHM13v2.0, looked up by contig accession
(`get_par_regions("NC_000023.11")`). The values matched exactly when checked on 2026-12-13.

We can't depend on it yet: 0.6.2 declares `requires-python = ">=3.11,<3.14"`, and cdot supports 3.10 to 3.14 (CI
installs `.[test,build]` on each, and `tests/test_splign_alignments.py` imports `splign_alignments`). The `<3.14` cap
is lifted on bioutils main (biocommons/bioutils#98) but so far only released in the 0.6.3a0 prerelease, which still
needs `>=3.11`.

Check:

```bash
gh release list --repo biocommons/bioutils --limit 3
curl -s https://pypi.org/pypi/bioutils/json | python3 -c "import json,sys; i=json.load(sys.stdin)['info']; print(i['version'], i['requires_python'])"
grep -n "requires-python\|python-version" pyproject.toml .github/workflows/tests.yml
```

When resolved (a final bioutils release with `bioutils.par` whose `requires_python` covers cdot's): either cdot has
dropped Python 3.10 by then, or ask the maintainer whether to drop it (a `CHANGELOG.md` entry, Python 3.10 is end of
life since 2026-10). Then raise `bioutils` to that release (in the `build` extra if only the build scripts use it,
otherwise the core dependencies), build `par_copy` from `bioutils.par.get_par_regions` (pair X and Y by the region
label, the accessions from `get_par_meta(build)["accessions"]`), delete `PSEUDOAUTOSOMAL_REGIONS`, run
`python -m pytest tests/`, and delete this row.
