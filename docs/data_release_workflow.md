# Building a data release (maintainers)

How official cdot transcript data releases are built and published. This is maintainer
documentation: users get data from the [GitHub releases](https://github.com/SACGF/cdot/releases)
or the REST API and never need any of this. To build data for yourself locally, see
[create data from scratch](create_data_from_scratch.md).

Data releases are built by the [`data-release` GitHub Actions workflow](../.github/workflows/data_release.yml),
which runs the [Snakemake pipeline](../generate_transcript_data/Snakefile) on hosted runners and
uploads the results to a **draft** release for manual validation. Nothing is public until the draft
is published: draft releases are invisible to the releases API, so `cdot.data_release` clients
cannot see the files until you press Publish.

## Release cycle

1. Update [`generate_transcript_data/cdot_transcripts.yaml`](../generate_transcript_data/cdot_transcripts.yaml)
   with any new sources (new Ensembl release, new RefSeq annotation release). Sources are merged in
   YAML order, later entries override earlier ones for the same transcript version, so position
   matters (see the comments in the file). [Checking for new sources](checking_for_new_sources.md)
   has a script that compares the yaml against the upstream listings, and what to change for each
   kind of new source.
2. Bump `JSON_SCHEMA_VERSION` in
   [`generate_transcript_data/json_schema_version.py`](../generate_transcript_data/json_schema_version.py)
   and move the `[unreleased]` entries in [`CHANGELOG-data.md`](../CHANGELOG-data.md) under a heading
   for the new version. The version is embedded in every output filename and becomes the release tag
   (`data_v<version>`).
3. Push to main, then start the workflow: GitHub → Actions → "data-release" → "Run workflow"
   (or `gh workflow run data-release`). A full build parses every source and takes a few hours;
   the matrix runs one job per source file.
4. When the run finishes, read its summary page. It shows:
   - whether the merge printed the "different coding coordinates" report (transcripts whose codon
     coordinates differ between builds; the stale build coordinates are dropped, see
     [#54](https://github.com/SACGF/cdot/issues/54) for why the remaining cases are expected), and
   - per-file `url_counts`, how many transcripts each source contributed to each released file.
     Compare against the previous release's notes: a source whose count collapses indicates an
     import problem (this is how the missing-UTA regression in 0.2.33 would have been caught,
     [#95](https://github.com/SACGF/cdot/issues/95)).
5. Spot-check the draft release files, then Publish. Publishing creates the `data_v<version>` tag
   and makes the release visible to `cdot.data_release` clients. There is no tag-first flow: the
   tag is a product of publishing, not a trigger.
6. The cdotlib.org REST server ([cdot_rest](https://github.com/SACGF/cdot_rest)) loads the new
   release itself within a day: a daily timer runs `import_transcript_json latest --clear`, which does nothing if that
   release is already loaded.
   This only works if the cdot installed on the server reads the data's schema major.minor, so a
   schema bump needs cdot upgraded there first. See also the next section.

## When the data needs a newer client on the server

The REST server builds its indexes (eg the per-contig transcript interval trees used for region
queries) at import time, with the cdot client installed on it, and `import_transcript_json latest` imports
each data version only once. If a release has data that only a newer client indexes (eg `alt_alignments` in
data 0.2.37, which client 0.2.38 adds to region queries), release in this order:

1. Release the client to PyPI.
2. Bump cdot in cdot_rest (`requirements.in`, then `uv pip compile --upgrade-package cdot` for
   `requirements.txt` and `requirements-test.txt`) and deploy it to cdotlib.org.
3. Publish the data release.

If the data was published first, the server keeps the version indexed with the old client. After
deploying, run `import_transcript_json latest --clear --force` on the server to
reload it. The API returns 503 while it loads, about 20 minutes.

## Retrying failures

Individual jobs fail occasionally (source download hiccups, UTA server outages). Two mechanisms:

- **Same commit**: while the fix needs no code change, `gh run rerun <run-id> --failed` reruns just
  the failed jobs and everything downstream, reusing successful artifacts. Note reruns always use
  the run's original commit.
- **New commit**: if the fix required a code change, start a new run and pass the previous run's ID
  as the `reuse_run_id` input. Each parse job first tries to download its output from that run's
  artifacts; if present, Snakemake sees the output already exists and does nothing, so only the
  sources that actually failed (plus merge and the draft) are rebuilt. Artifacts are kept for
  7 days. This only works at the same data version, a version bump changes every filename and
  forces a full reparse.

## Pipeline notes

- One matrix job per source in `cdot_transcripts.yaml` (~77 jobs), capped at 10 in parallel so
  NCBI/Ensembl do not drop us for opening too many connections.
- The NCBI gene info file (Entrez summaries) is built once and shared via an artifact. Its filename
  embeds a date; the workflow pins `CDOT_GENE_INFO_DATE` so jobs straddling midnight agree on it.
- The UTA export query aggregates server-side for ~17 minutes before returning any rows. The psql
  connection sends TCP keepalives so NAT (on hosted runners and elsewhere) does not drop it during
  the silent phase, runs `ON_ERROR_STOP` so a partial export fails the rule instead of leaving a
  truncated CSV, and retries twice for transient outages.
- The merge/combine steps peak around 4-6 GB RAM, well within the 16 GB on hosted runners.
- Assets attached to the release are the two all-builds files, the six per-build merged files, and
  the newest 2 annotation releases of each consortium and build as individual per-source files.
  [`release_assets.py`](../generate_transcript_data/release_assets.py) lists them from
  `cdot_transcripts.yaml`, for the workflow and for
  [`github_release_upload.sh`](../generate_transcript_data/github_release_upload.sh) (the pre-CI
  manual upload script). The merge log and generated release notes are kept in the run's
  `release-files` artifact.
- RefSeqGene alignments with an `I` and `D` of the same length a few bases apart (gaps placed at
  different ends of a repeat, #280) are written as a match where the transcript and `NG_` bases are
  the same. The comparisons are stored in the `refseqgene_repeat_gaps` build input release
  (`repeat_gaps_url` in `cdot_transcripts.yaml`, treated as empty until it exists). The RefSeq
  combine step fetches the bases of any pair not in it from NCBI E-utilities (about 2 requests a
  pair, under 3 a second) and writes all the comparisons to `refseqgene_repeat_gaps.tsv.gz` in the
  `release-files` artifact. When that has new rows, upload it to the `refseqgene_repeat_gaps`
  release, replacing the old file.
