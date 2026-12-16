# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## Next (written 2026-12-16, after the final re-measure)

1. He sends the print to the co-authors: `output/cdot_2026-12-16.{pdf,docx}` and
   `output/cdot_supplementary_2026-12-16.{pdf,docx}`, built from `main` at 242829c.
2. Fold in their comments; re-measure again only if they need new or different facts.
3. Clear old run files on /data (99% full) once he is happy with the facts: the detached
   `/data/cdot/paper-remeasure-worktree-*` worktrees, the 2026-10 pass tables under
   `/data/clinvar/2026-10/remeasure-2026-12-09/`, and the 2026-10 VCV XML (6 GB).

Final re-measure: done 2026-12-15 (PyPI cdot 0.2.42, published data_v0.2.41, ClinVar 2026-12,
web services on 1,000 pairs). Facts committed (0dc92d3), PROVENANCE "Current snapshot" updated,
51/51 claims pass. Run files: worktree `/data/cdot/paper-remeasure-worktree-final-2026-12-15`,
work dir `/data/clinvar/2026-12/remeasure`, log `/data/clinvar/2026-12/remeasure.log`.

- The first attempt ran out of memory (8 forked workers of `submitted_pass_cdot`); resumed with
  `workers: 4` in a 12 GB cgroup (`/data/clinvar/2026-12/run_remeasure_resume.sh`). The Snakefile
  now has `resources: mem_mb` per heavy rule and `paper/profiles/default/` an 11 GB budget (2c0bf97).
- VariantValidator returned 503/500 for 26 consecutive requests (an outage); the rule was run again
  and they resolved (99.8%). Its one wrong answer (`NM_014747.2:c.379C>T`, 4 bases off) is a VVTA
  GRCh38 alignment that numbers the transcript from 0 and drops 4 unaligned 5' bases. Noted on
  SACGF/cdot_private#1 to raise with VariantValidator later; he decided not to mention it in the
  paper (send reviewers the issue if asked).
- Gone through with him: only the claim `uta_remote_round_trip_pct < 5` changed (now `< 10`, it
  measures 3 to 5.4%, 242829c). Everything else moved by noise.
- References checked 2026-12-16 (d630157): every DOI resolved at doi.org and compared with its
  Crossref record (title, year, journal, volume, pages, authors in order). Wrong DOIs (pointed at
  other papers): Wright2023 (title and authors were also wrong; the real paper is "Importance of
  adopting standardized MANE transcripts in clinical reporting"), Frankish2023, Goldfarb2025 (title
  and co-authors also wrong), Pozo2022 (two papers mixed; now the 2022 APPRIS/MANE paper).
  Wrong authors: Wang2018 (most of the list), Hart2015, Lefter2021. Wrong titles: Hart2020
  (SeqRepo), Park2022. Frankish2023, Goldfarb2025, Pozo2022 and Park2022 are not cited.
  VarFish's paper (Holtgrewe2020) is cited in the Discussion; the other GitHub-only entries
  (LOVD checker, VariantGrid, ferro-hgvs, hgvs-weaver, PyHGVS, bioutils) have no paper. UTA is
  now cited to Hart2015 (Hart2020 is the SeqRepo paper). The print was rebuilt after.
- Author block added under the title in `abstract.md` (2026-12-16), from the list below
  ("Author list"). Still to confirm with him: Lawrence, Andrews, Litster and Kok on all of
  affiliations 1, 2 and 3.

## His feedback on the 2026-12-15 print

Gone through one at a time on 2026-12-15; what he decided is in `rewrite/outline.md`, "Edits of
2026-12-15 (feedback on the print, one at a time)". Left:

1. Update ClinVar from 2026-10 to 2026-12 for the full re-measure: done 2026-12-15 (see Next). Downloaded (md5
   checked) to `/data/clinvar/2026-12/`: `ClinVarVCVRelease_2026-12.xml.gz`,
   `clinvar_20261208.GRCh38.vcf.gz`, `variant_summary.txt.gz` (2026-12-09). Config
   `/data/clinvar/2026-12/remeasure.yaml`: PyPI cdot 0.2.42 venv `/data/cdot/venv-cdot-0.2.42-pypi`,
   `data_dir` `/data/cdot/data_v0.2.41` (links to the draft files, all 21 the same size as the
   published assets), new `work_dir` `/data/clinvar/2026-12/remeasure` (everything recomputed),
   public UTA on. Run `nohup /data/clinvar/2026-12/run_remeasure.sh >
   /data/clinvar/2026-12/remeasure.log 2>&1 &`: it makes a worktree at `main`'s HEAD and runs
   `remeasure` (dry run: 33 jobs, all inputs found). Then section 4's steps (commit the facts,
   `vibepaper diff`). /data has 7.0 GB free (old pass tables deleted 2026-12-15; the run needs about 2 GB); the 2026-10 XML (6 GB) can go once the paper is
   on 2026-12. Public UTA timed out on connect on 2026-12-15: check it is up first.
   The web-service passes (item 6) run in it too (`web_services: true` in that config): about
   1.5 h more, most of it VariantValidator at about 3 s a request.
2. Shariant imported alleles: the new export's facts move at the re-measure (search corpus done).
3. Web services (item 6 of the feedback): `scripts/web_service_pass.py`, rules `web_service_pass`,
   `web_service_batch` and `web_services` (`web_services.csv`). VariantValidator, Mutalyzer and the
   ClinGen Allele Registry: a seeded 1,000 of the submitted ClinVar pairs scored against ClinVar's
   coordinate, one GET at a time (answers cached in `{work_dir}/rest_cache/`); throughput on the
   first 25 committed pairs, 5 passes, one at a time and (`--batch`) through VV's batch (10
   pipe-delimited variants per GET, its recommended maximum) and ClinGen's anonymous bulk
   `POST /alleles?file=hgvs` (does not register; PUT registers and needs a login). Mutalyzer has
   no batch endpoint. ClinGen answers an unknown version with HTTP 500 "Unknown reference": now
   counted as no_data, not an error.
   - **Interim facts committed 2026-12-15** (`empirical_results/web_services.csv`, PROVENANCE
     entry) so he can write the sentences before the re-measure: accuracy on a seeded 50 of the
     ClinVar 2026-10 submitted pairs, VV 100%, ClinGen 82%, Mutalyzer 76%, none wrong (same 50:
     cdot and VVTA 50, UTA 41; ClinGen's 9 misses are old versions, 8 the same ones UTA lacks;
     Mutalyzer's 12 are all `ENOSELECTORFOUND`, the version is not annotated on the current
     chromosome record). Throughput HGVS/s: Mutalyzer 0.56, VV 0.89, VV batch 4.0, ClinGen 3.54,
     ClinGen bulk 44.2 (cdot REST 108, prefetch 571). The final re-measure replaces them.
   - Sentences, he types (2026-12-15): Methods 2 paragraphs, Results Throughput and Results
     ClinVar (in `rewrite/outline.md`) done; `Pawliczek2018` bib entry added. New facts
     `*_no_data_not_current_pct`, `sample_{cdot,uta,vvta}_*` (`score_web_sample.py`, rule
     `web_sample`). Timing changed (his decision, to avoid server-side caches): one-at-a-time rows
     timed on the 1,000 accuracy requests, batch rows on a new 75 committed pairs per pass. Methods
     timing sentence, the "request for every HGVS" Results sentence and the Table 2 caption done.
     `sample_*` cited in the Results ClinVar sentence (his OK).
   - Server-side HGVS resolution on cdot_rest (Redis backend): discussed 2026-12-15, Claude
     advised not now (about local-JSON speed per worker, but it needs sequence and CPU on the
     server, adds little for Python users, and is VV's turf while VV moves to cdot). Not decided.
4. cdotlib.org front page (item 7): cdot_rest #48, PR #49 (versions and alignments). After it is
   deployed: `redis-cli SET alignment_count 2417742` on the server (the next data release sets it).
5. Figure 1: done 2026-12-15 (his OK): code names replaced by plain labels ("HGVS cleaning", "opt-in
   cleaning", "local JSON file", "cdot REST" ...); the caption keeps `clean_hgvs_with_transcripts()`.
6. Supplement: fixed 2026-12-15 (AI text, his OK to fix as Claude thinks best). Tables S1/S2 list
   the releases (`sources.*_release_names`, new in `compute_sources.py`; no per-release counts,
   which would need the full data); Table S7 has every `HGVSCleanOp`; the version-check sentence
   no longer credits the gap step (gapped pairs are skipped); "~0.1" now dp(2); "only 0.0% of
   cited versions" now the submitter-attribution counts; "0 cite an accession absent" now
   "None ..." when 0. Web-service timing added to the Supplementary Methods benchmark paragraph.
7. "network accounts for 101%": fixed in `compute_benchmark.py`, measured in the final re-measure (83%).
    It was a separate `/capabilities` ping (slower than a transcript GET) x requests per HGVS,
    which came to more than the whole time. Now each request is timed during the passes:
    `cdot_rest_wait_pct` and `cdot_rest_wait_ms_per_hgvs` (85% on a 40-pair test) replace
    `cdot_rest_round_trip_pct` in Methods and its claims; the ping is kept for the public UTA
    share and the distant-client estimate. Also fixed: the public UTA's `uta_remote_tps_q3` of 2101
    was 2 passes where every pair errored (the connection dropped) counted as throughput; a pass
    with errors is now run again on a new provider (up to 3 times, then the script stops).
    `vibepaper check` shows the 2 claims on the new facts as missing, and `vibepaper build` stops
    on the missing `cdot_rest_wait_pct`, until the benchmark runs. Wording decided: "the network
    round trip to the server accounts for".


## What's left (2026-12-15, after the release)

Released: cdot 0.2.42 on PyPI (tag v0.2.42), data_v0.2.41 published (Latest), build inputs
`splign_alignments_2026_12` and `ncbi_alignments_2026_12` published, cdot_rest on cdot 0.2.42 and
Django 6.0.11, deployed. The data in the release is byte-identical (uncompressed) to the draft the
second rehearsal measured.

The author's order (2026-12-15): edit the paper, then print it and send it to the co-authors,
then merge to main, then the full re-measure (again if the co-authors change anything).

### 1. Edits: done (2026-12-15)

What he decided and typed is in `rewrite/outline.md`, "Edits of 2026-12-15". The splign
comparison is VVTA only now (`compare_splign_alignments.py` and the rule no longer take
`uta_uri`); rehearsal 2's `splign_comparison.csv` still has the `uta_*` rows, which nothing
cites. Table 1 has NCBI archived and splign as columns. The `no_data` pairs are left as reported
(rehearsal 2: 94 after cleaning, 8 versions placed only on a scaffold in paralogous regions; the
672 was stale). `check` 48/48 and `lint --numbers --unused` clean on rehearsal 2's facts
(`output/facts/` holds them, `uta_*` comparison rows removed).

Table 1's caption says each alignment is counted once. GRCh37 ClinVar pass: considered and skipped
(cdot's lead is on GRCh38).

### 2. Print and send to the co-authors

- Built 2026-12-15 from `main` (rehearsal 2's facts, committed): `output/cdot_2026-12-15.{pdf,docx}`
  and `output/cdot_supplementary_2026-12-15.{pdf,docx}`. He sends it.

### 3. Merge to main: done (2026-12-15)

Merged straight into `main` at his request (no PR: all human edits). `paper/empirical_results/`
holds rehearsal 2's facts (PROVENANCE.md, "Current snapshot"), so CI's paper checks pass; the
print and sending to the co-authors were not done before the merge.

### 4. Final re-measure (on PyPI cdot 0.2.42 and the published data_v0.2.41): done 2026-12-15

After the merge to main. Run it again if the co-authors' changes need new or different facts.

- Make a venv with `pip install cdot==0.2.42` from PyPI (plus what
  `/data/cdot/venv-cdot-0.2.42-local` has), and a config from
  `/data/clinvar/2026-10/remeasure-data-0.2.41-draft-ncbi-splign-client-0.2.42-local.yaml` with that
  `python:` and `data_dir:` a download of the published release (the files are identical to
  `/data/cdot/data_v0.2.41-draft-ncbi-splign`, so a symlinked dir is enough).
- First rename the rehearsal 2 pass tables `remeasure-2026-12-09/cdot-0.2.42_data-0.2.41` (eg
  `...-draft-ncbi-splign-2026-12-14`), or the run reuses them. /data has about 6.5 GB free; each set
  of pass tables is about 0.75 GB.
- Run `remeasure` (about 5.5 h, `--cores 1`, nothing else large at the same time) in a worktree at
  this branch's HEAD, then commit the refreshed `paper/empirical_results/` and PROVENANCE.md
  (README "remeasure"), and check `vibepaper diff` against rehearsal 2's facts
  (`/data/cdot/paper-remeasure-worktree-2026-12-14-ncbi-splign/output/facts`): only timings and
  the remote round trips should move.
- Rehearsal 2 result: 48/48 claims pass, lint clean except the unused `splign_comparison` facts
  (they go once item 2 is typed). `uta_remote_round_trip_pct` was 3.0 (claim says under 5%; it was
  5.4 in an earlier run, network noise, so check it again).

### 5. Then

- Fold in the co-authors' comments (back to 1), print, merge, re-measure.
- Not paper: old drafts, pass tables and the detached `paper-remeasure-worktree-*` worktrees under
  /data can be cleared once the final re-measure is committed (rehearsal 2's,
  `-2026-12-14-ncbi-splign`, is the one its `vibepaper diff` compares against). Branches were
  cleaned up on 2026-12-15 (only `main` is left).

## Next steps (updated 2026-12-14, evening)

Done on 2026-12-14 (afternoon and evening):

- Rebuild run 49206805278 of the draft from `main` passed; its splign check says every version
  with no chromosome alignment was given to splign on all 3 builds. The full draft is in
  `/data/cdot/data_v0.2.41-draft-main` (21 files). `data-draft-0.2.41-splign-test` is deleted.
- His sentences on the paper branch `paper-data-0.2.41-112` (e978fe3, pushed; what he typed is in
  `rewrite/outline.md`, "Methods edits of 2026-12-14" and after):
  - Methods, Data sources: UTA cut; "We also produce our own alignments ..." and "The merged
    historical cdot releases are created using our alignments first ..." (with the "newer copy,
    which contains corrections ..." clause joined back on at his request).
  - Introduction cdot paragraph: "... as well as produces additional alignments with splign, then
    converts them ...".
  - Results coverage: the "gain" sentence names our own alignments; a new sentence comparing them
    with UTA and VVTA (facts `splign_comparison.*`, below). Its first clause, "UTA and VVTA also
    produce some of their own alignments", is wrong for UTA (UTA's are NCBI's): he is to retype it.
  - Abstract: "Data files (JSON.gz) are published under CC0 on the GitHub releases page".
  - Methods sequence paragraph: "... from the original GTF/GFF or our own splign alignments."
  - Discussion limitations, after the "Version substitution is off by default" sentence: "Performing
    our own alignments involves a number of choices and thresholds ..." and the
    `official_alignments_only=True` sentence.
- Table 1 lists "cdot (splign)" rows per build; the RefSeq rows count official alignments only
  (`coverage.*_official_count`, new in `compute_coverage.py`), and their "In latest release" is out
  of those.
- New rule `splign_comparison` (`scripts/compare_splign_alignments.py`, in `COMPUTED_FACTS`):
  cdot's own alignments against UTA's and VVTA's of the same version and contig, exact
  (`uta_agree_pct`, `vvta_agree_pct`) and same exons with the indel allowed to move
  (`*_same_exons_pct`). On the splign files before #345: UTA 17,751 compared, 97.9% / 99.8%; VVTA
  19,205, 97.6% / 99.3%. The UTA set is almost all GRCh37 (17,726), and is NCBI's alignments.
- That comparison found NCBI's archived `knownrefseq_alignments` snapshots
  (`refseq/H_sapiens/alignments/ARCHIVE/all/`, daily until Feb 2024; UTA loaded them 2015 to 2018).
  He wants them in 0.2.41: issue #345, PR #346 (`ncbi-alignments-345`, not merged),
  `generate_transcript_data/ncbi_alignments.py`. Converted on the draft's merged files
  (`/data/cdot/ncbi_alignments_2026_12/`, snapshots in `work/`): GRCh37 51,883 versions on a
  chromosome, GRCh38 2,383; identical to our splign alignment for 98.8% and 98.9% where both exist;
  720 and 263 that splign refused. Uploaded to the draft build input release
  `ncbi_alignments_2026_12` (unpublished: his step, before the data release).
- Draft rebuild from the test branch `data-draft-0.2.41-ncbi-test` (PR #346 plus the
  download-from-draft commit; not for merging): run 49213506701 (`reuse_run_id` 49206805278), was
  still running when this was written.

Next:

1. When run 49213506701 has finished: check its "Check splign alignments" step, download the draft
   to `/data/cdot/data_v0.2.41-draft-main` (replacing the files there).
2. Rehearsal on that draft from a worktree of `paper-data-0.2.41-112` (same setup as before: rename
   the old pass tables `remeasure-2026-12-09/cdot-0.2.42_data-0.2.41` to `...-draft-2026-12-14`;
   rebuild `/data/cdot/venv-cdot-0.2.42-local` from `main`; config
   `/data/clinvar/2026-10/remeasure-data-0.2.41-draft-client-0.2.42-local.yaml`; driver
   `/data/cdot/splign_2026_12_14/run_rehearsal.sh`; symlink `.venv`). `/data` has about 9 GB free:
   the snapshots in `/data/cdot/ncbi_alignments_2026_12/work` (about 400 MB) can go once #346 merges.
   Run nothing else large at the same time.
3. Then with him, one at a time, on the rehearsal's numbers: #345 shrinks the splign alignments
   (GRCh37 from about 56k to about 4k), so Table 1's splign rows, the Results comparison sentence
   (its first clause to retype; most of what it compared is now NCBI's own alignment) and the
   "gain" sentence move. Introduction and Methods may want NCBI's archived alignment files named as
   a source; the supplement's Data sources list needs them (AI text). Whether the 673 `no_data`
   pairs on `ambiguous` versions are fixed by the 720 GRCh37 versions NCBI has.
4. Still owed from the list of 2026-12-14: the VVTA sentences (review item 5: cdot now about 99.8%
   against VVTA 99.5%, VVTA-only pairs 17,252 to 754); his yes/no on moving "This gain comes
   from ..." after the first comparison (it follows the RefSeq-only one, where Ensembl adds
   nothing) and on using `refseq_grch38_official_count` in "just over a third"; the abstract's
   sources sentence was left without splign (over 150 words).
5. He merges #344 and #346, publishes `splign_alignments_2026_12` and `ncbi_alignments_2026_12`,
   releases cdot 0.2.42 and data 0.2.41, then the final re-measure on PyPI 0.2.42 (Numbers), then
   the paper branch merges with its facts.

Not decided yet (2026-12-14), my suggestion is after 0.2.41: #335 (moves 10 submitted pairs), #283
(about 2 to 3 days; step 1, measuring how many transcripts differ, is cheap and could run first).

## Where we are (2026-12-12, end of the session on the review sentences)

Done with him, one at a time (what he typed is in `rewrite/outline.md`):

- Item 1: "(without cleaning or version substitution)" in Methods. The versions sentence
  moved to the Evaluation opener and says "latest UTA"; Results says "the latest 2024 UTA
  release". The supplement part of item 1 is still to write (with item 8).
- Item 2: nothing to do, the fold figures are facts.
- Item 3: the prefetch sentence ("{pct} of the throughput of local JSON"), the Methods
  sentences on where the client and servers were (round trip shares and the estimate for
  a distant client, all facts, with claims), the load sentence with file size and memory,
  and the abstract uses the measured multiplier. Table 2's caption has the date.
- Item 4: the false positive sentence and Supplementary Table S9, "believe we are the
  first to" cut (the sentence stays in Methods), and the Introduction sentence.
- Item 5: he decided to benchmark VVTA (below). His view of cdot's benefit against it:
  coverage, ease of use (a JSON file against a PostgreSQL dump) and REST. He writes the
  VVTA sentences when the facts are in.

Not started: item 8 (Figure 2 caption and pointer), item 9 (Discussion limitations), the
smaller questions under "To tell him or ask him", the submission statements.

Running or owed on the agent VM:

- The VVTA submitted pass is done (`vvta_2025_02`, 2026-12-12) and its facts are in
  `clinvar_submitted.csv`, `clinvar_submitted_by_year.csv` and `versions.csv`, computed with
  the cdot 0.2.41 and UTA pass tables (their facts did not change). Figure 2 has the third
  series and its caption names VVTA. VVTA matched 99.5% of the submitted pairs, cdot 99.2%
  and UTA 81.9%; VVTA holds 99.9% of the non-current versions cited, cdot 100.0%.
- The pairs where they disagree are in
  `/data/clinvar/2026-10/remeasure-2026-12-09/cdot-0.2.41_data-0.2.40/submitted_cdot_vs_vvta.csv`
  (25,209). VVTA matched 17,252 that cdot did not: 17,176 of them cite one of 232 transcript
  versions that NCBI's historical alignments place only on a patch or alt scaffold and VVTA
  aligned to the chromosome itself (this is most of Table S8's largest class, 17,806). cdot
  matched 7,700 that VVTA did not (VVTA has no data for 4,781, a different coordinate for
  2,689, an error for 230), over 239 transcripts. With chromosome alignments for those 232
  transcripts cdot would match about 99.8%. Not looked at: the 2,689 where VVTA gives a
  different coordinate.
- The 55 where cdot gives a different coordinate and VVTA matches (checked 2026-12-13) are on 5
  transcripts: `NM_015120.4` 39, `NM_030582.3` 7, `NM_002111.8` 5, `NM_032790.3` 3,
  `NM_001288954.1` 1. On the first 4, cdot's alignment (NCBI's current GFF) puts an indel in a
  repeat at a different place than VVTA's splign alignment, and ClinVar's coordinates follow
  VVTA's. Eg `NM_015120.4`: GFF `M185 I3 M250`, VVTA `146=3D289=`, so `c.48G>A` (transcript
  base 159, between the 2) is 3 bases apart. Not a cdot conversion bug.
- Still owed for VVTA: the `historical` (Shariant) run, the Table 2 row and the supplement
  text (passes, by-era), which are AI text, and his sentences (item 5: 2 Introduction
  sentences and its last paragraph, the Methods versions sentence and performance
  paragraph, Results coverage, the 2 ClinVar parentheses, the Shariant sentence, the
  throughput sentence, the abstract, Discussion). The VVTA facts are under `unused_ok` in
  `paper.toml` until then. The abstract's accuracy sentence compares with UTA only; a
  reader who knows VVTA will find it matches 99.5%.
- VVTA throughput is measured: 194 transcripts per second locally against UTA's 186 and
  cdot's 739 (`vvta_local_*` and `cdot_local_vs_vvta_local_ratio` in `benchmark.csv`, taken
  from a run of 2026-12-12 with `skip_uta_remote=true`, whole output kept at
  `/data/clinvar/2026-10/remeasure-2026-12-09/benchmark-2026-12-12-vvta-run.csv`).
- The rest of the committed `benchmark.csv` is the measurement of the morning of
  2026-12-12 with the file size and memory measured by hand and the derived facts added.
  Its public UTA row is on `uta_20210129b` (the library default), not `uta_20241220` as
  Methods says. 2 `benchmark` runs with the public row on `uta_20241220` both hung: about
  20 minutes in, the connection to the public server went silent and never came back.
  The script now sets TCP keepalives, a user timeout and a 2 minute `statement_timeout` on
  the public connection, so a stuck query fails and the pair counts as an error. In the
  rehearsal of 2026-12-14 (Numbers) the public row on `uta_20241220` ran to the end (25
  pairs, 0.09 HGVS/s). If he would sooner keep the library default for the public
  row, revert `UTA_REMOTE_URL` in `compute_benchmark.py` and have Methods say so.
- The network share of cdot REST (his Methods sentence, "the network accounts for {pct} of
  the time") is fragile. The round trip is the median of 20 trips timed apart from the
  resolution run; in the afternoon run it was 14.7 ms against about 9 ms in the morning,
  which made the share 119%. Proposed and not yet agreed: time more round trips,
  interleaved with the run. A `[[check]]` that the share is under 100% would catch it.
- An Ensembl benchmark (he asked 2026-12-12, not decided whether it goes in this paper;
  SACGF/cdot_private#5).
  ClinVar has none: 0 of the 3,245,277 submitted pairs cite an ENST. An Opus search found 2
  usable sources. (1) ClinVar pairs restated on MANE Select ENSTs from the MANE summary
  table: independent coordinate, current versions and MANE transcripts only. (2) The
  ClinGen Allele Registry: versioned ENST HGVS including old versions, GRCh37 and GRCh38,
  but the Registry computed both sides, and its terms of use were not read. The existing
  `clinvar_hgvs_ensembl*.tsv` pairs were made the second way. VVTA is the tool to compare
  with, and its Ensembl alignments are under method `genebuild`, not `splign`. GDC MAFs
  are VEP on both sides; GENIE and COSMIC do not allow redistribution.

## For the author

- Abstract: Motivation and Results were 156 words before the edits of 2026-12-12, which
  added about 5. The author guidelines recommend a maximum of 150
  (`bioinformatics_submission_guide.md`). Trim after the item 1 and item 3 edits.
- Score the main text on Pangram again. It scored 100% human on 2026-12-09, and every
  section has gained sentences he typed since.
- Read the reworked supplement.
- He does not mind "x" ("7.3x", "830x") and "vs" and will let the journal's editor change
  them.
- Author list. Given by him on 2026-12-12, in this order, and checked against the Shariant
  paper (Tudini 2022, author list from Europe PMC):
  David M Lawrence, Emma Tudini, James Andrews, Thomas Litster, Chung Hoow Kok,
  Hamish S Scott, Amanda B Spurdle.
  - Spurdle is "Amanda B Spurdle" in the Shariant paper (he typed it without the B).
  - Litster and Kok are not authors of the Shariant paper, so their names are as he gave
    them and are not checked.
  - Tudini and Spurdle: QIMR. The Shariant paper has "Population Health, QIMR Berghofer
    Medical Research Institute, Brisbane, QLD 4006, Australia".
  - Adelaide affiliations as he gave them: (1) Centre for Cancer Biology, Adelaide
    University and SA Pathology, Adelaide 5000, Australia; (2) Data and Bioinformatics
    Innovation, Department of Genetics and Molecular Pathology, SA Pathology, Adelaide
    5000, Australia; (3) Department of Genetics and Molecular Pathology, Centre for Cancer
    Biology, SA Pathology, Adelaide 5000, Australia. Scott is 1 and 3. Lawrence, Andrews, Litster and Kok are read as
    having all of 1, 2 and 3 (his paste listed the 3 under "Dave, James, Thomas, Chung
    are"); confirm with him. The Shariant paper writes "Adelaide, SA 5000, Australia".
  - Corresponding author: David M Lawrence (2026-12-12), email filled in `abstract.md`.
    He asked whether that is fine for a less senior author; it is common for the author
    who did the work, and worth confirming with Scott and Spurdle. Nobody outside the
    group is on his list. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
  - In the paper since 2026-12-16 (`abstract.md`, under the title).

## Review of 2026-12-11

He answered all 10 items on 2026-12-12. The text edits that needed no new number were
applied that day (what he typed is in `rewrite/outline.md`, "Review edits of 2026-12-12").
The runs and new facts are SACGF/cdot_private#4, on the agent VM. What is left:

Waiting on cdot 0.2.42 (#318, `fix_hgvs()` renamed `clean_hgvs_with_transcripts()`, on
`main` since 2026-12-12 as c98dc59; the release to PyPI is his to make, and #318 his to
close):

- The paper cites 0.2.42, Zenodo archives 0.2.42, and the long passes of cdot_private#4
  run on it.
- The paper scripts call `clean_hgvs_with_transcripts()`, so they need cdot 0.2.42 (on
  0.2.41 the name does not exist).
- Figure 1B (the SVG) still shows `clean_hgvs()`. The caption says
  `clean_hgvs_with_transcripts()`. The drawing is his to change, or to tell an agent to.
- Methods needs a few words from him saying the synthetic set went through `clean_hgvs()`
  with no transcript data. Confirm which function the production corpus run used
  (Table 3's last row needs a provider).

His sentences, to bring to him one at a time with the numbers. The numbers exist now,
measured on cdot 0.2.41 on 2026-12-12; the final re-measure on 0.2.42 may move a last
digit, so the sentences use facts and can be typed before it:

1. ClinVar submitted-string comparison. Both passes re-run with
   `ChainedSeqFetcher(SeqRepo, FastaSeqFetcher)`, so "The HGVS engine and sequence source
   were held consistent" covers this test and no FASTA vs SeqRepo sentence is needed.
   The Methods words are in ("without cleaning or version substitution"). Still to write,
   placement agreed: in Results a
   clause that UTA is the latest release (December 2024) against October 2026 ClinVar; in
   the supplement (AI text) where the unmatched pairs come from, why UTA is lower on
   2021-2026 (not UTA's age: pairs first submitted in 2024 and 2025 that cite older
   versions, see item 8 for the corrected cause), and that the "residual 0.7%" and Table S8
   are what is left after cleaning and substitution rescued 1,471 more. The supplement
   already says both passes read sequence from SeqRepo, then the genome FASTA.
4. Version substitution. The Results sentence is in (all that moved, false positive rates
   0.03% and 1%, counts in Supplementary Table S9). Not looked at: why Ensembl has 102
   refusals of pairs that did not move against 6 for RefSeq. "We believe we are the first" is cut and the
   sentence stays in Methods. The Introduction
   sentence is in, after the substitution motivation.
5. VVTA is benchmarked beside UTA (his decision, 2026-12-12). The scripts and rules are in:
   `submitted_pass_vvta`, `vvta_grch38_acs`, `--vvta-pass` in the aggregate (facts
   `clinvar_submitted.vvta_resolved_pct`, `not_current_in_vvta_pct`, `era_*_vvta_pct`, and
   `y*_vvta_pct` for Figure 2's third series), `benchmark_historical.py`
   (`historical.vvta_resolved_pct`), `coverage.vvta_*`, `versions.vvta_version`, config key
   `vvta_uri`. The pipeline was run end to end on the first 3,000 submitted pairs. The full
   VVTA submitted pass was started on 2026-12-12 into
   `/data/clinvar/2026-10/remeasure-2026-12-09/submitted_pass_vvta.csv` (it does not depend
   on cdot). Still to do once it finishes: the aggregate, the Shariant run and a
   `benchmark` run with `skip_uta_remote`, then the AI text (Table 2 row, Figure 2 and its
   caption, the supplement's passes and by-era text) and his sentences: 2 in the
   Introduction on what VVTA is (after the UTA drawbacks paragraph; what the Introduction
   says against UTA is not true of VVTA), VVTA in the Introduction's last paragraph, the
   Methods versions sentence and performance paragraph, Results coverage, the 2 ClinVar
   parentheses and the Shariant sentence, a Throughput sentence, and whether the abstract
   and Discussion name it. How VVTA is built is in SACGF/cdot_private#1. VVTA resolves
   through `splign` only here, so its Ensembl (`genebuild`) alignments are not exercised.
8. The by-year figure is Figure S2 in the supplement (his decision, 2026-12-14: not useful
   enough for the main text), after Figure S1, pointed to from the by-era paragraph. The
   Results pointer "see Supplementary Results for submissions by date range" stays. The explanation of the UTA dip changed when it was checked
   on the new tables: about 77% of the pairs UTA misses in 2024 and 2025 cite a version UTA
   holds but aligns to GRCh37 only, and about 22% a version it does not hold. "Old versions
   it never had" (item 1 above, for the supplement) is true of the 22% only. One laboratory
   accounts for 53% of the submissions citing those versions (cdot_private#4). The
   supplement's by-date-range text and its claim ("UTA by era", `supplementary.claims.toml`)
   were written with the old explanation: make them agree with the caption, and decide
   whether the supplement keeps a by-era table now that the figure shows it.
9. Discussion limitations: his sentences for human only (other species as a future
   direction) and that the private corpora cannot be reproduced.

To tell him or ask him:

- Decisions from the agent VM's runs (SACGF/cdot_private#4, 2026-12-12):
  - Version-removal ablation. The VM's read is to cut the rule: as built it cannot fail
    (see Numbers), and `validate_safe_versions.py` already measures substitution on real
    versions. Decide: cut, or have it rebuilt on pairs that cite old versions.
  - Moved counts for review item 4. "4.5% moved" (887 of 19,787 RefSeq pairs, 253 of
    12,377 Ensembl) is counted on the single-build GRCh38 files, and the check's counts
    (863 moved and all refused, 6 of 18,359 unmoved refused; Ensembl 215, and 102 of
    10,146) on the all-builds files. Put in one Results sentence they have 2 denominators.
    Decide: leave as is, or take both from one file.
- "We measure only whether the HGVS could be parsed..." is present tense in a past-tense
  paragraph. Left as typed.
- Introduction "We found 10 public GitHub repositories via a search": not checked whether
  the 10 (`n_interface_implementers`) or the 59 (`n_interface_projects`) is the count that
  follows from "being adopted by a number of other tools".
- The `lovd_comparison` facts file keeps its name (a rename was asked for and withdrawn).
- The genome-mismatch sentences he typed for Methods were checked against the code: the
  record comes from the RefSeq GFF3 (notes and `exception` values; Ensembl has none), and
  the warning is Python's default once per message, so once per transcript. Both hold.
- Affiliations: confirm that Lawrence, Andrews, Litster and Kok each have 1, 2 and 3, and
  whether the addresses take "SA" ("Adelaide, SA 5000, Australia").

## Supplement

- Not checked against sources: "the live database gave the same rates" (UTA), the
  vvta_2025_02 and VariantValidator 4.0.0 statements, the Table S6 model names and dates,
  "tens of gigabytes" for the VCV XML, the pair sets holding a higher share of Ensembl than
  ClinVar.
- `validate_safe_versions.py`, which gives the potential substitution numbers in Results, is
  not described in the supplement.
- Fill the `...` rows of Tables S1 and S2.

## Numbers

The numbers are from a complete run on 2026-12-10: cdot 0.2.41, data 0.2.40 and ClinVar
2026-10. Its pass tables are in
`/data/clinvar/2026-10/remeasure-2026-12-09/cdot-0.2.41_data-0.2.40/` and the release files
it read are in `/data/cdot/data_v0.2.40/`. The published merged files hold the same JSON in
different gzip bytes, so compare by the uncompressed checksum (`SHA256SUMS.uncompressed`).
The config for the next run, on the released package (`/data/cdot/venv-cdot-0.2.41`), is
`/data/clinvar/2026-10/remeasure-data-0.2.40-client-0.2.41.yaml`, and the re-measure is
`snakemake -s paper/Snakefile remeasure` (`README.md`).

- Nothing counts how many of the variant summary's names are at the current transcript
  version, which Results states ("preferred name" sentence).
- The per-entry numbers in `PROVENANCE.md` still describe the measurement before the
  2026-12-07 tables. Update them from the 2026-12-10 run.
- The final re-measure is on cdot 0.2.42 from PyPI and data 0.2.41, not 0.2.40 (his decision,
  2026-12-13). Data 0.2.41 is released once nothing else needs adding to it; it has the
  splign alignments of #319 (PR #321), the T2T ones (#323) and the GRCh37 realignments (#337),
  and no UTA source (#332). All are merged into `main` (2026-12-14), but the `data_v0.2.41`
  draft was built from the test branch `data-draft-0.2.41-splign-test` (run 49134257885).
  Build the draft again from `main` before the release. Make `/data/cdot/venv-cdot-0.2.42`, download
  `data_v0.2.41`, and make a config with `expect_cdot: 0.2.42` and the 0.2.41 files from
  `remeasure-data-0.2.40-client-0.2.41.yaml`, and run `remeasure` from a new worktree.
  Facts that move with the data, checked locally with the splign GRCh38 file merged into
  data 0.2.40: the 17,796 submitted pairs on the versions it aligns go from all `no_data`
  or `error` to 16,966 correct, 18 incorrect, 8 error and 804 `no_data`, so cdot's
  submitted pass goes from about 99.2% to about 99.8%. Expect the claims on what cdot
  lacks to move ("only X% of cited versions are absent", "only N submitters ever cite a
  version cdot lacks", the RefSeq gap and residual claims of the supplement) and the
  1,754 versions VVTA has and cdot lacks (Follow-ups) to mostly close. Methods then needs
  a few words from him that cdot aligns versions no source places on a chromosome
  itself, with splign (`aligned_by` in the data).
  The UTA submitted pass does not depend on cdot or its data, so its table of 2026-12-12
  can stay (`--rerun-triggers mtime`). The pass tables of before the sequence-source change
  are kept as `submitted_pass_uta.seqrepo-only.csv` and `submitted_pass_cdot.fasta-only.csv`
  and can be deleted after that run. The drivers of
  2026-12-12 are `/data/clinvar/2026-10/run-benchmark-2026-12-12.sh` and
  `run-remeasure-2026-12-12-cdot_private-4.sh`, worktree
  `/data/cdot/paper-remeasure-worktree-2026-12-12`.
- A rehearsal of the final re-measure ran on 2026-12-12 (a local install of `main` labelled
  cdot 0.2.42, data 0.2.40; driver
  `/data/clinvar/2026-10/run-remeasure-2026-12-13-client-0.2.42-local.sh`, outputs in
  `/data/clinvar/2026-10/remeasure-2026-12-09/cdot-0.2.42_data-0.2.40/`). It was not
  committed. No accuracy fact moved from the committed 0.2.41 run, so the rename to
  `clean_hgvs_with_transcripts` changes no result. Timings moved by 1 to 3% (local JSON 739
  to 720 HGVS/s, the full ClinVar pass 657 to 653), and all claims pass. The facts diff is
  `/data/clinvar/2026-10/remeasure-2026-12-12-client-0.2.42-local.facts.diff`. Its first
  attempt hung when a worker was killed for memory: run nothing else large during a
  re-measure.
- A rehearsal on the `data_v0.2.41` draft ran on 2026-12-14 (local `main` as cdot 0.2.42,
  public UTA row included; `benchmark_clinvar_pairs` was still running when this was written).
  The draft had splign realignments on GRCh37 (closed PR #338), which `main` does not have,
  so its GRCh37 numbers will move a little on a draft from `main`. Driver `/data/cdot/splign_2026_12_14/run_rehearsal.sh`, config
  `/data/clinvar/2026-10/remeasure-data-0.2.41-draft-client-0.2.42-local.yaml`, worktree
  `/data/cdot/paper-remeasure-worktree-2026-12-14` (facts in its `output/facts/`), log
  `/data/clinvar/2026-10/remeasure-2026-12-14-data-0.2.41-draft.log`, pass tables in
  `remeasure-2026-12-09/cdot-0.2.42_data-0.2.41/`. Not committed. What moved against the
  committed facts: cdot's submitted pass 99.2% to 99.8% (`no_data` 17,845 to 874, incorrect
  889 to 896), residual 23,421 to 6,424, pairs VVTA matched and cdot did not 17,252 to 754,
  cdot and not VVTA 7,700 to 8,198. Coverage: RefSeq GRCh37 202,189 to 240,124, T2T 188,546
  to 288,657 (`t2t_latest_pct` 95.9 to 62.6, `refseq_grch37_latest_pct` 44.8 to 37.7), total
  2,258,107 to 2,396,231, fold over UTA 5.8 to 6.1. Of the 846 `no_data` pairs left after
  cleaning (48 versions), 673 are on versions splign refused as `ambiguous` (a paralogue
  scored close, eg `NM_004138.2`), 104 `not_at_locus` and 10 `no_locus` (#335).
- UTA's 391,352 includes 89,126 T2T alignments. Its GRCh37 + GRCh38 count is 302,226, so
  the RefSeq-only sentence of review item 2 is 744,570 vs 302,226, 2.5x (782,583 and 2.6x
  on the 0.2.41 draft)
  (`coverage.refseq_grch37_grch38_count`, `uta_grch37_grch38_count`,
  `refseq_grch37_grch38_fold`), not 391,352 and 1.9x.
- Both submitted passes were run again on 2026-12-12 with sequence from SeqRepo, then the
  genome FASTA (review item 1). UTA did not change by a row, cdot matched 15 more pairs,
  and the rates stay 99.2% and 81.9%.
- `versions.csv` holds the versions the 2 ClinVar passes ran with. The benchmark, cleaning
  and version stability scripts do not record theirs.
- The version-removal ablation of `get_best_transcript_version()` is not reported. He
  does not think it is needed (2026-12-12). It is added to the pipeline
  (`benchmark_resolution.py`'s degraded mode, counts as facts kept under `unused_ok`,
  task 8 of cdot_private#4). After the next full run, show him the output and he decides
  whether it goes in the supplement or is cut from the pipeline. First result
  (`version_removal.csv`, 476 pairs): the safety check refuses all 476, because it has no
  structure for a version that does not exist, and with substitution forced all 476 match.
  The pairs cite the current version, so the nearest version is the one that was removed,
  and the test cannot fail.
- The RefSeqGene file of `data_v0.2.40` against 0.2.39 (compared 2026-12-12): the same 8,848
  `NG_`, 8,840 identical. Of the other 8, 5 gained a transcript, 1 lost one and 2 have a changed
  transcript alignment, from the newer LRG_RefSeqGene file (2026-12-03 against 2026-12-09).

## Follow-ups outside the paper

- VVTA is not a cdot data source (decided 2026-12-12; cdot makes the alignments itself,
  below, so VariantValidator's terms for the dumps do not matter). VVTA is not a superset
  of UTA (UTA has about 6,400 alignments VVTA lacks). Its gain is on GRCh38: 1,754
  transcript versions that NCBI's historical alignments file places only on a patch or
  alt scaffold (so cdot does too) have a chromosome alignment in VVTA that NCBI does not
  publish, so VariantValidator made those itself.
- His decision (2026-12-12) on closing that gap: cdot aligns the scaffold-only versions to
  the chromosome itself with splign, as an offline process whose output is stored and fed
  to the build the way UTA's CSV is, with the source of each placement recorded in the
  data (a schema field, since `url` cannot describe an alignment cdot made). Official
  placements keep precedence. Issue #319; what to tell VariantValidator is on
  SACGF/cdot_private#1.
- Splign prototype (2026-12-12, an Opus worker, everything in `/data/incoming/splign-test/`,
  nothing in the repo). NCBI's prebuilt `splign` 2.1.0 runs as downloaded, in pairwise
  mode against an extracted chromosome region (`-direction sense -min_hole_len 300`), about
  3 minutes for all 1,754 versions on 4 cores. 1,681 of 1,756 alignments equal VVTA's on
  every exon boundary and gap. Of the 75 that differ, the worker reports 56 as VVTA rows
  whose transcript coordinates are shifted on the minus strand (not checked by me, and no
  ClinVar pair cites them), 13 a different paralogous copy or exon count, 5 an unaligned
  stretch. The region can be chosen from NCBI's `all_alt_scaffold_placement.txt` files
  (1,673 exact matches that way), with more than 1 Mb padding and a flag when a second
  candidate scores within 90% of the best (154 transcripts). Coverage and identity do not
  separate the disagreements. The transcript sequences came from VariantValidator's
  SeqRepo; production needs them from NCBI.
- Who cites those versions: 17,176 pairs on 225 transcript versions, 95% of the
  submissions from one laboratory (under 1% of that laboratory's submissions), nearly all
  first submitted in 2024 and 2025. 201 of the 225 are in cdot's GRCh37 file. The names are
  in `submitter_transcript_versions_PRIVATE.tsv` and stay out of the repo.
- The VVTA benchmarked so far is `vvta_2025_02`. `vvta_2025_12` and `vvta_2026_07` exist
  (the 2026_07 dump is downloaded to `/data/incoming/vvta/`, not restored). Methods says
  "latest UTA", so decide whether the VVTA pass is run again on 2026_07.
- `NM_001100631.1` (PRAMEF22) is a second example for BRL-BCM/Allele-Registry#9: ClinVar
  and the Allele Registry place its variants on the paralogue PRAMEF18. It could be added
  to that issue.
- Whether a transcript aligned over 40% of its length (`NM_001100631.1` on GRCh38, last exon
  only) should resolve at all is a data question, and has no issue yet.

## Before submission

- From the Bioinformatics author guidelines (read 2026-12-12). They give no format for
  author names or affiliations. They do require: an ORCID iD for the submitting author;
  CRediT contributor roles for every author, supplied at submission; a conflict of
  interest declaration for all authors; a data availability statement; funding with grant
  numbers; and disclosure of AI use in the cover letter and in Methods or
  Acknowledgements, "documented with sufficient details in the supplementary materials"
  where it produced text, figures or other content (the supplement, the figure and table
  captions and the analysis code here). A web server must be HTTPS, have its URL in the
  manuscript and be supported for at least 3 years after publication. None of these
  statements is in the paper yet. To write, each needing facts from him:
  - Title page: the author block with affiliations, the corresponding author, ORCID iDs
    (his is on the Shariant paper's record; the others to collect).
  - Author contributions as CRediT roles, one line per author.
  - Funding (funders and grant numbers), Conflict of interest, Acknowledgements (the NCBI
    RefSeq, Ensembl and biocommons teams).
  - Data availability. The draft in `bioinformatics_submission_guide.md` covers the data
    files; add the code, the ClinVar inputs, and that the search and Shariant corpora are
    private with aggregate counts in the repository.
  - AI use: what was used for what (the supplement, the captions other than Table 1, the
    analysis code and the pipeline were written with Claude; the main text is his), in
    Methods or Acknowledgements, with the detail in the supplement and a line in the
    cover letter.
  - The cover letter (checklist in `bioinformatics_submission_guide.md`), with suggested
    reviewers.
  - Co-authors: send them the draft, get agreement to submit and to him as corresponding
    author (Scott and Spurdle first).
- Length: Original Paper, 7 pages, about 5,000 words. The main text is about 3,500 words
  with 2 figures and 3 tables before the sentences still to come. Count again
  (`vibepaper wordcount`) after them.
- `vibepaper` 0.13.0 needs Python 3.11 or later (`tomllib`), and the repo `.venv` on his
  laptop is 3.10, so lint and check do not run there. They were run from a 3.11 venv on
  2026-12-12. Either move `.venv` to 3.11+ or say so in `README.md`.

- Archive `data_v0.2.41` and the `v0.2.42` code on Zenodo, and fill the `[Zenodo DOI]`
  placeholder in `abstract.md`.
- Order of the last steps: release 0.2.42 and data 0.2.41, final re-measure on them (see
  Numbers), his remaining sentences and the held `benchmark.csv` in, abstract trimmed to
  150 words, Pangram, co-authors read it, Zenodo, submit.
- Delete `rewrite/outline.md` once the paper is submitted (and the line in `AGENTS.md` that
  points to it).
- The Snakemake reference (`Molder2021` in `references.bib`) matches version 2 of the paper
  on F1000Research (authors, title, volume, 10:33, DOI; checked 2026-12-12). F1000Research
  has a version 3 (23 Sep 2025, DOI ending `.3`): decide which version to cite.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
