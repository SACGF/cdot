# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## The author's feedback pass

His comments from reading the paper on 2026-12-09 are in `feedback.md`. What is left for
him to decide or write is in `edits_required.md`.

## The author's printed edit

The main text is in the author's words (see `AGENTS.md`) and scored 100% human on Pangram
on 2026-12-09. These were pointed out to him during the formality pass and left as he typed
them, for his edit on paper:

- Abstract: Motivation and Results are 153 words after the cuts of 2026-12-09. The author
  guidelines recommend a maximum of 150 (`bioinformatics_submission_guide.md`).
- Results: in the Shariant sentence "so test conversion only".
- Discussion: "allowing the quantification of error types, and benchmark our cleaning
  function" is not parallel; "HGVS repair" beside "cleaning tool"; the comma in "validators
  which report, rather than fix errors"; the note-form parenthesis in the limitations
  paragraph.

He does not mind "x" ("7.3x", "830x") and "vs" and will let the journal's editor change
them.

## Open decisions for the author

- **Add to the Discussion (asked for 2026-12-03, not written):** cdot as a general source of
  gene and transcript annotation and coordinates outside HGVS, and as a resource LLM agents
  can use. Nothing in the main text says either. The second Discussion paragraph (deployment
  and adoption) is the likely place, written by him from a brief. What backs it: cdotlib.org
  serves `llms.txt` (linked from the home page), an OpenAPI spec and an agent skill
  (SACGF/cdot_rest#15, #16). There is no MCP server. In one trial on 2026-12-03 an agent
  starting from the home page found where GATA2 is on GRCh38 with curl alone. That is one
  lookup, not a measurement, so the text can say the API is documented for agents but not
  how well they do with it. Before the paper points agents at the server, check that
  `/gene/<symbol>` returns every genome build (it only had the build of the last file
  loaded) and that a region query on an unknown contig does not return a 500. A claim about
  use outside HGVS would also want an adopter that uses the JSON for gene or transcript
  lookups.
- Optional clause for the limitations paragraph: transcripts aligned to patch scaffolds
  depend on which genome patch release the user's FASTA has (#295, and a comment on #283).
  Nothing is measured, so no number.
- Scaffold-to-chromosome version bumps count as drift (decided 2026-12-09). On data 0.2.39
  that leaves `refseq_top5_drift_share_pct` at 78.3 (was 92.7) and the RefSeq share that
  moved in Results at 4.5% of pairs (was 4.0%).
- Drift being concentrated in a few accessions (`version_stability.*_accessions_drift_pct`,
  `*_top5_drift_share_pct`) is no longer in Results. Decide whether that point comes back.
- The Table 3 caption could say the provider-verified prefix fix (1 rescue) needs the
  transcript data, which the text leaves out.
- The supplement, the figure caption and the table captions other than Table 1 are AI text.
  Supplementary Methods repeats itself (`FastaSeqFetcher` and RefSeq, accession prefix
  repair, the substitution check, the submitted-string corpus, LOVD scoring and throughput
  each appear twice).

## Re-measure

The numbers are from a complete run on 2026-12-10: a local install of `main` at `f32110d`
labelled cdot 0.2.41 (it has #306, #314 and #316), the `data_v0.2.40` draft (published
that day) and ClinVar 2026-10 (29 steps, 5 h 18 with `workers: 8`, no failures, every
claim check passed). The re-measure is `snakemake -s paper/Snakefile remeasure`
(`README.md`).
Its pass tables are in `/data/clinvar/2026-10/remeasure-2026-12-09/cdot-0.2.41_data-0.2.40/`,
its config is `/data/clinvar/2026-10/remeasure-data-0.2.40-client-0.2.41-local.yaml`, its
driver and log are `run-remeasure-2026-12-10-client-0.2.41-local.sh` and
`remeasure-2026-12-09/remeasure-2026-12-10-client-0.2.41-local.log`, and the release files
it read are in `/data/cdot/data_v0.2.40/` with a `SHA256SUMS`. The draft was rebuilt on
2026-12-10 from the same per-source files, to ship the newest 2 annotation releases of each
build (#312). Its 8 merged files hold the same JSON as the ones the run read
(`SHA256SUMS.uncompressed`), in different gzip bytes (`SHA256SUMS.draft-2026-12-10`), so
compare a published file with the run's by its uncompressed checksum.

cdot 0.2.41 was released to PyPI on 2026-12-10 from the tag `v0.2.41`. The installed
package (`/data/cdot/venv-cdot-0.2.41`) is the same files as the install the run used, so
the numbers are from released code and data. The config for the next run on it is
`/data/clinvar/2026-10/remeasure-data-0.2.40-client-0.2.41.yaml`.

What the run confirmed (each against the 2026-12-09 run on client 0.2.40):

- `n_unresolved_under_w` is 0 (was 749) and there are 0 coordinate changes, so "The
  8,427,222 that passed the check produced identical genomic coordinates" holds over all of
  ClinVar.
- Refusals: 2,942,004 of 11,369,226 potential substitutions (25.9%), against 2,941,928 of
  11,368,691. The rise of 76 is the 2 UTR alignment gap reasons of #316 (62 "5'UTR
  alignment gap differs", 14 "3'UTR alignment gap differs" in
  `version_safety_refusals.csv`), and the refusals for every other reason add up to the
  earlier 2,941,928. #314 lets 290 more variants resolve under the cited version, which
  adds 535 potential substitutions; the totals fit all 535 being accepted, but the earlier
  run wrote no table by reason, so that was not checked substitution by substitution.
- Table 1 "In latest release" for RefSeq is now counted from the latest release's own file:
  90,553 on GRCh37 and 186,753 on GRCh38 (12 and 24 more), equal to the transcript counts
  of `Homo_sapiens_GRCh37_RS_2024_09` and `Homo_sapiens_GRCh38_RefSeq_RS_2026_11.gff` and
  to the `url_counts` in the draft's release notes. The percentages did not move.
- Everything that moved in the 2 ClinVar passes is #314, checked row by row against the
  2026-12-09 pass tables. VCF pass: 296 pairs left "error", 294 to a match (`NM_003890.3`
  245, `NM_001401501.2` 45, `NM_001405666.3` 4), 1 to incorrect and 1 to no data (both
  `NM_001405666.3`). Submitted pass: 267 pairs left "error", 245 to a match (`NM_003890.2`
  221, `NM_003890.3` 23, `NM_001405666.3` 1), 20 to no data and 2 to incorrect. No
  percentage in the main text moved by more than 0.01.

What the run showed that needs a decision or a look:

- **The cold REST throughput is not a stable number, and the abstract quotes its ratio.**
  `benchmark.cdot_rest_tps` (one request per transcript against cdotlib.org) was 107 HGVS/s
  (IQR 106 to 108) in this run, 96 (82 to 102) on 2026-12-09, 39 (39 to 39) on 2026-12-07
  and 16 in August. The public UTA row was 0.11 this time and 0.13 the 2 times before, so
  `cdot_rest_vs_uta_remote_ratio` went from 299 to 709 to 983, and the abstract now says
  "983x faster than the public UTA". The prefetched ratio went from 5,418 to 6,611, all of
  it the public UTA row.
  - What N is: each REST row is 5 timed passes over the same 500 pairs (383 transcripts, so
    383 requests a pass) after 1 untimed pass, each pass on a new provider. A pass takes
    under 5 seconds, so the 5 passes are within about half a minute of each other and the
    IQR says nothing about another hour or day. The public UTA row is 5 passes over the
    first 25 pairs, about 19 minutes in all. Across days there are 4 measurements.
  - Part of the rise since August is the client, not the network: `RESTDataProvider` has
    reused one connection since #154 (2026-11-02), and the August run opened a connection
    per request. On 2026-12-10 a request on a new connection to cdotlib.org took about
    31 ms from this machine (32 a second) and the run averaged 12 ms a request.
  - 39 on 2026-12-07 against 96 and 107 on the next 2 runs is not explained: the same
    client (0.2.40), and no cdot_rest commit after 2026-12-03.
  - To decide: what the abstract quotes. Either a number that holds across runs (an order
    of magnitude), or the REST rows measured at several times over several days (a few
    seconds each, so cheap to schedule) and reported as a range.
- 21 submitted pairs on `NM_001100631.1` (PRAMEF22) changed with #314: 20 went from an
  error to no data and 1 (`c.1415T>C`) now resolves to a coordinate 218 kb from ClinVar's.
  cdot follows its data here and ClinVar's coordinate is on another gene. PRAMEF22 is in
  the PRAMEF segmental duplication on chr1 and GRCh38 has the whole gene only on a patch
  (`NW_012132914.1`, where the MANE Select `NM_001100631.2` is) and an alt scaffold
  (`NT_187517.1`). The chromosome alignment of `.1` in the data covers only the last exon
  (40% of the transcript, `genome_mismatch` is set) at `NC_000001.11:13005047-13005624`,
  so positions before it have no genomic base and `c.1415` resolves inside it. ClinVar
  has these variants on GRCh37 near `NC_000001.10` 13,036,000 (where UTA aligns `.1`)
  and on GRCh38 near 13,223,000 on the other strand, which is the paralogue PRAMEF18,
  and names them on `NM_001099850.2(PRAMEF18)` with the position 6 lower (`c.647A>G` is
  its `c.641A>G`). Some of them are `=` there (the submitted
  alternate base is the PRAMEF18 reference). This is the pattern of
  BRL-BCM/Allele-Registry#9 (RPS17), and the Allele Registry does it here too:
  `NM_001100631.1:c.647A>G` is CA416061493, placed on `NT_187517.1` in GRCh38 and at
  `NC_000001.10:g.13141482` in GRCh37, while the GRCh37 position ClinVar has
  (`NC_000001.10:g.13036575A>G`) is CA608458, paired with `NC_000001.11:g.13225080T>C`
  and the PRAMEF18 transcript. It could be added to that issue as a second example.
  Nothing to change in the paper. Whether a transcript aligned over 40% of its length
  should resolve at all is a data question, and has no issue yet.
- 2 submitted pairs on `NM_001012709.1` (KRTAP5-4) went from a wrong coordinate to no data.
  Its chromosome alignment, now the primary one, has a 180 base insertion (`I180`), and
  `FastaSeqFetcher` cannot supply bases the genome does not have (`GenomeMismatchError`).
  On data 0.2.39 the same 2 pairs resolved through the patch alignment to an insertion of
  about 180 bases. Neither answer matches ClinVar. Nothing to change in the paper; a
  seqfetcher chained with SeqRepo would resolve them.
- The per-entry numbers in `PROVENANCE.md` still describe the measurement before the
  2026-12-07 tables. Update them from this run.
- The supplement says the `version_refused` class of the submitted-pairs residual cites "a
  version absent from the data" (Supplementary Results, and the matching row of the residual
  table). On data 0.2.39 about 17,800 of its 18,171 pairs cited a version that is in the data
  but aligned only to a patch or alt locus, so there is no chromosome coordinate to compare.
  UTA has no data for these either. The class is 17,887 pairs on data 0.2.40 and the
  2026-12-10 client; the split has not been counted again. Reword both places.
- 2 claim checks were loosened on 2026-12-09 so the new numbers render. Decide whether the
  wording still holds at the new values: "drift is concentrated" in the supplement (the top
  5% of accessions must hold over 50% of drifting pairs, was over 90%) and "similar speeds"
  in Results (prefetched REST within 5% of local JSON, was 2%; it measured 2.3% twice, and
  0.99% in the 2026-12-09 run, so 2% may be too tight a bound for a number that moves with
  the network).
- `versions.csv` holds the versions the 2 ClinVar passes ran with. The benchmark, cleaning
  and version stability scripts do not record theirs. One run uses one client and one data
  release, so the Methods sentence is right for a complete run. Results still reads the
  ClinVar version from `clinvar_vcf._prov`.

## Data release 0.2.40

- `data_v0.2.40` was published on 2026-12-10 (21 files). Its 8 merged files hold the JSON
  the re-measure read (see Re-measure for the checksums). The RefSeqGene file was not
  compared with 0.2.39.
- cdotlib.org still served data 0.2.39 on 2026-12-11 (`/capabilities`), 2 hours after the
  release. Its daily timer should load 0.2.40. Check it has before the REST rows of Table 1
  are measured again, so they and the local JSON row use the same data.
- Archive `data_v0.2.40` and the `v0.2.41` code on Zenodo, for the `[Zenodo DOI]`
  placeholder in the abstract.

## Before submission

- **The novelty claims were checked on 2026-12-10 and both need rewording by the author.**
  - Methods: `fix_hgvs()` "offers the novel ability to substitute another version".
    Substituting is not new. TransVar ignores the version unless `--strictversion` is given,
    PyHGVS `parse_hgvs_name(lazy=True)` discards it, ferro-hgvs fell back to the highest
    version in cdot until 0.7.0 (fulcrumgenomics/ferro-hgvs#714, #785, removed as unsafe),
    Ensembl VEP strips the version from `ENS*` references, and Shariant's documentation says
    the latest version is used with a warning. None compares the two versions before
    substituting. VariantValidator and Mutalyzer report an error and list the other versions.
    What is new is the check, so the claim has to move to it. Not confirmed: ClinGen Allele
    Registry, NCBI Variation Services, Franklin, Alamut.
  - R1: T2T "previously unavailable to Python HGVS libraries" was wrong (UTA has 89,126
    RefSeq alignments on T2T) and is cut: "T2T brings in 427,035 additional alignments."

- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
- **The cleaning sample is an even 1,000 (asked for 2026-12-10), and every comparison was
  run again on it.**
  `tests/test_data/clinvar_hgvs/clinvar_hgvs_500.tsv` had 2 rows twice. On 2026-12-10 the 2
  duplicates were replaced with 2 other ClinVar pairs made the same way (random records of
  the ClinVar 2026-10 VCF through VEP 116 `--pick --refseq`, the notes at the end of
  `tests/benchmark_hgvs.py`), and `inject_and_clean.py --regenerate` rebuilt
  `clean_injection_sample.txt` (1,000 strings, 500 RefSeq and 500 Ensembl). The pool is
  reshuffled per category, so most of the injected cases changed. The re-measure started
  that day reads the new file (`cleaning`, `lovd_comparison`, `clinvar`, `benchmark`).
  `vv_mutalyzer_comparison` was run again that day from an empty cache (4,419 strings to
  each service, 4 h 15, every string scored; the cache is in `output/rest_cache/` of
  `/data/cdot/paper-remeasure-worktree-2026-12-10`), and Table S5
  (`injection_benchmark.csv`) was filled again from the per-category output of the 3
  scripts. VariantValidator reported the same version as in August. `clean_hgvs()` is still
  100%, LOVD 33.3% (was 33.6%), VariantValidator 38.3% (same), Mutalyzer 13.5% (was 13.1%).
  The supplement reads the date from `vv_mutalyzer_comparison.service_date`. The sentences
  that describe the comparison were read against the new numbers on 2026-12-10:
  - **Results, for the author to retype:** "LOVD fixed 69%, and VariantValidator 54% and
    Mutalyzer 34% using their public APIs in August 2026 (see Supplementary Table S5). None
    altered a valid input." The 3 percentages are the same as before at this rounding
    (69.0, 54.2, 34.2) and no tool altered a valid input (0 of 1,000 each). 2 things are
    wrong. "in August 2026" is typed, and the services were measured on 2026-12-10
    (`vv_mutalyzer_comparison.service_date`, which the supplement reads). And "using their
    public APIs" reads as covering LOVD, which was run locally (the pinned PHP checker
    `lovd_comparison.lovd_version`), as the supplement says.
  - The supplement needs no change. Checked against the service answers of this run:
    VariantValidator rejects 37 of the 1,000 originals, all Ensembl and all "not in our
    database", and its `hello` endpoint still reports `vvta_2025_02`; Mutalyzer rejects 112,
    all `EINTRONIC` on RefSeq, and resolves all 154 intronic Ensembl originals; the LOVD
    partial rates are 48.5% and 48.0% on an even 500 and 500 split; LOVD misses 18 of 200
    protein suffixes; LOVD suggestions were embedded in 1,510 of 3,419 cases.
  - 60 of the 200 separator typo strings (`c,68del`) got HTTP 500 or 503 from
    VariantValidator, 130 got 404 and 10 were answered without a repair. All 200 are scored
    as not repaired, which is the right score for the 140, and the 60 server errors would
    be fetched again by a later run (the cache drops them on load). The category has a
    weight of 359 of 1,850 in the weighted total, so if VariantValidator repaired those 60
    its weighted rate would rise by up to 5.8 points. Nothing suggests it would: none of
    the 140 it did answer was repaired.
- Fill the placeholders: `[Zenodo DOI]` and `[email]` in `abstract.md`, and the `...` rows of
  Tables S1 and S2 in `supplementary.md`.
- The version-removal ablation of `get_best_transcript_version()` is not reported; if it
  should be, run `benchmark_resolution.py`'s degraded mode and add the counts as a fact.
- HTSeq and Snakemake have no citation; UTA, RefSeq, Ensembl and PyHGVS are cited.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
