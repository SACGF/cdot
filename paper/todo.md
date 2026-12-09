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
- Introduction, first paragraph: "this" is used twice running for 2 different things
  ("convert this to genomic coordinates. To do this, ..."); the example string is a bare
  parenthesis, with nothing saying it is CFTR or which part is the version.
- Introduction: "One of the surprising things we've seen ..." and the search box paragraph
  make overlapping observations. They are now next to each other. He has not decided
  whether to trim one.
- Introduction: the REST sentence has 2 "which" clauses.
- Methods, Evaluation: "with SeqRepo file descriptor cache enabled" has no "the".
- Results: "ClinVar release a VCV XML" (plural verb); "averaged 736" in Throughput, where
  736 is the median of the timed passes; in the
  Shariant sentence 36,010 has no noun, and "so test conversion only"; in the last sentence
  of the version substitution section a comma splice ("749 failed to resolve, the rest
  produced") and "~11M".
- Discussion: "allowing the quantification of error types, and benchmark our cleaning
  function" is not parallel; "HGVS repair" beside "cleaning tool"; the comma in "validators
  which report, rather than fix errors"; the note-form parenthesis in the limitations
  paragraph.

He does not mind "x" ("7.3x", "830x") and "vs" and will let the journal's editor change
them.

## Open decisions for the author

- **The UTA count is now every versioned transcript UTA aligns (#305), and one sentence no
  longer matches it.** `coverage.uta_count` is 391,352 (was 301,271) and `improvement_fold`
  5.8 (was 7.5): every alignment method and contig on GRCh37, GRCh38 and T2T
  (`uta_alignments.csv`, and its entry in `PROVENANCE.md`). UTA's 164,601 unversioned
  Ensembl alignments stay out, as chosen in A2 of `edits_required.md`. The numbers render,
  and no claim check covers this sentence, so it is his to retype:
  - Results, Transcript coverage: "Adding T2T (previously unavailable to Python HGVS
    libraries)". UTA `uta_20241220` has 89,126 RefSeq transcripts aligned to T2T-CHM13v2.0
    and biocommons HGVS resolves on them (checked with `NM_000059.4`). What cdot adds on
    T2T is Ensembl and more RefSeq versions (427,035 alignments against 89,126).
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
- **Do scaffold-to-chromosome version bumps count as drift?** Since data 0.2.37 about 21,600
  RefSeq GRCh38 versions are only on a patch or alt locus (`NT_`/`NW_`), because that is the
  only place NCBI aligns them. A bump from one of those to a version on the chromosome has the
  same structure and a different contig, and `compute_version_stability.py` counts it as
  drift, as the shipped check does (it refuses the substitution). On data 0.2.39 that moved
  `version_stability.refseq_drift_struct_flagged_pct` from 99.9 to 88.3,
  `refseq_top5_drift_share_pct` from 92.7 to 78.3 and the RefSeq share that moved in Results
  from 4.0% to 4.5% of pairs. Decide whether the measurement keeps them or only compares
  versions on the same kind of contig. It changes the Results sentence and the supplement's
  drift section. Only the supplement uses the structure-flagged figure.
- Drift being concentrated in a few accessions (`version_stability.*_accessions_drift_pct`,
  `*_top5_drift_share_pct`) is no longer in Results. Decide whether that point comes back.
- The Table 3 caption could say the provider-verified prefix fix (1 rescue) needs the
  transcript data, which the text leaves out.
- The supplement, the figure caption and the table captions other than Table 1 are AI text.
  Supplementary Methods repeats itself (`FastaSeqFetcher` and RefSeq, accession prefix
  repair, the substitution check, the submitted-string corpus, LOVD scoring and throughput
  each appear twice).

## Re-measure

The committed numbers are from client 0.2.40 and data 0.2.39, built from the 2026-12-07
tables, with ClinVar 2026-10. The re-measure is `snakemake -s paper/Snakefile remeasure`
(`README.md`).

- No complete run has finished. One on client 0.2.40 and data 0.2.39 was started on
  2026-12-09 as a test of the pipeline and stopped after 10 of 27 steps, during
  `version_safety_validation`. The 2 long cdot passes, the submitted-pairs aggregation,
  `submitter_attribution`, `historical`, `coverage` and `sources` ran at full size without
  errors. Every other rule ran on the 2026-12-07 tables or on small inputs, except 2 things
  that have only run on small inputs: `benchmark` with the public remote UTA rows, and the 3
  full-size passes of `fullscale`. Its pass tables are in
  `/data/clinvar/2026-10/remeasure-2026-12-09/` (config `/data/clinvar/2026-10/remeasure.yaml`),
  and can be compared with a run on data 0.2.40.
- The per-entry numbers in `PROVENANCE.md` still describe the measurement before the
  2026-12-07 tables. Update them after a complete run.
- Data 0.2.40 (#303) keeps the chromosome alignment as the primary one for 79 RefSeq GRCh38
  transcripts. It returns 306 submitted ClinVar pairs (3 transcripts) to cdot. Re-measure on
  it once it is published. The percentages quoted in the main text should not move at the
  precision shown.
- After a complete run: read
  `vibepaper diff --config paper/paper.toml --facts-dir paper/empirical_results --against main`,
  fix any claim the new numbers break (ask the author for the words) and update
  `PROVENANCE.md`.
- The supplement says the `version_refused` class of the submitted-pairs residual cites "a
  version absent from the data" (Supplementary Results, and the matching row of the residual
  table). On data 0.2.39 about 17,800 of its 18,171 pairs cite a version that is in the data
  but aligned only to a patch or alt locus, so there is no chromosome coordinate to compare.
  UTA has no data for these either. Reword both places.
- 2 claim checks were loosened on 2026-12-09 so the new numbers render. Decide whether the
  wording still holds at the new values: "drift is concentrated" in the supplement (the top
  5% of accessions must hold over 50% of drifting pairs, was over 90%) and "similar speeds"
  in Results (prefetched REST within 5% of local JSON, was 2%; it measured 2.3% twice).
- `versions.csv` holds the versions the 2 ClinVar passes ran with. The benchmark, cleaning
  and version stability scripts do not record theirs. One run uses one client and one data
  release, so the Methods sentence is right for a complete run. Results still reads the
  ClinVar version from `clinvar_vcf._prov`.
- Look at the safe version substitutions that did not resolve under the substitute version
  (`version_safety_validation.n_unresolved_under_w`). `validate_safe_versions.py` writes them
  to `version_safety_unresolved.csv` in the run directory with the failure bucket. Work out
  why they fail, and whether R5 should say so.
- Check the per-source transcript counts in `coverage.csv` against the release notes'
  `url_counts`.

## Data release 0.2.40

- The `data_v0.2.40` draft on GitHub is built and unpublished. Its RefSeq and Ensembl
  per-build files were diffed against 0.2.39: only the #303 transcripts changed, plus HGNC
  IDs from a newer HGNC file. The gene records, the all-builds files and the RefSeqGene file
  were not compared.
- When it is published, change the example filenames and download URLs in `docs/` from
  0.2.39 to 0.2.40.

## Before submission

- **Check the novelty claims.** Methods says `fix_hgvs()` "offers the novel ability to
  substitute another version", and R1 says T2T was "previously unavailable to Python HGVS
  libraries". Search for other tools that substitute a transcript version when the requested
  one is missing (VariantValidator, Mutalyzer, LOVD, hgvs-rs, ferro-hgvs, Ensembl VEP,
  TransVar) and for T2T transcript data usable from biocommons HGVS or PyHGVS. If one is
  found, scope or drop the claim. The T2T claim is already known to be wrong: UTA has T2T
  alignments (see the UTA count item above).

- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
- Fill the placeholders: `[Zenodo DOI]` and `[email]` in `abstract.md`, and the `...` rows of
  Tables S1 and S2 in `supplementary.md`.
- The version-removal ablation of `get_best_transcript_version()` is not reported; if it
  should be, run `benchmark_resolution.py`'s degraded mode and add the counts as a fact.
- HTSeq and Snakemake have no citation; UTA, RefSeq and Ensembl are cited. PyHGVS has a
  `references.bib` entry (`PyHGVS`) that is not cited yet.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
