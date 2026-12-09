# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`.

## The author's printed edit

The main text is in the author's words (see `AGENTS.md`) and scored 100% human on Pangram
on 2026-12-09. These were pointed out to him during the formality pass and left as he typed
them, for his edit on paper:

- Abstract: Motivation and Results are 152 words after the cuts of 2026-12-09. The author
  guidelines recommend a maximum of 150 (`bioinformatics_submission_guide.md`).
- Introduction, first paragraph: the last sentence has "convert them" after "convert this" 3
  sentences earlier; "this" is used twice running for 2 different things ("convert this to
  genomic coordinates. To do this, ..."); the example string is a bare parenthesis, with
  nothing saying it is CFTR or which part is the version.
- Introduction: "One of the surprising things we've seen ..." and the search box paragraph
  make overlapping observations. He has not decided whether to trim one.
- Introduction: the REST sentence has 2 "which" clauses.
- Methods, Evaluation: "with SeqRepo file descriptor cache enabled" has no "the".
- Results: "ClinVar release a VCV XML" (plural verb); "averaged 741" in Throughput, where
  741 is the median of the timed passes; "public UTA" then "remote UTA" in Throughput; in the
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
- Optional for the version substitution section: the structure check flags 99.9% of
  drifting RefSeq pairs and 100% of Ensembl
  (`version_stability.*_drift_struct_flagged_pct`). Only the supplement uses it.
- Drift being concentrated in a few accessions (`version_stability.*_accessions_drift_pct`,
  `*_top5_drift_share_pct`) is no longer in Results. Decide whether that point comes back.
- The Table 3 caption could say the provider-verified prefix fix (1 rescue) needs the
  transcript data, which the text leaves out.
- The supplement, the figure caption and the table captions other than Table 1 are AI text.
  Supplementary Methods repeats itself (`FastaSeqFetcher` and RefSeq, accession prefix
  repair, the substitution check, the submitted-string corpus, LOVD scoring and throughput
  each appear twice).

## Re-measure on client 0.2.40 / data 0.2.39

The paper's numbers are from client 0.2.35 to 0.2.37 and data 0.2.36. A full re-measure on
the PyPI client 0.2.40, data release 0.2.39 and ClinVar 2026-10 was started on 2026-12-07
from a second worktree, `/data/cdot/paper-rerun-worktree` (branch
`paper-rerun-data-0239-112`), on the machine that holds `/data/clinvar`. The script is
`/data/clinvar/2026-10/handover-tools/rerun/lane40.sh` and is not in this repository. It
logs to `lane.log` under `/data/clinvar/2026-10/runs-0.2.40-data-0.2.39/`, ending with
`LANE_DONE`. Order: the quick facts, the 2 ClinVar passes, the version substitution
validation, then the timing runs. It does not run the VariantValidator and Mutalyzer
comparison, which does not depend on cdot.

When it is done: copy the results into `paper/empirical_results/` as `PROVENANCE.md`
describes, update the provenance sidecars, read
`vibepaper diff --config paper/paper.toml --facts-dir paper/empirical_results --against main`,
fix any claim the new numbers break (ask the author for the words), and open a PR to `main`.

What the Snakemake pipeline recomputes, what it does not, and what to fix so a re-measure is
one target are in `script_notes.md`.

- Look at the safe version substitutions that did not resolve under the substitute version
  (749 of 8,411,749 on data 0.2.36, `version_safety_validation.n_unresolved_under_w`). They
  were only counted in that run. `validate_safe_versions.py` now writes them to
  `output/version_safety_unresolved.csv` with the failure bucket. After the re-run, work out
  why they fail, and whether R5 should say so.
- Transcript counts (`coverage.csv`) will move. Data 0.2.37 adds RefSeq RS_2026_11 (GRCh38 and
  T2T), the 24 mitochondrial tRNA/rRNA fake transcripts (#145) and RefSeq transcripts that are
  only on alt loci or patches (#251). Check the per-source counts against the release notes'
  `url_counts`.
- The client now resolves on `alt_alignments` (#251): chrY PAR copies and RefSeq alignments on
  `NT_`/`NW_` contigs. Look for ClinVar pairs that were `no_data` or wrong-contig failures and
  now resolve, and whether the resolution rates or failure classes change.

## Before submission

- **Check the novelty claims.** Methods says `fix_hgvs()` "offers the novel ability to
  substitute another version", and R1 says T2T was "previously unavailable to Python HGVS
  libraries". Search for other tools that substitute a transcript version when the requested
  one is missing (VariantValidator, Mutalyzer, LOVD, hgvs-rs, ferro-hgvs, Ensembl VEP,
  TransVar) and for T2T transcript data usable from biocommons HGVS or PyHGVS. If one is
  found, scope or drop the claim.

- Author list and corresponding author. Core: Dave Lawrence and the Shariant team who helped
  debug HGVS issues. Consider inviting a biocommons/hgvs maintainer and a clinical genomics
  collaborator. Acknowledge the NCBI RefSeq, Ensembl and biocommons teams.
- Fill the placeholders: `[Zenodo DOI]` and `[email]` in `abstract.md`, and the `...` rows of
  Tables S1 and S2 in `supplementary.md`.
- The `sources.refseq_*_releases` counts in Supplementary Methods look too high.
  `compute_sources.py` counts every entry under a build in `cdot_transcripts.yaml`, which for
  RefSeq includes the UTA entry (GRCh37 and GRCh38) and, for GRCh38, the historical
  alignment file that the same sentence then adds with "plus". The frozen facts are 9, 22
  and 5; without those entries they would be 8, 20 and 5 for data 0.2.36. The yaml now also
  has RS_2026_11, which the text ("through RS_2025_08") does not, so fix the script and the
  sentence together with the re-run on newer data. Found 2026-12-07, not changed.
- The version-removal ablation of `get_best_transcript_version()` is not reported; if it
  should be, run `benchmark_resolution.py`'s degraded mode and add the counts as a fact.
- HTSeq, Snakemake and PyHGVS have no citation; UTA, RefSeq and Ensembl are cited.
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (formatting is only required at revision). `rsvg-convert` must be installed for
  the docx to embed the SVG figures.
