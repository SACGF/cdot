# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`. What was done before 2026-12-16 is in git history and `rewrite/outline.md`.

## Next

1. He sends the print to the co-authors: `output/cdot_2026-12-16.{pdf,docx}` and
   `output/cdot_supplementary_2026-12-16.{pdf,docx}`, built from `main` at df3db06.
2. Fold in their comments; re-measure only if they need new or different facts (below).

## Before submission (needs facts from him)

From the Bioinformatics author guidelines (read 2026-12-12; `bioinformatics_submission_guide.md`).
None of these statements is in the paper yet.

- ORCID iD for the submitting author (his is on the Shariant paper's record); the others to collect.
- Author contributions as CRediT roles, one line per author.
- Funding (funders and grant numbers), Conflict of interest, Acknowledgements (the NCBI RefSeq,
  Ensembl and biocommons teams).
- Data availability. The draft in `bioinformatics_submission_guide.md` covers the data files; add
  the code, the ClinVar inputs, and that the search and Shariant corpora are private with
  aggregate counts in the repository.
- AI use: in Methods or Acknowledgements, detail in the supplement, a line in the cover letter
  (the supplement, the captions other than Table 1, the analysis code and the pipeline were
  written with Claude; the main text is his).
- Cover letter (checklist in `bioinformatics_submission_guide.md`), with suggested reviewers.
- Corresponding author: him (2026-12-12); confirm with Scott and Spurdle.
- Abstract: Motivation and Results are 154 words rendered (2026-12-16); the guidelines recommend
  at most 150.
- Archive `data_v0.2.41` and the `v0.2.42` code on Zenodo, fill `[Zenodo DOI]` in `abstract.md`.
- A web server must be HTTPS, have its URL in the manuscript and be supported for 3 years.
- Length: Original Paper, 7 pages, about 5,000 words (main text 4,364 on 2026-12-16).
- Order: co-authors read it, his remaining sentences, abstract to 150 words, Pangram, Zenodo,
  submit. Delete `rewrite/outline.md` after submission (and the line in `AGENTS.md` that points to it).

## Small decisions for him

- Snakemake reference (`Molder2021`) is version 2 on F1000Research; version 3 exists (23 Sep 2025,
  DOI ending `.3`).
- `bioinformatics.csl` is author-date; the journal wants numbered citations in order of
  appearance (required only at revision).
- Version-removal ablation (`version_removal` rule, facts under `unused_ok`): as built it cannot
  fail (the pairs cite the current version, so the nearest version is the removed one: the check
  refuses all 476, forced substitution matches all 476). Cut it, or rebuild it on pairs that cite
  old versions.
- VVTA benchmarked is `vvta_2025_02`; `vvta_2026_07` is downloaded to `/data/incoming/vvta/`, not
  restored. Methods says "latest UTA"; rerun the VVTA pass on 2026_07 or not.
- Discussion limitations (review item 9): his sentences that cdot is human only (other species as
  a future direction) and that the private corpora cannot be reproduced.

## Supplement (AI text, to check)

- Not checked against sources: "the live database gave the same rates" (UTA), the vvta_2025_02 and
  VariantValidator 4.0.0 statements, the Table S6 model names and dates, "tens of gigabytes" for
  the VCV XML, the pair sets holding a higher share of Ensembl than ClinVar.
- `validate_safe_versions.py`, which gives the potential substitution numbers in Results, is not
  described in the supplement.
- The by-era text and its claim ("UTA by era", `supplementary.claims.toml`) were written with an
  older explanation of UTA's 2024-2025 dip: about 77% of the pairs UTA misses then cite a version
  UTA holds but aligns to GRCh37 only, about 22% a version it does not hold. Make the text agree
  with the Figure S2 caption.

## Re-measuring (if the co-authors' changes need it)

Final re-measure of 2026-12-15: PyPI cdot 0.2.42, data_v0.2.41, ClinVar 2026-12. Config
`/data/clinvar/2026-12/remeasure.yaml` (`workers: 4`), driver
`/data/clinvar/2026-12/run_remeasure_resume.sh` (12 GB cgroup), worktree
`/data/cdot/paper-remeasure-worktree-final-2026-12-15`, work dir `/data/clinvar/2026-12/remeasure`
(pass tables and the web-service caches are reused). Facts committed in 0dc92d3; PROVENANCE
"Current snapshot". Run nothing else large beside it.

## Follow-ups outside the paper

- VVTA GRCh38 alignment that drops unaligned 5' bases and shifts the transcript (VariantValidator's
  one wrong answer, `NM_014747.2`): noted on SACGF/cdot_private#1, raise with VariantValidator
  together with the rest of that issue.
- cdotlib.org front page: cdot_rest #48, PR #49. After it is deployed: `redis-cli SET
  alignment_count 2417742` on the server (the next data release sets it).
- Server-side HGVS resolution on cdot_rest: discussed 2026-12-15, not decided.
- Ensembl benchmark (SACGF/cdot_private#5): ClinVar has no ENST pairs; candidate sources are
  ClinVar pairs restated on MANE Select ENSTs, or the ClinGen Allele Registry. Not decided for
  this paper.
- `NM_001100631.1` (PRAMEF22) is a second example for BRL-BCM/Allele-Registry#9. Whether a
  transcript aligned over 40% of its length should resolve at all has no issue yet.
- `vibepaper` needs Python 3.11+; the `.venv` on his laptop is 3.10. Move it, or say so in
  `README.md`.
- `rsvg-convert` must be installed for the docx to embed the SVG figures.

## Author list (given 2026-12-12, in the paper since 2026-12-16)

David M Lawrence, Emma Tudini, James Andrews, Thomas Litster, Chung Hoow Kok, Hamish S Scott,
Amanda B Spurdle. Affiliations: Lawrence, Andrews, Litster, Kok 1, 2 and 3 (confirmed 2026-12-16);
Scott 1 and 3; Tudini and Spurdle QIMR (as in the Shariant paper, Tudini 2022). Litster and Kok
are not on the Shariant paper, so their names are as he gave them.
