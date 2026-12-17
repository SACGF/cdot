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
- Fonts: Bioinformatics asks for no formatting at submission, only at revision after acceptance
  (`bioinformatics_submission_guide.md`). `reference.docx` is Times New Roman 12 pt, and
  vibepaper 0.14's PDF default matches it (checked 2026-12-17). Revisit at revision, or if the
  paper moves to another journal.
- Length: Original Paper, 7 pages, about 5,000 words (main text 4,364 on 2026-12-16).
- Order: co-authors read it, his remaining sentences, abstract to 150 words, Pangram, Zenodo,
  submit. Delete `rewrite/outline.md` after submission (and the line in `AGENTS.md` that points to it).

## Supplement

## Search corpus (cleaning numbers, Table 3, Table S6)

- Searches that are not HGVS are dropped by `cdot_private` `process_search_hgvs.py` when it
  builds the corpus: ontology and gene IDs such as `HGNC:BRCA2`, URLs, genomic coordinates
  with no variant (`17:43045712:C:T`), SPDI, file and sample names, and pasted text of 8 words
  or more (2026-12-16: 111 queries, 37,494 rows now). 110 of them failed to parse before and
  after cleaning; the other is a pasted sentence that cleaning took a variant out of.
  `search_residual.csv` is from the new corpus (938 failing queries). `cleaning_corpus.csv`, Table 3's percentages and
  Table S6 are still from the corpus with them in (960 + 88 = 1,048 failing, 37,605 rows), because which
  LLM class each of the 110 had was not kept. Recount them with the hand classification
  (next item), then put `failing_n == residual_n + nonhgvs_n` back in the
  `supplementary.claims.toml` check. Drop other false matches he finds the same way.
- Table S6 by rule and by hand. The supplement now says a script classified what a rule
  decides and DML classified the rest by hand, but the hand classification is not done and
  the counts in `residual_taxonomy.csv` are still the LLM ones. To do: he types a class for
  the 75 strings with no `rule` in `cdot_private/residual_to_classify.csv` (the 7 classes
  of Table S6, or `Non-HGVS`); then recount `residual_taxonomy.csv`, and `nonhgvs_n`,
  `residual_n`, `corpus_n` and the three `residual_*_pct` of `cleaning_corpus.csv`, from the
  worksheet (sum the `queries` column per class), and drop the LLM paragraphs from
  PROVENANCE. The rules put 312 queries in No reference where the LLM had 295, so the
  classes will move.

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

David M Lawrence, Emma Tudini, James Andrews, Thomas Litster, Grace Pendlebury, Chung Hoow Kok,
Hamish S Scott, Amanda B Spurdle. Affiliations: Lawrence, Andrews, Litster, Kok 1, 2 and 3 (confirmed 2026-12-16);
Scott 1 and 3; Tudini and Spurdle QIMR (as in the Shariant paper, Tudini 2022). Litster and Kok
are not on the Shariant paper, so their names are as he gave them.

Pendlebury added after Litster on 2026-12-16, for testing HGVS search and cleaning in
VariantGrid/Shariant (12 issues with HGVS in the title across SACGF/variantgrid,
variantgrid_private and shariant-admin, 2023 to 2025). Affiliation left blank at his request;
her GitHub comments give a QIMR Berghofer address, so ask her. Her name is as on GitHub (no
middle initial), so confirm it with her.

Author contributions (CRediT roles), as he gave them on 2026-12-16, in the paper as
`author_contributions.md` (after the Discussion):

- Conceptualization, Software, Writing - original draft: David M Lawrence.
- Software: James Andrews.
- Validation: Emma Tudini, Thomas Litster, Grace Pendlebury.
- Supervision: Chung Hoow Kok (not in the Shariant project, so not its administration or funding).
- Project administration, Funding acquisition, Supervision: Hamish S Scott, Amanda B Spurdle.
- Still to add: Writing - review & editing for every author who reads and comments on the draft.
