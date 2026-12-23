# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`. What was done before 2026-12-16 is in git history and `rewrite/outline.md`.

## Next

The 2026-12-16 print (`output/cdot_2026-12-16.{pdf,docx}` and
`output/cdot_supplementary_2026-12-16.{pdf,docx}`, built from `main` at df3db06) is with the
co-authors (sent by 2026-12-22). They are commenting in a Google Doc.

1. Main text comments are folded in (2026-12-22). Author order settled the same
   day (Spurdle second last, Scott last). Keep the comments export out of this repo, which is public.
2. The numbers are re-measured with cdot 0.2.43 and data 0.2.42 (2026-12-22), and transcript version drift
   now uses every accession (2026-12-23).
3. Next: "Sentences for him to write or change" below, then the Google Docs (main and supplement).

## Before submission (needs facts from him)

From the Bioinformatics author guidelines (read 2026-12-12; `bioinformatics_submission_guide.md`).
None of these statements is in the paper yet.

- ORCID iD for the submitting author (his is on the Shariant paper's record); the others to collect.
- Author contributions as CRediT roles, one line per author.
- Funding (funders and grant numbers), Conflict of interest, whether to add the NCBI RefSeq and
  Ensembl teams to `acknowledgements.md`.
- Data availability. The draft in `bioinformatics_submission_guide.md` covers the data files; add
  the code, the ClinVar inputs, and that the search and Shariant corpora are private with
  aggregate counts in the repository.
- AI use: in Methods or Acknowledgements, detail in the supplement, a line in the cover letter
  (the supplement, the captions other than Table 1, the analysis code and the pipeline were
  written with Claude; the main text is his).
- Cover letter (checklist in `bioinformatics_submission_guide.md`), with suggested reviewers.
- Corresponding author: him (2026-12-12); confirm with Scott and Spurdle.
- Archive the data and code releases the final re-measure uses on Zenodo (`data_v0.2.42`, `v0.2.43` and `v0.3.0`), fill `[Zenodo DOI]` in `abstract.md`.
- A web server must be HTTPS, have its URL in the manuscript and be supported for 3 years.
- Fonts: Bioinformatics asks for no formatting at submission, only at revision after acceptance
  (`bioinformatics_submission_guide.md`). `reference.docx` is Times New Roman 12 pt, and
  vibepaper 0.14's PDF default matches it (checked 2026-12-17). Revisit at revision, or if the
  paper moves to another journal.
- Length: Original Paper, 7 pages, about 5,000 words (main text 4,364 on 2026-12-16).
- Order: co-authors read it, his remaining sentences, abstract to 150 words, Pangram, Zenodo,
  submit. Delete `rewrite/outline.md` after submission (and the line in `AGENTS.md` that points to it).

## Sentences for him to write or change

From an outside AI review, checked against the paper and facts on 2026-12-22. Its mechanical fixes
are applied. He types these (`AGENTS.md`), most important first, then the same edit goes in the
Google Doc. The quotes are the current text.

- [ ] **Results, Transcript version substitution:** no new sentence. The numbers now include pairs with an
  alignment gap and use the cdot 0.3.0 check (#357), so they change after its re-run.
- [x] The other seven, 2026-12-23. Typed: ClinVar ("all but 4 of the non-current transcript versions"),
  Throughput ("network" deleted), Introduction ("errors that they could not fix"). Left as they are: the
  abstract (174 words, 150 is only recommended; shorten it if the editor asks), Lansdon 2026
  (Wildeman 2008 and Lefter 2021 already make the point), cdot against VVTA in the Discussion
  (the Introduction covers it), and "reading GTF/GFFs" went in Results, not the Discussion.

## Supplement

## Search corpus (cleaning numbers, Table 3, Table S6)

- Grammar gap includes uncertain ranges (`c.(…)_(…)del`), which biocommons hgvs parses on
  main (#835, merged 2026-08-08) but not in 1.5.7 or 1.5.8rc1. The supplement says so
  ("What cleaning could not fix"). When it is released, update that sentence and recount
  Table S6.
- Undecided: report rule vs hand agreement in the Table S6 method (DML classified 35
  strings a rule also decides, and agrees on 30) in place of "no second rating".
- `paper/slides/make_figs.py` residual and cleaning charts have old hard-coded numbers
  (n = 1,118, 1,678 rescued). Only matters if the talk deck is reused.

## Re-measuring

Check for newer releases of every external resource first. `vvta_2026_07` is out, but
VariantValidator's production site still ran `vvta_2025_02` on 2026-12-22, which is the version to match.

Last re-measure, 2026-12-22: PyPI cdot 0.2.43, data_v0.2.42, ClinVar 2026-12. Config
`/data/clinvar/2026-12/remeasure-0.2.43.yaml` (`workers: 4`), driver
`/data/clinvar/2026-12/run_remeasure_0.2.43.sh`, worktree
`/data/cdot/paper-remeasure-worktree-2026-12-22`, work dir `/data/clinvar/2026-12/remeasure`
(pass tables and the web-service caches are reused). PROVENANCE "Current snapshot". It took 6.4
hours. Run nothing else large beside it.

## Follow-ups outside the paper

- VVTA GRCh38 alignment that drops unaligned 5' bases and shifts the transcript (VariantValidator's
  one wrong answer, `NM_014747.2`): noted on SACGF/cdot_private#1, raise with VariantValidator
  together with the rest of that issue.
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

David M Lawrence, Emma Tudini, James Andrews, Thomas Litster, Chung Hoow Kok,
Amanda B Spurdle, Hamish S Scott. Affiliations: Lawrence, Andrews, Litster, Kok 1, 2 and 3 (confirmed 2026-12-16);
Scott 1 and 3; Tudini and Spurdle QIMR (as in the Shariant paper, Tudini 2022). Litster and Kok
are not on the Shariant paper, so their names are as he gave them.

Grace Pendlebury is in `acknowledgements.md`, not an author (2026-12-22), for testing HGVS search
and cleaning in Shariant. Confirm the spelling and agreement to be named.

Author contributions (CRediT roles), as he gave them on 2026-12-16, in the paper as
`author_contributions.md` (after the Discussion):

- Conceptualization, Software, Writing - original draft: David M Lawrence.
- Software: James Andrews.
- Validation: Emma Tudini, Thomas Litster.
- Supervision: Chung Hoow Kok (not in the Shariant project, so not its administration or funding).
- Project administration, Funding acquisition, Supervision: Hamish S Scott, Amanda B Spurdle.
- Writing - review & editing: all authors, as one sentence at the end (changed 2026-12-22).
