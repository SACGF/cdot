# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`. What was done is in git history and `rewrite/outline.md`.

## Next

1. Version substitution numbers from the cdot 0.3.0 check (#357), when its re-run is done: facts, Figure S1,
   the supplement's description of the check, PROVENANCE and versions. For him to word: which results
   are from 0.3.0 and which from 0.2.43 (Methods), and the Methods sentence "identical CDS structure,
   alignment gaps, UTR lengths" (gaps only have to match up to the variant).
2. Rebuild, then update the Google Docs (main and supplement), where the co-authors are commenting.
   Keep the comments export out of this repo, which is public.
3. Pangram, Zenodo, submit.

## Before submission (needs facts from him)

None of the statements is in the paper yet. Details in `bioinformatics_submission_guide.md`.

- ORCID iDs, to enter at submission: Lawrence 0000-0001-5464-5830, Tudini 0000-0002-5834-7862,
  Andrews 0009-0005-2142-777X, Litster 0000-0001-8638-6271, Kok 0000-0002-3181-7852,
  Spurdle 0000-0003-1337-7897, Scott 0000-0002-5813-631X.
- Funding (funders and grant numbers) and Conflict of interest.
- Whether to add the NCBI RefSeq and Ensembl teams to `acknowledgements.md`.
- Grace Pendlebury (acknowledgements): confirm agreement to be named.
- Corresponding author is him: confirm with Scott and Spurdle.
- Data availability. The draft in the guide covers the data files; add the code, the ClinVar inputs, and
  that the search and Shariant corpora are private with aggregate counts in the repository.
- AI use: in Methods or Acknowledgements, detail in the supplement, a line in the cover letter
  (the supplement, the captions other than Table 1, the analysis code and the pipeline were
  written with Claude; the main text is his).
- Cover letter, with suggested reviewers.
- Web server: confirm cdotlib.org will be supported for 3 years, which the journal requires.
- Archive `data_v0.2.42`, `v0.2.43` and `v0.3.0` on Zenodo, and fill `[Zenodo DOI]` in `abstract.md`.
- Check which VVTA VariantValidator's production site runs. It was `vvta_2025_02` on 2026-12-22, the one
  used here; `vvta_2026_07` is out.

After submission: delete `rewrite/outline.md` and the line in `AGENTS.md` that points to it.

## Search corpus

- When biocommons hgvs releases uncertain ranges (`c.(…)_(…)del`, #835, on main but not in 1.5.7 or
  1.5.8rc1), update "What cleaning could not fix" in the supplement and recount Table S6.
- Undecided: report rule vs hand agreement in the Table S6 method (DML classified 35
  strings a rule also decides, and agrees on 30) in place of "no second rating".

## Follow-ups outside the paper

- Raise with VariantValidator, with the rest of SACGF/cdot_private#1: the VVTA GRCh38 alignment that drops
  unaligned 5' bases and shifts the transcript (`NM_014747.2`, its one wrong answer).
- Undecided: server-side HGVS resolution on cdot_rest.
- Undecided: Ensembl benchmark (SACGF/cdot_private#5). ClinVar has no ENST pairs; candidate sources are
  ClinVar pairs restated on MANE Select ENSTs, or the ClinGen Allele Registry.
- `NM_001100631.1` (PRAMEF22): add to BRL-BCM/Allele-Registry#9 as a second example, and raise an issue on
  whether a transcript aligned over 40% of its length should resolve at all.
- `README.md`: say that `vibepaper` needs Python 3.11+ (the `.venv` on his laptop is 3.10) and that the docx
  needs `rsvg-convert` to embed the SVG figures.
