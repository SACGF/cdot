# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`. What was done is in git history and `rewrite/outline.md`.

## Resume here (2026-12-28)

Everything Claude worded in the paper is retyped or cut: the main text (2026-12-24) and the supplement (2026-12-28,
Table S4 done, Figure S1 cut). Read the rules at the top of `AGENTS.md` first. The numbers are final: don't
re-measure anything unless he asks. Show him 1 thing per message.

Left to do:

- `rewrite/outline.md`: the passages he typed in d78fad4, 8a3ba66, c9224fc, 1dae610, c271f97 and since, and the main text
  sentence cut in 8a3ba66.
- The Google Doc change list, `output/gdoc_changes_2026-12-23.md` (repo root, not committed): add the retyped
  passages, the supplement cuts (Figure S1 too), and the VariantValidator, Mutalyzer and API date changes from c9224fc.
- Rebuild the Word files with `output/rsvg-convert` on the PATH, so they have their figures.
- Ask him about the line in `AGENTS.md` that says the supplement and captions are AI text.

Commit and push when he says so. Update or delete this section as things are done.

## Next

1. Rebuild, then update the Google Docs (main and supplement), where the co-authors are commenting.
   Keep the comments export out of this repo, which is public.
2. Statements, Zenodo, cover letter (below), Pangram.
3. Post the preprint on bioRxiv (below), then submit to Bioinformatics.

## Before submission (needs facts from him)

Conflict of interest is in the paper, the other statements are not. Details in `bioinformatics_submission_guide.md`.

- ORCID iDs, to enter at submission: Lawrence 0000-0001-5464-5830, Tudini 0000-0002-5834-7862,
  Andrews 0009-0005-2142-777X, Litster 0000-0001-8638-6271, Kok 0000-0002-3181-7852,
  Spurdle 0000-0003-1337-7897, Scott 0000-0002-5813-631X.
- Funding: the Shariant paper (Tudini 2022) has "supported by Australian Genomics (NHMRC Grants GNT1113531
  and GNT2000001)". Confirm with Scott and Spurdle that it covers this work, and any newer grant.
- Data availability statement: his wording. OUP sample statements:
  https://academic.oup.com/pages/open-research/research-data
- Zenodo has only the source code zip of `data_v0.2.42` (10.5281/zenodo.25528005, made by the GitHub link, marked
  MIT), not the JSON.gz files. Upload those as a dataset of their own (CC0). A GitHub release of `v0.3.0` archives the code.
- AI use statement: his wording, in Methods or Acknowledgements and in the cover letter, detail in the supplement.
  From him (2026-12-23): from 2026 he used Claude Code to write code and the paper analysis pipelines, the paper was
  checked by AI, the writing is human. True since 2026-12-28.
- Cover letter: first draft in `cdot_private` (`submission/cover_letter.md`). To add: why Bioinformatics, the supplement's AI use, his biocommons link.
- Archive the code (`v0.3.0`) on Zenodo, and fill `[Zenodo DOI]` in `abstract.md`.

### bioRxiv preprint

Goes up a few days before the journal submission, so the cover letter can cite its DOI (the journal requires
preprints to be disclosed). bioRxiv takes tool papers that have methods and data. Not medRxiv as well: posting to
both gets it withdrawn. Policies checked 2026-12-27: https://www.biorxiv.org/about/FAQ and
https://academic.oup.com/journals/pages/self_archiving_policy_b

- [ ] All co-authors agree to the preprint and its licence (CC BY suggested, he decides). It can't be taken down later.
- [ ] Post it: New Results, subject area Bioinformatics, with the AI use statement in. Usually appears within 72 hours.
- [ ] Add the preprint DOI to the cover letter, then submit the same version to Bioinformatics.
- [ ] If accepted: add OUP's acceptance notice to the preprint, then the DOI of the published paper.

After submission: delete `rewrite/outline.md` and the line in `AGENTS.md` that points to it.

## Search corpus

- When biocommons hgvs releases uncertain ranges (`c.(…)_(…)del`, #835, on main but not in 1.5.7 or
  1.5.8rc1), update the "Valid HGVS, unsupported by biocommons" row of Table S2 and recount it.
- Undecided: report rule vs hand agreement in the Table S2 method (DML classified 35
  strings a rule also decides, and agrees on 30) in place of "no second rating".
