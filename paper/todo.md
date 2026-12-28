# To do

Open work on the paper. Delete an item when it is done, git history has it. How to work on the paper is in `AGENTS.md`.

The text is finished: everything is in the author's own words (2026-12-28). The numbers are final: don't re-measure
anything unless he asks. Show him 1 thing per message, and commit when he says so.

## 1. bioRxiv preprint

Goes up a few days before the journal submission, so the cover letter can cite its DOI (the journal requires
preprints to be disclosed). bioRxiv takes tool papers that have methods and data. Not medRxiv as well: posting to
both gets it withdrawn. Policies checked 2026-12-27: https://www.biorxiv.org/about/FAQ and
https://academic.oup.com/journals/pages/self_archiving_policy_b

- [ ] Zenodo has only the source code zip of `data_v0.2.42` (10.5281/zenodo.25528005, made by the GitHub link, marked
  MIT), not the JSON.gz files. Upload those as a dataset of their own (CC0). A GitHub release of `v0.3.0` archives the code.
- [ ] Archive the code (`v0.3.0`) on Zenodo, and fill `[Zenodo DOI]` in `abstract.md`.
- [ ] Funding: the Shariant paper (Tudini 2022) has "supported by Australian Genomics (NHMRC Grants GNT1113531
  and GNT2000001)". Confirm with Scott and Spurdle that it covers this work, and any newer grant.
- [ ] Data availability statement: his wording. OUP sample statements:
  https://academic.oup.com/pages/open-research/research-data
- [ ] Licence for the preprint (CC BY suggested, he decides). The co-authors' changes are all in and they are happy (2026-12-28).
- [ ] Post it: New Results, subject area Bioinformatics, with the AI use statement in. Usually appears within 72 hours.

## 2. Submit to Bioinformatics

Details in `bioinformatics_submission_guide.md`.

- [ ] Add the preprint DOI to the cover letter, then submit the same version to Bioinformatics.
- [ ] Cover letter: first draft in `cdot_private` (`submission/cover_letter.md`). To add: why Bioinformatics, the AI use statement (from Acknowledgements), his biocommons link.
- [ ] ORCID iDs, to enter at submission: Lawrence 0000-0001-5464-5830, Tudini 0000-0002-5834-7862,
  Andrews 0009-0005-2142-777X, Litster 0000-0001-8638-6271, Kok 0000-0002-3181-7852,
  Spurdle 0000-0003-1337-7897, Scott 0000-0002-5813-631X.
- [ ] If accepted: add OUP's acceptance notice to the preprint, then the DOI of the published paper.

## Later

- When biocommons hgvs releases uncertain ranges (`c.(…)_(…)del`, #835, on main but not in 1.5.7 or
  1.5.8rc1), update the "Valid HGVS, unsupported by biocommons" row of Table S2 and recount it.
