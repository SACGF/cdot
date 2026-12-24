# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`. What was done is in git history and `rewrite/outline.md`.

## Next

1. He retypes Claude's wording (next section), one passage at a time.
2. Rebuild, then update the Google Docs (main and supplement), where the co-authors are commenting.
   Keep the comments export out of this repo, which is public.
3. Statements, Zenodo, cover letter (below), Pangram, submit.

## Claude's wording, for him to retype

The journal says "It is not acceptable to use LLMs or related technologies to draft papers", and the AI
statement says the writing is human. For each: show the current text with what is before and after it, and say what
it needs to say. No replacement prose. He types it, then the facts go in. Delete the line when done.

Main text: done 2026-12-24 (the Figure 1 caption was already his, typed 2026-12-15).

Supplement, all of it (`supplementary.md`). The detail cut on 2026-12-23 is in `notes/evaluation_details.md`, linked
from the supplement. Agreed with him 2026-12-24: Version substitution, How transcript versions drift and the old Table
S4 are cut (Table S5 is now S4). Left to retype:

- [ ] Methods, Evaluation: 1 sentence on how the "only 18% slower" estimate for a distant client was made.
- [ ] Results, Transcript versions cited in ClinVar submissions: accuracy by period, and the residual with a pointer to
  Table S4.
- [ ] Table S1: shorter caption, and the cause descriptions in the table.
- [ ] Table S2: shorter caption and method note, and the class descriptions in the table.
- [ ] Table S3: shorter caption and last paragraph.
- [ ] Table S4: caption, and the cause descriptions in the table.
- [ ] Figure S1: much shorter caption.

When that is done, in bulk: `rewrite/outline.md` (what he typed 2026-12-24 is not recorded there yet), the Google Doc
change list, and the Word files.

## Before submission (needs facts from him)

Conflict of interest is in the paper, the other statements are not. Details in `bioinformatics_submission_guide.md`.

- ORCID iDs, to enter at submission: Lawrence 0000-0001-5464-5830, Tudini 0000-0002-5834-7862,
  Andrews 0009-0005-2142-777X, Litster 0000-0001-8638-6271, Kok 0000-0002-3181-7852,
  Spurdle 0000-0003-1337-7897, Scott 0000-0002-5813-631X.
- Funding: the Shariant paper (Tudini 2022) has "supported by Australian Genomics (NHMRC Grants GNT1113531
  and GNT2000001)". Confirm with Scott and Spurdle that it covers this work, and any newer grant.
- Grace Pendlebury (acknowledgements): he emails when submitting; remove the name if it is declined.
- Data availability statement: his wording. OUP sample statements:
  https://academic.oup.com/pages/open-research/research-data
- Zenodo has only the source code zip of `data_v0.2.42` (10.5281/zenodo.25528005, made by the GitHub link, marked
  MIT), not the JSON.gz files. Upload those as a dataset of their own (CC0). A GitHub release of `v0.3.0` archives the code.
- AI use statement: his wording, in Methods or Acknowledgements and in the cover letter, detail in the supplement.
  From him (2026-12-23): from 2026 he used Claude Code to write code and the paper analysis pipelines, the paper was
  checked by AI, the writing is human. True once the section above is done.
- Cover letter: first draft in `cdot_private` (`submission/cover_letter.md`). To add: why Bioinformatics, the supplement's AI use, his biocommons link.
- Archive the code (`v0.3.0`) on Zenodo, and fill `[Zenodo DOI]` in `abstract.md`.

After submission: delete `rewrite/outline.md` and the line in `AGENTS.md` that points to it.

## Search corpus

- When biocommons hgvs releases uncertain ranges (`c.(…)_(…)del`, #835, on main but not in 1.5.7 or
  1.5.8rc1), update the Grammar gap row of Table S2 and recount it.
- Undecided: report rule vs hand agreement in the Table S2 method (DML classified 35
  strings a rule also decides, and agrees on 30) in place of "no second rating".
