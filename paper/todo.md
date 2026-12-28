# To do

Open work on the paper. Delete an item when it is done. How to work on the paper is in
`AGENTS.md`. What was done is in git history and `rewrite/outline.md`.

## Resume here (2026-12-24)

We are retyping everything Claude worded in the paper. The main text is done, and the supplement up to Table S3.
Read the rules at the top of `AGENTS.md` first. The numbers are final: don't re-measure anything unless he asks.

Do these in order, one per message:

1. Table S4 title and caption: show them to him again, he types them.
2. Table S4 cause descriptions, one row at a time. 2 are wrong, the checked numbers are under "Claude's wording"
   below. Ask him first whether to change the row counts and whether to add an "Other" row for the 55 pairs in no
   row. If yes, change the classes in `scripts/aggregate_clinvar_submitted.py`, `clinvar_submitted_residual.csv`
   and its `PROVENANCE.md` entry, and the "add up to less than the total" claim in `supplementary.claims.toml`.
3. Figure S1 caption, much shorter.

Each message has the current text as built (numbers filled in), what comes before and after it, and what it needs to
say. No replacement prose. He types, then: insert it as typed with the numbers as facts, delete its line below, show
the next one. Tell him about factual errors and anything dropped that must stay, but don't reword it. Re-arrange his
words only if he asks, adding none. Check a cause or category against the results before describing it to him.

Then in bulk:

- Claims sidecars, lint and check (not run since the Supplementary Methods, Evaluation paragraph went in).
- `rewrite/outline.md`: the passages he typed in d78fad4, 8a3ba66, c9224fc, 1dae610 and since, and the main text
  sentence cut in 8a3ba66.
- The Google Doc change list, `output/gdoc_changes_2026-12-23.md` (repo root, not committed): add the retyped
  passages, the supplement cuts, and the VariantValidator, Mutalyzer and API date changes from c9224fc.
- Rebuild the Word files with `output/rsvg-convert` on the PATH, so they have their figures.
- Ask him about the line in `AGENTS.md` that says the supplement and captions are AI text.
- Tell him "VV" is used in Supplementary Methods, Evaluation before the Table S3 caption defines it (told once, no
  answer yet).

Commit and push when he says so. Update or delete this section as things are done.

## Next

1. He retypes Claude's wording (next section), one passage at a time.
2. Rebuild, then update the Google Docs (main and supplement), where the co-authors are commenting.
   Keep the comments export out of this repo, which is public.
3. Statements, Zenodo, cover letter (below), Pangram.
4. Post the preprint on bioRxiv (below), then submit to Bioinformatics.

## Claude's wording, for him to retype

The journal says "It is not acceptable to use LLMs or related technologies to draft papers", and the AI
statement says the writing is human. For each: show the current text with what is before and after it, and say what
it needs to say. No replacement prose. He types it, then the facts go in. Delete the line when done.
Show him 1 thing at a time (1 caption, 1 paragraph or 1 question per message), so he doesn't get lost.

Main text: done 2026-12-24 (the Figure 1 caption was already his, typed 2026-12-15).

Supplement, all of it (`supplementary.md`). The detail cut on 2026-12-23 is in `notes/evaluation_details.md`, linked
from the supplement. Agreed with him 2026-12-24: Version substitution, How transcript versions drift and the old Table
S4 are cut (Table S5 is now S4). Left to retype:

- [ ] Table S4: caption, and the cause descriptions in the table.
  The title and caption were shown to him 2026-12-24 and wait for his text. Then the descriptions, 2 of which are
  wrong (checked against the 0.3.0 pass table; the 5,679 total stands). Row counts to change only if he agrees:
  - "Cited reference base does not exist" (401, every `HGVSInvalidVariantError`): only 72 are a reference mismatch.
    291 are positions outside the transcript or CDS (218 before the start of a non-coding transcript, 67 outside the
    CDS, 6 outside the transcript), which would make the position row 3,280. 38 are malformed (13 insertion
    positions not adjacent, 13 start after end, 12 deletion length differs from its sequence).
  - "Resolves through the cited historical version to a coordinate that differs" (962): 343 have `=` as ClinVar's
    genomic HGVS, and for 326 of those GRCh38 already has the submitted base (311 of the 343 are at the same
    position). Others include paralogs (`NM_201402.2`, 122) and indels in repeats. At least 199 cite the current
    version, so "historical" is wrong for them.
  - No chromosome alignment (13): right. 12 aligned to a patch or alt scaffold only, 1 absent.
  - Position does not exist (2,989): right, 2,786 of them before the start of the transcript (`c.-N`).
  - Grammar (1,259): 672 single variants in brackets (`c.[68A>G]`), 322 repeats, 145 dup or del with a count,
    69 insertions given as a length, 51 other.
  - In no row (55): 48 where the genome-built transcript sequence has an unknown base (N), 2 `c.` on a non-coding
    transcript, 5 that raise nothing when resolved again. Ask if he wants an "Other" row.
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
<<<<<<< Updated upstream
=======
- Grace Pendlebury (acknowledgements): he emails before the preprint is posted; remove the name if it is declined.
>>>>>>> Stashed changes
- Data availability statement: his wording. OUP sample statements:
  https://academic.oup.com/pages/open-research/research-data
- Zenodo has only the source code zip of `data_v0.2.42` (10.5281/zenodo.25528005, made by the GitHub link, marked
  MIT), not the JSON.gz files. Upload those as a dataset of their own (CC0). A GitHub release of `v0.3.0` archives the code.
- AI use statement: his wording, in Methods or Acknowledgements and in the cover letter, detail in the supplement.
  From him (2026-12-23): from 2026 he used Claude Code to write code and the paper analysis pipelines, the paper was
  checked by AI, the writing is human. True once the section above is done.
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
