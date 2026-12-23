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

Main text:

- [ ] Introduction, the paragraph "VariantValidator extends UTA (VVTA) to ...". Must keep: the 2 counts, same schema
  as UTA so it works with biocommons hgvs, and that it needs a local Postgres database (the Discussion relies on this).
  The 249 scaffold-only versions can go. Shown to him 2026-12-23, waiting for his text.
- [ ] Methods, JSON format, 1 sentence: "The schema remains the same for a single or multiple build file, ...".
- [ ] Methods, Version substitution: "(before the variant)" after "alignment gaps".
- [ ] Methods, Evaluation, web services, the paragraph "To benchmark performance, we timed each of the ... requests above".
  Must keep: median time per request, the batch sizes and replicates, no pair sent twice (server caches).
- [ ] Results, Throughput, 1 sentence: "They also need a request for every HGVS, while cdot REST fetches each
  transcript once and resolves HGVS locally ...".
- [ ] Table 1 caption: "Each alignment is counted once, under the source it was taken from, ...".
- [ ] Table 2 caption. Must keep: median (IQR), replicates, same pairs, engine and sequences, public UTA on fewer pairs, both dates.
- [ ] Table 3 caption. Must keep: what the last 2 columns count, and why the counts add up to more than the total.
- [ ] Figure 1 caption, A and B.

Supplement, all of it (`supplementary.md`). Claude did a first pass of cuts on 2026-12-23 (6,700 words to
3,200, text only deleted, not reworded). He reads it next and says what else can go, then retypes what is left.
Words per section, without the tables:

- [ ] Methods: Version substitution (260), Evaluation (850)
- [ ] Results: VVTA's own alignments (50), Current-version ClinVar check (90), Transcript versions cited in ClinVar
  submissions (290), Shariant (30), What cleaning could not fix (120), How transcript versions drift (150)
- [ ] Captions and notes: Tables S1 and S2 (50), S4 (190), S5 (240), S6 (150), S8 (50), S9 (110), Figures S1 (130)
  and S2 (80)
- [ ] Tables S3 (JSON fields) and S7 (cleaning operations) are removed, they are in `docs/json_data_format.md` and
  `docs/advanced_usage.md`. When the cuts are finished, renumber Tables S4 to S9 here, in the main text, `README.md`, `PROVENANCE.md`, the claims, the Snakefile and scripts.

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
- Archive the code (`v0.2.43` and `v0.3.0`) on Zenodo, and fill `[Zenodo DOI]` in `abstract.md`.

After submission: delete `rewrite/outline.md` and the line in `AGENTS.md` that points to it.

## Search corpus

- When biocommons hgvs releases uncertain ranges (`c.(…)_(…)del`, #835, on main but not in 1.5.7 or
  1.5.8rc1), update "What cleaning could not fix" in the supplement and recount Table S6.
- Undecided: report rule vs hand agreement in the Table S6 method (DML classified 35
  strings a rule also decides, and agrees on 30) in place of "no second rating".
