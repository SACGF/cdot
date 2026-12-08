# Runbook: rewriting the paper in the author's own words

The main text of the paper was AI-generated. The author (Dave) is rewriting it so that it is
his own prose and reads as human-written. This file is for an agent picking up the work.
Read it, then `outline.md` in this directory, before doing anything.

## Files

- `paper/rewrite/outline.md`: the reverse outline. One entry per target paragraph, in reading
  order, each with Job, Opens with, Lands on, Beats, Must keep (facts, citations, checked
  claims), Flags, then the author's dictation and the accepted text. The structural
  changes (splits, merges, moves) are listed at the top and have already been decided.
- `paper/*.md`: the paper sections. Accepted text is copied into these.
- `paper/*.claims.toml`: claims sidecars. Rewording breaks their quotes, and they are fixed
  after each section goes in.

## The loop, per one or two paragraphs

1. **Present the next paragraph(s)** from `outline.md`. Always start with **"Where you
   are"**: the section, the paragraph number out of how many, what the previous paragraphs
   established and what comes next. Then give the opening, the landing point and the beats
   as short notes, with real numbers filled in (look them up in
   `paper/empirical_results/*.csv`). The author asked for this context. Without it the
   beats are hard to write from.
2. **The author dictates** (or types: on 2026-11-30 he typed the Results). Dictation arrives as speech-to-text, with slips ("HTVS",
   "Ensemble", "CDOT"), false starts and filler.
3. **Record the dictation verbatim** in `outline.md` under "Your version (as dictated)".
4. **Make a draft by cutting and joining only.** The author's rule: *you may chop, cut,
   reorder and join his sentences, but never add words.* Allowed:
   - deleting filler, false starts and repeats ("basically", "So", "And", "a lot of, well,")
   - joining or splitting sentences, and reordering his words
   - fixing speech-to-text slips and names (HGVS, Ensembl, GRCh37, cdot, PostgreSQL)
   - filling an "X" or a rough number he gave with the real value as a `{{ fact }}`, and
     adding `[@citations]`, since that is markup, not prose
   - inserting exact words or phrases he dictates as a correction ("put opt-in and flagged in
     brackets after...")
   Not allowed: rephrasing, tightening, "light tidies", or adding linking words. A Claude
   "light tidy" of his dictation scored 100% AI on Pangram. His own words, cut only, scored
   100% human every time (I1, I2, I3).
5. **Give feedback in this format.** Quote each sentence that needs work, say what's wrong
   with it, and let him re-dictate. For missing content, say where it goes and what it must
   say, with the numbers. Don't write replacement prose. Check:
   - structure: does it open on the topic and land on the point?
   - facts and citations dropped from the beats
   - factual errors. He welcomes these being caught. Examples so far: "p." can't be
     converted to genomic coordinates; UTA isn't the *only* provider, because cdot is one;
     the tool comparison runs on the public injected corpus, not the private search corpus.
   - overlap with paragraphs already written
   - filler that cutting can fix, and tense clashes that can't be fixed without a word from
     him
6. Once he's happy, mark the entry **"Accepted"** in `outline.md`.
7. **When a section is complete**, copy the accepted paragraphs into the section `.md`,
   rewrite its claims sidecar to match the new sentences, and make the checks pass:
   ```
   .venv/bin/snakemake -s paper/Snakefile --cores 1        # refresh output/facts
   .venv/bin/vibepaper lint --config paper/paper.toml --numbers --unused
   .venv/bin/vibepaper check --config paper/paper.toml
   .venv/bin/vibepaper wordcount --config paper/paper.toml
   ```
   A fact that is no longer cited either goes under `[lint] unused_ok` in `paper.toml` or is
   removed. Keep facts that are used elsewhere.

Pangram is not run on every paragraph any more. The method has been shown to work, so it
runs once on the whole main text at the end. He pastes the text in himself. Give it with
the numbers rendered and without `{{ }}` or `[@...]` markup.

## Each Results paragraph needs one central result about cdot

His rule (2026-11-26): a paragraph earns its place only if it can be summarised in one line
as a result, and that result is a claim about cdot that we care about. "We store gaps and
VEP doesn't apply them" fails: biocommons HGVS applies the gaps, not cdot, and VEP's
behaviour isn't our result (R1b was cut for this). A paragraph that only sets up another,
describes a table, explains a residual, or repeats another paragraph's result on a different
corpus gets merged, moved to the supplement, or deleted. Write the one-line result in the
outline entry before presenting the paragraph.

## When he asks for a change to data or facts

Do it properly, in the facts pipeline, not in the prose. For example, the UTA count is now
measured by `paper/scripts/compute_coverage.py` from the uta_20241220 dumps, as
`coverage.uta_count`. Follow `paper/AGENTS.md` and the repository's `AGENTS.md` (branches,
`#112 - ...` commit subjects, no Claude attribution lines in commits).

## Word budget

Bioinformatics allows about 5,000 words of main text. After the Introduction and Methods
rewrites the main text was 4,898 words (Methods grew from about 500 to 966, the Introduction
from about 440 to about 780). After the Results restructure (2026-11-26) it is 3,811, with
Results at about 1,090 and the Discussion at about 650, so the budget is no longer tight.
Keep an eye on `vibepaper wordcount` as Results and the Discussion are rewritten. The detail
of Methods was moved to Supplementary Methods for the same reason.

## Rules for the Discussion

Agreed 2026-11-30. Open on the main finding, answering the Introduction's question. One
point per paragraph, opening on the topic and landing the point (one line, like the Results
rule). Interpret, don't repeat: refer back to Results instead of restating numbers. No new
results. Compare with prior work and say why they differ. Each limitation comes with what it
means. Close on the implication, not a summary.

## Current state

- **Introduction: done.** All 11 paragraphs are accepted and in `introduction.md`, with
  claims updated.
- **Methods: done.** All 6 paragraphs (M1 to M6) are accepted and in `methods.md`. M3 now
  leads with `fix_hgvs()` (the recommended entry point) and ends on `clean_hgvs()` (the pure
  string function); the MANE gene lookup moved from M5 into M3. `methods.claims.toml` has one
  claim (the remote UTA subset). The old Methods detail is in `supplementary.md` under
  Supplementary Methods, as "... (detail)" subsections, which stay AI text for now, to be
  lightly edited later. Some of it overlaps the older supplementary subsections, which needs
  tidying.
- **Results: done (2026-11-30).** Seven paragraphs (R1, R2a, R2b, R3, R4a, R4b, R5), each
  with one central result about cdot, all typed by him (not dictated), cut and joined, and in
  `results.md` with `results.claims.toml` rewritten. The Ensembl 818-pair sentence was cut
  from R2a (a separate ClinGen MANE test set whose result is R1's); its numbers are in
  Supplementary Results. New facts made for it: `clinvar_submitted.not_current_in_uta_pct`
  (UTA holds 76.1% of the non-current versions cdot holds 99.3% of) and
  `benchmark.cdot_rest_prefetch_vs_uta_remote_ratio` (5,738). Methods M6 (Evaluation) was
  put into past tense; M1 to M5 stay present because they describe how the software works.
  Results is past tense. Main text is 3,362 words.
  **Next:** the Discussion, then an informality pass over Results and the Discussion.
- **Introduction edits (2026-12-02).** I3 now states the central goal (resolve as many HGVS
  strings as possible: valid strings fail on missing data, and many real-world strings are
  invalid) and I4 says cdot extends existing libraries instead of resolving HGVS itself.
  "HGVSs" became "HGVS strings". D1 answers the I3 sentence directly.
- **Where we left off (2026-11-30, before lunch).** Results is finished (R2a to R5 typed by
  him in one session, one paragraph at a time, with "anything I missed or could do better"
  feedback after each). The Discussion is **restructured, not yet written**: five paragraphs
  (D1 two corpora, two failure modes; D2 general source; D3 other repair tools; D4
  limitations; D5 what cdot makes possible), with outline entries in `outline.md`, one brief
  each in `discussion_briefs.md`, and `discussion.md` cut to the new shape as AI
  placeholders under `## D1` to `## D5` headings. The 1,468 submitted-string cleaning count
  moved from the Discussion to Supplementary Results. **Next:** present D1 from its brief
  ("Where you are" first), and he types it. All work is committed and pushed on branch
  `paper-r2b-uta-versions-112`; no PR yet.
  Pending decisions for him:
  - `todo.md` still has a review item for the old AI R5 sentence about drift being
    concentrated in a few accessions (`*_accessions_drift_pct`, `*_top5_drift_share_pct`).
    His R5 replaced it. Delete the item unless he wants that point back.
  - Optional link for R5: the structure check flags 99.9% of drifting RefSeq pairs and
    100% of Ensembl (`version_stability.*_drift_struct_flagged_pct`, in Supplementary
    Methods). Not used yet.
  - The Table 2 caption could say the provider-verified prefix fix (1 rescue) needs the
    transcript data; he left that point out of R4a.

- **Discussion: all five accepted and in `discussion.md` (2026-12-03). Abstract next.** D5
  returns to the central goal and says cdot is a standalone open source project on GitHub
  under the MIT licence (before this only the abstract's Availability block said so).
  `discussion.claims.toml` was rewritten and `adoption.census_date` added to `unused_ok`,
  and lint, check and wordcount were run on the desktop (2026-12-03): 39 asserts pass, every
  fact is referenced, and the main text is 3,283 words (Discussion 481). Lint does not flag
  `[@Pawliczek2018]` and `[@VariantValidator400]`, which are now uncited and still in
  `references.bib`. The desktop's `.venv` is Python 3.10, where `vibepaper lint` and `check`
  fail on `import tomllib`; run them with `tomli` aliased to `tomllib` or under Python 3.11. The `## D1:` to
  `## D5:` headings in `discussion.md` are Claude's words, for him to change. The
  Discussion is about 530 words, after he added two sentences to the end of D2 on GTF/GFF
  being large, redundant and hard to parse (cdot does it once).
  Open for him: an optional D4 clause on genome patch releases (transcripts on patch
  scaffolds depend on which patch FASTA the user has; SACGF/cdot#295, and a comment on #283).
- **To add (raised by him 2026-12-03, not written yet): cdot as a general source of gene and
  transcript annotation and coordinates, outside HGVS, and as a resource LLM agents can use.**
  Nothing in the main text says either. The nearest text is M2 (the MANE and canonical tags
  are copied) and the end of D2 (JSON "for others to use"). D2 is the likely place, written
  by him from a brief. What exists to back it: cdotlib.org serves `llms.txt` (linked from
  the home page), an OpenAPI spec and an agent skill (SACGF/cdot_rest#15, #16). There is no
  MCP server. As a trial on 2026-12-03, Claude started from the home page and found where
  GATA2 is on GRCh38 with curl alone (MANE Select `NM_032638.5` / `ENST00000341105.7`,
  NC_000003.12, minus strand, 128,479,427 to 128,493,201 1-based). That is one lookup, not
  a measured result, so the text can say the API is documented for agents but not how well
  they do with it. The trial found three server problems to fix before the paper points
  agents at it: the docs said `aln_method` is `genebuild` for Ensembl when everything is
  `splign` (SACGF/cdot_rest#29, PR #31), `/gene/<symbol>` only has the genome build of the
  last file loaded, which was T2T (SACGF/cdot_rest#30), and a region query on an unknown
  contig returns a 500 (not raised). A claim about use outside HGVS would also want an
  adopter that uses the JSON for gene or transcript lookups.
- **D4 accepted (2026-12-03).** Two passes, typed by him. Three sentences: the two
  potentially unsafe operations (version substitution, genome sequence in place of the
  transcript's), the defaults (substitution off, a warning when a RefSeq transcript is known
  to differ, which can be set to an error so `ChainedSeqFetcher` falls back), and future work
  (retrieve the transcript sequences and compare them to the genome). He dropped the grammar,
  Ensembl evidence and currency limits; they stay in the supplement. The brief's "mismatches
  are not stored" was corrected: the data has `genome_mismatch` (which transcripts differ and
  by how many bases, not which bases). Methods M1 gained his sentence on how a data release
  is updated (a line of YAML, then a GitHub workflow), replacing the stale "automating that
  is planned".
- **D3 accepted (2026-12-03).** Three passes, typed by him. Framed as a lightweight
  Python library whose fixes are pure string operations (the brief was rewritten to match,
  after he objected that cdot's cleaning is not different in kind from the other tools). He
  left out a chaining sentence as implied. The search corpus is not all Shariant (it also
  holds variantgrid.com and runx1db searches), so the text says "18 Australian clinical labs
  and research users". It cites `literature.shariant_n_labs` and `[@ShariantSite]`, and drops
  `[@Pawliczek2018]` and `[@VariantValidator400]`, which are cited nowhere else: remove them
  from the bibliography when the Discussion goes into `discussion.md` if lint flags them.
- **Discussion: D1 and D2 accepted (2026-12-03), D3 next.** Both typed by him, cut and
  joined, and recorded in `outline.md` and `discussion_briefs.md`; `discussion.md` still
  holds the placeholders until all five are done. D1 dropped the two-corpora contrast
  sentence ("These are distinct problems" was cut at his request), so the 1,468 vs 1,828
  cleaning counts are not referred to from the Discussion. D2 now opens on what an HGVS
  library needs and carries the deployment point (his third "thing cdot does": more
  transcripts, cleaning, simpler deployment). The briefs for D2 and D4 were extended the
  same day: D4 gains his two limitations (mismatches are not stored, so `FastaSeqFetcher`
  gives the genome's base for RefSeq; version substitution checks structure, not sequence).
  With version substitution in D4, D5 can skip "safe by default".
  A size comparison against UTA and SeqRepo was considered for D2 and dropped (he found the
  local Postgres cluster was only 24 MB, and no SeqRepo snapshot was found; both checks were
  on the laptop `dml-XPS-15-9560`, which may not be the machine that holds UTA and SeqRepo). cdot files are 90 to 149 MB in data_v0.2.38. "large" in D2 has no number behind
  it.
- **Informality pass: Introduction and Methods done.** The written text keeps spoken register ("you",
  contractions, "So"/"And"/"But" openers, "a bit of", "many, many"). Claude gives three
  informal sentences at a time with the reason, he re-dictates them, and they are swapped in
  by cutting only. He has approved small mechanical fixes on top (deleting a word, "their" →
  "its", expanding a contraction, cutting a repeated sentence, cutting ", it" to fix a
  dangling modifier). Dictations are recorded in `outline.md` under each entry.
  - **Done:** the whole Introduction and the whole of Methods (M3 to M6; M1 and M2 were
    already formal). He keeps the conversational I1b opener ("One of the surprising things
    we've seen").
  - **Left for his paper edit (noted, not fixed):** I1a "convert them" after the singular
    "The c. form"; I3 list not parallel
    ("cleaning … collecting … and conversion"); I4 "server" twice.
  - Do another pass over Results and the Discussion once they are written. After the passes
    he prints the paper and edits it by hand.
- **Abstract: done (2026-12-07).** Motivation and Results typed by him, minimal fixes and
  approved cuts only, in `abstract.md` with `abstract.claims.toml` rewritten (168 words for
  the two parts after two rounds of approved cuts; the author guidelines recommend a maximum
  of 150 words, see `bioinformatics_submission_guide.md`). The same day R1 gained a sentence
  and Table 1 (transcript versions by source and build and the number in the latest release),
  both in his words, Ensembl T2T was added to the coverage counts (2,193,231 alignments,
  7.3x UTA, 1,835,279 distinct transcript versions on data 0.2.36), and the throughput and
  cleaning tables became Tables 2 and 3. All the main text is now his. **Next:** the
  formality pass, then the review of past versions (see "After the humanizing pass").
- **Where we left off (2026-12-07, end of session).** He picked shortlist items 1, 2, 4, 5,
  7, 8 and 13 from `past_versions_review.md` to bring back, as briefs one at a time, each with
  "Where you are" and the surrounding sentences quoted from the built text
  (`paper/build/paper/*.md`, not from memory: a number quoted from memory was wrong once).
  Done: 1 (R3 load time, "once loaded it averaged"), 2 (R1, T2T "previously unavailable to
  Python HGVS libraries"), 4 (Methods, `fix_hgvs()` "offers the novel ability to substitute
  another version"; a novelty check is on `todo.md`), 5 (R4 names the VariantGrid platforms,
  new `[@Homan2021]`), 7 (D3 opens on LOVD, then VariantValidator and Mutalyzer "designed more
  as validators"; the "installing tools or data, or making web requests" clause went with the
  old first sentence), 8 (D3, "the closest being LOVD HGVS checker"), 13 (I3, "These records
  were up to 15 years old", and after 13b "many years" is gone).
  Second round, decided the same day (see the top
  of `past_versions_review.md`): briefs for 3, 6, 12, 13b and 14, then four main-text points
  from the supplement-only list; 15, 16 and 17 were written into the supplement by Claude.
  All of the second round is done (2026-12-07; what went where is at the top of
  `past_versions_review.md`), and so are the section 5 fixes, except two left on `todo.md`
  (the "..." rows of Tables S1 and S2, and the RefSeq release counts in Supplementary
  Methods, which count the UTA and historical-file entries). **Next:** the formality pass,
  then Pangram and his printed edit. Open: the abstract is 165 words against a
  recommended 150; R1 "Adding T2T ... brings in 425,133" does not say these are alignments;
  the branch has no PR and is behind `main`; the paper's numbers are still on data 0.2.36.
- **Where we left off (2026-12-07, formality pass, second session).** The pass is under way:
  three sentences at a time quoted from the built text, he retypes, swapped in with minimal
  fixes, recorded in `outline.md` under each entry as "Formality pass ... (as typed,
  2026-12-07)", lint and check run, one commit per swap.
  - **Results: done** (R1 to R5). From his list: R1 "additional alignments", the R2 Shariant
    parenthesis and the R4 Table S6 pointer are fixed. Left as he typed them, each pointed
    out to him: "ClinVar release" (plural verb); "averaged 741" in R3 (741 is the median of
    the timed passes); "830x" and "5,738x"; "public UTA" then "remote UTA" in R3; the rest of
    the Shariant sentence (36,010 has no noun, "vs UTA", "so test conversion only"); and in
    the R5 last sentence the comma splice ("749 failed to resolve, the rest produced") and
    "~11M".
  - **R5 last sentence was rewritten for a fact.** It now gives the share the check flagged
    (23.4% of about 11M, computed in the template from `n_unsafe_substitutions` and
    `n_safe_substitutions`) and the 749 accepted substitutions that failed to resolve. The
    749 were only counted in the run, so `validate_safe_versions.py` now writes them to
    `output/version_safety_unresolved.csv`, and `todo.md` has an item to examine them after
    the re-run.
  - **Discussion: D1 done, D2 as far as its third sentence.** Left as typed in D1's last
    sentence: "allowing the quantification of error types, and benchmark our cleaning
    function" is not parallel. Its "a large proportion" claim was removed from
    `discussion.claims.toml` with the wording (40 asserts now).
  - **Given to him and not yet retyped (D2):** "This has proven useful to the community,
    demonstrated by adoption by ..."; "There are 3 Rust projects ... showing usefulness
    outside Python ecosystem"; "GTF/GFF file format is large, ... and there are historical
    changes, and differences ..." (with the next sentence, "cdot does this once and presents
    it as quick, compact and easy to parse JSON"). Start the next session by rebuilding and
    quoting these three again.
  - **Still to do, in order:** the rest of the Discussion (D3 "the closest being LOVD HGVS
    checker", D3 to D5 in general, and the `## D1` to `## D5` headings, which are Claude's
    words; the `## R1:` to `## R5:` labels in the Results headings and the "(Results R2)" and
    "(Results R4)" pointers that rely on them have not been raised with him yet), then the
    abstract, then what the first pass left in the Introduction (I1a "convert them" and the
    unexplained example string, the I3 list, I4 "server" twice) and Methods (M6 "Benchmarks
    were run after warm up and SeqRepo file descriptor cache enabled. Initial load and
    timings were recorded separately."). When the pass is done: give him the word count,
    remind him the abstract is over the recommended 150 words, and give the main text with
    numbers rendered and no `{{ }}` or `[@...]` markup for Pangram.
- **Where we left off (2026-12-08, formality pass, third session).** The Discussion is done:
  D2 finished, D3, D4 and D5 retyped and swapped in (recorded in `outline.md`), and the
  `## D1:` to `## D5:` headings removed from `discussion.md` (the author guidelines give no
  rule, and none of 4 recent Bioinformatics software papers read had Discussion subheadings).
  Left as typed and pointed out to him: the last D3 sentence has "so" twice (the end of the
  sentence was kept on a reading of his "..."), "HGVS repair" beside "cleaning tool" in D3,
  the comma in "validators which report, rather than fix errors", and the note-form
  parenthesis in D4. `literature.shariant_n_labs` is uncited ("multiple clinical labs") and
  listed under `unused_ok`. Not decided by him: the `R1:` to `R5:` prefixes on the Results
  headings, and the "(Results R2)" and "(Results R4)" pointers in the Discussion and the
  supplement that rely on them. **Next:** the abstract, then the Introduction and Methods
  leftovers listed in the entry above.
  He does not mind "x" ("7.3x", "830x") and "vs" in the text and will let the journal's
  editor change them (2026-12-08), so do not raise them in the formality pass.
- **Where we left off (2026-12-08, end of session).** The formality pass has finished the
  Discussion and the abstract. Abstract: every Motivation and Results sentence was retyped
  and swapped in (recorded under A1 and A2 in `outline.md`). The invalid-strings point is
  its own paragraph at the end of the Motivation, as a short story ("Users searching for
  variants often entered invalid HGVS strings. We could often tell what they intended ...");
  he wants the story there. The cleaning sentence was typed without a subject and went in as
  "After cleaning invalid strings, parsing improved from ...", with a new claim in
  `abstract.claims.toml` (41 asserts). The abstract's two parts are about 193 words against
  the recommended 150.
  **Given to him and not yet retyped (Introduction leftovers).** Start the next session by
  rebuilding and quoting these three again from `paper/build/paper/introduction.md`:
  1. First paragraph: "The c. form (`NM_000492.4:c.1521_1523del`) is typically preferred ...
     In genomics, we need to convert them to genomic coordinates." ("convert them" after a
     singular, twice in the paragraph; the example string is not introduced; "genomics ...
     genomic").
  2. "We had to solve a number of problems: cleaning invalid HGVS strings, collecting as many
     historical transcript versions as possible, and conversion between different genome
     builds." (list not parallel; "a number of" for 3).
  3. "JSON is also the standard format for transferring data across the internet via a REST
     server, which means it was easy to provide a web server which can be accessed through
     most workplace firewalls." ("server" twice, "which ... which", "which means it was
     easy", mixed tenses).
  **Then, in order:** Methods M6 ("Benchmarks were run after warm up and SeqRepo file
  descriptor cache enabled. Initial load and timings were recorded separately."); his
  decision on the `R1:` to `R5:` prefixes of the Results headings and the "(Results R2)"
  style pointers (Claude's recommendation: drop the prefixes and point by topic or table);
  his answer on whether the last D3 sentence ends at "general patterns" (it has "so" twice);
  then the word count, the reminder about the abstract's length, and the main text with
  numbers rendered and no `{{ }}` or `[@...]` markup for Pangram. Work is on branch
  `paper-formality-pass-112`, pushed, no PR.
- **Review of past versions: done (2026-12-07).** The lists are in
  `past_versions_review.md`: a shortlist of 18 gone items, supplement-only items the main
  text may need, minor gone items, deliberate retractions not to restore, and errors found in
  the current text (stale pointers in the supplement, unused bibliography entries). It was
  run before the formality pass so that restored text gets one pass. His decisions so far
  are at the top of that file.
- **Abstract (older note).** (Discussion: see above.) Their outline entries describe the target
  structure. The LOVD/VariantValidator/Mutalyzer move into Results is done; the Discussion's
  first paragraph is the moved two-corpora point, a placeholder for D1. Do the Abstract last.
- **Supplementary Results** is AI text moved from Results, joined lightly. Tidy it with the
  rest of the supplement later.
- **Figure caption, table captions, supplement:** optional, later.

## After the humanizing pass (agreed 2026-12-03)

In this order, once the Discussion and Abstract are in his words:

1. **Formality pass over the whole main text.** The same method as the "informality pass"
   below (three sentences at a time that are too spoken for a journal, with the reason, he
   re-types them, swapped in by cutting only). Results and the Discussion have not had it.
   The Introduction and Methods have, so for those only pick up what the first pass left,
   including the "Left for his paper edit" list and the paragraphs changed on 2026-12-02.
2. **Review every past version of the paper for ideas that were cut.** `paper/` has about
   135 commits going back to 2023-03-01 (`git log --all --follow -- paper/<section>.md`),
   and the early files were deleted or replaced (`paper/notes.md`, the first `methods.md`
   and `results.md`, `HGVS cleaning.ipynb`). For each section, list the distinct ideas,
   claims and numbers each version made, and mark where each one is now: main text,
   supplement, or gone. Present the "gone" and "supplement only" lists to him and he decides
   what comes back. Known cuts to include: R1b alignment gaps, the Ensembl 818-pair
   sentence, drift concentrated in a few accessions (old R5), the version-removal ablation,
   old D6, the 1,468 submitted-string cleaning count, and the Methods detail now in
   Supplementary Methods. Also what the abstract lost to the 150-word limit on 2026-12-07
   (the uncut A1 and A2 are in `outline.md`), which may belong in the body: Shariant's
   historical data being up to 15 years old (`historical.oldest_classification_years`, cited
   nowhere now; I3 says "many years" twice), c. HGVS often being the only coordinates
   available, UTA holding less than half of the RefSeq transcript versions cdot holds, the
   public UTA server being blocked by the firewall, T2T as a first for Python HGVS
   libraries, and none of the 8.4M checked substitutions changing coordinates. Anything that comes back is given to him as a brief and written
   in his words, not restored as old text.

Both come before Pangram and the printed hand edit. If the review brings text back, that
text needs the formality pass too.

## Tooling notes

- Don't run `vibepaper wrap` on a section: it splits long lines without rejoining short
  ones, which leaves ragged one-word lines. Wrap edits by hand.

## Open questions for the author

- I3 "split out of the Australian Genomics Shariant project": settled (2026-11-30), keep it.
  VariantGrid is the software, but Shariant is the project that had the team collect the
  labs' historical data, which is what cdot came from.
- I1b ("One of the surprising things we've seen...") and the I3 search-box paragraph make
  overlapping observations. He hasn't decided whether to trim one.
- `todo.md` lists the remaining before-submission items.
