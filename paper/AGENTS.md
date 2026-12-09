# paper/AGENTS.md

Notes for AI coding agents working on the manuscript. The repo-wide rules in the top-level
`AGENTS.md` still apply. `README.md` in this directory covers the build, the fact CSVs and the
public/private fact model.

## Conventions

- **The main text is the author's own words. Do not rewrite it.** The abstract,
  Introduction, Methods, Results and Discussion were typed or dictated by the author
  sentence by sentence, and the text scores as human-written on Pangram where a light AI
  tidy of the same sentences scored 100% AI. To change a sentence: quote it from the built
  text (`paper/build/paper/*.md`, not from memory), say what is wrong with it or what it must
  say (with the numbers), and let him retype it. Do not write replacement prose. In his text
  an agent may only cut, join or reorder his words, fix a name or a typo ("hgvs" to "HGVS",
  "a untimed" to "an untimed"), fill in a `{{ fact }}` or a `[@citation]`, and insert words
  he gives. Record what he typed in `rewrite/outline.md` under the paragraph's entry. Tell
  him about factual errors and dropped facts; he wants those caught. Present a paragraph
  with where it sits (what comes before and after it) first. The supplement, the figure
  caption and the table captions other than Table 1 are AI text and can be edited directly.
- **Each Results paragraph has one central result about cdot**, and each Discussion
  paragraph one point, opening on the topic and landing on it. The Discussion interprets and
  refers back to Results instead of repeating numbers.
- Don't run `vibepaper wrap` on a section: it splits long lines without rejoining short
  ones. Wrap edits by hand.
- **Numbers are digits, including those under 10** ("3 Rust projects", "over 5 years"). The
  Bioinformatics author guidelines and OUP's manuscript preparation page give no rule
  (checked 2026-12-08), so this is the author's preference, applied the same way everywhere.
  A number that starts a sentence is a word ("Nine use ..."), which is the only place for
  the `number_word` filter (`{{ n | number_word | capitalize }}`). These also stay as
  words: "one", "the two" when it means both of a pair already named ("the two versions"),
  and ordinals ("first").
  Changing a word to a digit is mechanical, so an agent may do it in the author's text.
- **No private-corpus strings.** The cleaning rescue rates, the per-fix distribution and the
  injection weights in `scripts/inject_and_clean.py` come from the private `cdot_private`
  corpus. Only aggregate numbers are cited, as frozen constants. Synthesise any example from
  the public ones (BRCA2 `NM_000059.4`, RUNX1 `NM_001754.5`).
- **"cdot" is always lower case**, including at the start of a sentence. Never write "Cdot".
  Lint's sentence splitter does not break before a lower-case word, so a sentence that
  starts with "cdot" is read together with the one before it. If that puts a claim word
  beside an unrelated fact, accept it with an `[[ok]]` in the claims sidecar.
- **LLM classification tasks emit short class names** (eg `Truncated`, `No reference`,
  `Bad accession`), not long ALL_CAPS taxonomy keys. Do it at the source so the tables need no
  post-processing.
- **UTA coverage is measured by membership** of the exact accession.version in UTA's
  alignment dump (`ac` column of `Homo_sapiens_GRCh38_UTA_20241220.csv`). The cdot JSON
  converted from UTA (`cdot-*_uta.*.json.gz`) under-counts badly and is not a fair proxy.
- Analysis write-ups that back a fact or a PROVENANCE entry go in `notes/`.
- **Wording that depends on a fact is generated or checked**, and the checks live in the
  section's **claims sidecar** (`results.md` → `results.claims.toml`), not in the prose.
  The `.md` files hold only Markdown and `{{ fact }}` references; do not add inline
  `{% assert %}` or `{# lint-ok #}` tags. Use, in order of preference:
  - a word filter (`approx`, `within_pct`, `orders_of_magnitude`, `number_word`, ...);
  - a `[[claim]]` (`quote` + `assert`, optional `message`) for wording that rests on a
    condition. The `quote` is the wording it checks, at least three words, and must match
    exactly one sentence of the section; `…` stands for a `{{ fact }}` or any run of words.
    It covers every claim word inside its span;
  - an `[[ok]]` (`quote` + `reason`) for a true hedge, a method term or a number quoted
    from the literature (`paragraph = true` for a whole paragraph of citations);
  - a `[[check]]` (`assert` + `message`) for an invariant no sentence states.
  When you reword a sentence, lint reports each sidecar quote that no longer matches:
  re-check the claim against the facts and update the quote. `vibepaper claims show`
  prints the checks beside their sentences. A derived value a filter needs (ratio, percent
  difference) is emitted by the script that owns the fact. A judgement word ("essentially
  flat", "nearly uniform") gets one tolerance in `paper.toml` `[claims]`, used as
  `x is essentially_flat(y)` in an assert. Keep
  `vibepaper lint --config paper/paper.toml --numbers --unused` and `vibepaper check`
  clean (CI runs both), and after a re-run read `vibepaper diff` before the paper.
  `lint --unused` lists facts the paper never cites; list ones kept on purpose under
  `[lint] unused_ok`. `[limits]` in `paper.toml` holds the journal's ~5,000-word main-text
  limit; `vibepaper wordcount` prints the counts.
- **vibepaper 0.13.0** (`vibepaper==0.13.0`, pinned in the `paper` extra and in CI). To
  move to a new release, follow vibepaper's `UPGRADE_PROMPT.md`.
- **Facts are typed.** Every facts CSV is vertical (`field,value,type`). Scripts write
  them with `FACTS.write()` from `scripts/facts_io.py` (a vibepaper `FactsWriter`), which
  types each fact from its name as that module's docstring lists (`*_pct` percent, `n_*`
  count, `*_ratio` ratio, ...), so name a new fact to match. A None or NaN value is an
  error. A script that reads another's facts uses `vibepaper.facts.read_facts`. In templates use `{{ x_pct | pct(1) }}`, not `{{ x_pct | dp(1) }}%`; a value out of
  its type's range fails the load.
- **Tool and data versions behind a fact come from its provenance sidecar**
  (`empirical_results/<fact>.provenance.json`, `{{ clinvar_vcf._prov.tools.cdot }}`), not
  typed into the prose. `resolve_clinvar_pass.py` writes the versions it ran with beside
  its pass table, and a script that computes such a facts CSV from the table passes them on
  with `write_pass_provenance()` (`scripts/facts_io.py`). Lint flags a paragraph that mixes
  versions of one tool. Write any other CSV with LF line endings
  (`csv.writer(f, lineterminator="\n")`).
- **Re-measuring** is `snakemake -s paper/Snakefile remeasure` (`README.md`). A new measured
  fact gets a rule there and a line in `COMPUTED_FACTS`; a script takes its inputs and
  outputs as arguments, so the rule can name them.
- **Re-run PRs**: paste
  `vibepaper diff --config paper/paper.toml --facts-dir paper/empirical_results --against main --format md`
  into the PR description (`output/facts/` is not committed, so compare the snapshot).

## Open work

Open work on the paper (before-submission items, things to review) is in `todo.md`.
