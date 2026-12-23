# Paper rewrite: outline

Working file for rewriting the main text in your own words. This outline is the *target*
structure: paragraphs have already been split, merged and moved where the current text was
badly built (see "Structural changes" below). Write from the beats, not from the current
text.

Each entry gives:

- **Job**: what the paragraph does for the argument.
- **Opens with**: the topic. The reader should know what the paragraph is about by the end
  of sentence one or two.
- **Lands on**: the point, in the last sentence.
- **Beats**: the content in order, as notes rather than sentences.
- **Must keep**: `{{ fact }}` references and `[@citations]`. Wording a claims sidecar checks is
  marked *checked*. You can reword it, but the claim must stay true. The sidecar gets updated
  afterwards.
- **Your version**: blank until written. Your dictation is recorded as-is. The accepted text
  only has minimal corrections (dictation slips, factual fixes, facts in your own phrasing). A
  heavier "tidy" by Claude scored 100% AI on Pangram, so that isn't done.

Main text only. Supplementary and the figure caption are not included. Table captions are
listed but are optional to rewrite.

## Recurring tells to avoid

- **"X, not Y" / "X rather than Y" endings.** The current text has more than a dozen. Say what
  something is, and leave out what it isn't unless a reader would really assume the opposite.
- **Long colon and semicolon chains.** Prefer two or three plain sentences.
- **Signpost openers**: "cdot is, first,", "Comparing like with like:", "Caution is
  warranted", "The roles are converging, though.", "the real test of".
- **Saying it twice.** Each point now has one home in the outline. If you want to refer back,
  a short clause is enough.

## Structural changes from the current text

Listed so you can veto any of them.

1. **Intro.** I1 is split into "needs versioned data" (I1a) and "strings are broken" (I1b).
   I2 is split into the libraries (I2a) and UTA's limits (I2b). I3 now ends on the
   three-part approach. The coverage figure and formats move to a short new I4, which says
   what the paper provides and tests.
2. **Methods, cleaning.** The motivation paragraph (copy/paste damage list) is merged into
   the `clean_hgvs()` paragraph as one opening sentence. The damage list itself stays in
   Results R4.1, where the data shows it.
3. **Methods, clients.** The biocommons and PyHGVS paragraphs are merged into one.
4. **Methods, benchmarking.** Reordered to follow the Results: private-data note first, then
   resolution corpora, throughput, cleaning evaluation, version stability. The VV/Mutalyzer
   method joins the LOVD method. Version stability, previously tacked onto the VV paragraph,
   gets its own.
5. **R1.** The VEP gap-handling point is split out of the coverage paragraph into R1b.
6. **R2.** The one-sentence lead-in merges into R2.1. The method detail in the historical
   corpus paragraph is cut to a reference to Methods. "Cleaning rescued N on the submitted
   corpus" moves to R4, where the two corpora are contrasted. In the Shariant paragraph, the
   "no ground truth" caveat moves up so the paragraph ends on the breakdown.
7. **R3.** It now opens on "faster than UTA locally and remotely". Load time moves to the
   full-scale paragraph.
8. **R4.** The production result is split into headline (R4.1) and fix breakdown (R4.2). The
   ceiling (R4.3) follows directly. The two-corpora contrast becomes its own paragraph (R4.4).
   **The LOVD and VV/Mutalyzer numbers move from the Discussion into Results (R4.6)**. The
   Discussion keeps only what they mean.
9. **R5.** The one-sentence lead-in is merged. The very long drift paragraph is split into
   three: how often it's safe (R5.1), what kind of drift (R5.2), and where the drift is
   concentrated (R5.3).
10. **Discussion.** Reordered. It opens on what the results showed (new), then adoption as
    evidence of general use, related repair tools, how they compare, and limitations, and it
    ends on the design principle (safe cleaning automatic, heuristics opt-in) rather than on a
    caveat. The Ensembl REST and TARK asides are dropped, since TARK is already in Methods.
11. **Abstract.** Add a cleaning result.
12. **Results restructure (2026-11-26).** Results cut from 20 paragraphs to 7, one central
    result about cdot each. R1b cut. Details not about cdot move to a new Supplementary
    Results section. See "Restructure" under Results.
13. **Feedback pass (2026-12-09).** The author read the paper and dictated comments
    (`feedback.md`, now in the git history). Cuts, reorders and word swaps he asked for were applied without
    new prose, and the sentences he still has to write were in `edits_required.md` (now in the git history),
    which also lists every change made. By entry: the title is now his phrase "resolving
    as many HGVS strings as possible"; A1 "typically report"; I1a loses its last sentence
    and reads "These transcript versions"; I1b moves to after the search box paragraph of
    I3; I3 "multiple commercial systems and spreadsheets" and the "cdot appears to do many
    things" sentence is cut; I4 "per second and the number resolved"; M1 "alignment
    gaps"; M2 loses the `gap` field sentence; M6 "provided aggregate counts"; R3 loses the
    remote UTA year estimate; D1 "cdot helps recover";
    D5 is cut. His decisions from `edits_required.md` Part A: the new title stays; the UTA
    count stays RefSeq only (301,271, 7.5x); citations are at first mention only; the
    search data is called "corpus" everywhere (M6 "production search corpus", I4 "private
    search corpus"); the liftover comparison goes in D4; the adoption paragraph (D2) moves
    to the end, so the Discussion runs D1, D3, D4, D2 and closes on "for others to use.";
    Table 3 gains "% of all searches", recounted over the whole corpus.

---

# Introduction

**Flow:** what resolution needs (I1a) → the strings are broken (I1b) → the libraries and
their usual backend (I2a) → why that backend falls short (I2b) → cdot's origin and its
three-part answer (I3) → what the paper provides and tests (I4).

### I1a. Resolving HGVS needs versioned transcript data

- **Job:** Define the task the paper is about.
- **Opens with:** HGVS is the standard way to describe variants.
- **Lands on:** resolving it needs the right transcript version and its alignment to the build.
  This is the requirement that I2b says UTA fails.
- **Beats:**
  1. HGVS is the international standard (reports, databases, papers).
  2. Scale: ClinVar alone has more than N variants with HGVS.
  3. c./n. to genome needs versioned transcript data: the accession names a sequence at a
     version (`NM_000492.3`), and its alignment to a build places the exons.
- **Must keep:** `literature.clinvar_variants`; `[@DenDunnen2016]`, `[@Landrum2025]`.
- **Your version (as dictated):** HTVS is the clinical standard for describing variants.
  People often like using C and P.dot forms because they find it easier to reason about. But
  in genomics, we have to convert it to genomic coordinates. So in order to do this, you need
  to have the reference transcript to have a version. And these versions of the transcript
  are aligned to the genome by RefSeq and Ensemble, and they provide these. And then you can
  take those alignments and do the calculations to convert them to genomic coordinates.
- **Accepted (minimal corrections; Pangram 100% human):** HGVS is the clinical standard for
  describing variants [@DenDunnen2016]. People often like using c. forms because they find them
  easier to reason about. But in genomics, we have to convert them to genomic coordinates. So
  in order to do this, you need to have the reference transcript at a specific version. These
  versions of the transcript are aligned to the genome by RefSeq and Ensembl. You can take
  those alignments and do the calculations to convert them to genomic coordinates.

  *Informality pass (as dictated, 2026-11-24):* The C. form is typically preferred in clinical
  genetics because medical scientists find it easier to reason about

  In genomics, we need to convert them to genomic coordinates.

  To do this, we require the reference transcript to be at a specific version.

  The exon coordinates from the transcript genome alignments can be used to convert them to
  genomic coordinates.
- **Accepted after informality pass:** HGVS is the clinical standard for describing variants [@DenDunnen2016]. The c. form is typically preferred in clinical genetics because medical scientists find it easier to reason about. In genomics, we need to convert them to genomic coordinates. To do this, we require the reference transcript to be at a specific version. These versions of the transcript are aligned to the genome by RefSeq and Ensembl. The exon coordinates from the transcript genome alignments can be used to convert them to genomic coordinates.

- **Added 2026-12-07 (review of past versions, item 14, an example HGVS string), as typed:**
  ok chuck the well known CFTR one in there, using the latest version and standard

  Put in as a bare parenthesis after "The c. form": (`NM_000492.4:c.1521_1523del`), CFTR
  F508del on the MANE Select version, in the recommended form without the deleted bases. No
  words were added, so the text does not say it is CFTR or which part is the version.
- **Formality pass, third sentence (as typed, 2026-12-09):** "It is often necessary to
  convert this to genomic coordinates." [Swapped in as typed, for "In genomics, we need to
  convert them to genomic coordinates."]
- **Feedback pass, second and third sentences (as typed, 2026-12-10, B3):** The c. form
  (NM_000492.4(CFTR):c.1521_1523del) uses a transcript version as the reference sequence. It
  is typically the preferred form in clinical genetics as it provides context such as whether
  it is coding, intronic or in a UTR, and is genome build independent. High throughput
  sequencing is typically mapped to a genome, so conversion between c. and g. coordinates for
  a particular build is necessary. [Swapped in for "The c. form (...) is typically preferred
  in clinical genetics because medical scientists find it easier to reason about. It is often
  necessary to convert this to genomic coordinates." "High throughput" hyphenated to match
  the Discussion. An earlier draft listed "intergenic", cut because a c. position cannot say
  that.]
- **Feedback pass (as typed, 2026-12-10, B4):** I feel cut. Then insert inbetween 2
  sentences: "as the reference sequence. It is typically the preferred" to "as the reference
  sequence. A new transcript version indicates a sequence or CDS position change, so may
  affect where the exons align in the genome, or coding position calculations. The c. form
  is typically the preferred" [Done as typed. "To do this, we require the reference
  transcript to be at a specific version." is cut.]
- **Retyped after a fact check (as typed, 2026-12-10):** "as the reference sequence. A new
  transcript version indicates a sequence change, which may affect CDS position or where the
  exons align to a genome. The c. form is typically the preferred" [Swapped in. A CDS
  position change is not a reason for a new version at RefSeq or Ensembl, it follows from a
  sequence change (NLM KA-03434, Ensembl Stable IDs page).]
- **Last sentence replaced and moved up (as typed, 2026-12-10):** How about: ....version as
  the reference sequence. Transcript accessions and sequences are maintained by RefSeq and
  Ensembl, who align them to genomes and provide releases as GTF/GFF files. A new transcript
  version [Put in as the third sentence. "These transcript versions are aligned to the genome
  by RefSeq and Ensembl." is cut, so the paragraph ends on "... for a particular build is
  necessary."]

### I1b. Human-entered HGVS is often broken

- **Job:** The second problem, the strings themselves. This sets up cleaning.
- **Opens with:** HGVS written by people is often wrong.
- **Lands on:** existing tools fix only a few of those strings.
- **Beats:**
  1. Mutalyzer logs, about 26M unique descriptions over 5 years [@Lefter2021].
  2. Only ~X% correct as written, ~Y% had a syntax or semantic error.
  3. Mutalyzer could auto-correct only ~Z%.
  4. Optional, from you: where broken strings come from in practice (pasted reports, lab
     systems), or what that meant for Shariant.
- **Must keep:** `literature.mutalyzer_correct_pct`, `literature.mutalyzer_error_pct`,
  `literature.mutalyzer_autocorrect_pct`; `[@Lefter2021]`. Quoted literature (*checked*).
- **Your version (as dictated):** One of the surprising things we've seen is that HGVS
  strings are often broken in a way that suggests that humans have either just typed them out
  by hand or copy-pasted them incorrectly. Looking through the literature, we find other tools
  report the x% errors. and could fix only another certain %.
- **Accepted (minimal corrections; Pangram 100% human):** One of the surprising things we've
  seen is that HGVS strings are often broken in a way that suggests that humans have either
  just typed them out by hand or copy-pasted them incorrectly. Mutalyzer looked at 26 million
  descriptions submitted over five years and found only half were correct,
  {{ literature.mutalyzer_error_pct | pct(0) }} had errors, and it could only fix
  {{ literature.mutalyzer_autocorrect_pct | pct(0) }} [@Lefter2021].
- **Feedback pass, search box and broken strings as one paragraph (as typed, 2026-12-10,
  B7):** "Users of our systems can enter HGVS strings into a search box to find variants or
  classifications. We found these were often invalid in ways suggesting they were typed by
  hand or had been copy-pasted incorrectly. Mutalyzer, a HGVS validation web application,
  report similar results: from their 26 million descriptions submitted over 5 years, only
  half were correct, 41% had errors, and it could only fix 7%." [In, replacing the paragraphs
  "We also found people entering HGVS strings in the search box ..." and "One of the
  surprising things we've seen ...". "a HGVS" is "an HGVS", the 2 percentages are facts and
  `[@Lefter2021]` is kept. Dropped with the old text: "we tried to resolve these to what the
  users actually intended".]
- **Mutalyzer sentence retyped (as typed, 2026-12-10):** "also report errors: from their 26
  million descriptions submitted over 5 years, only half were correct, 7% had errors they
  could fix, and 41% could not be fixed" [In, for "report similar results: ... only half were
  correct, 41% had errors, and it could only fix 7%". "Similar" overstated it: 8.3% of our
  searches fail to parse. An earlier try, "41% contain errors, of which it could only fix
  7%", was not used because the 7% is not part of the 41%. Lefter 2021's abstract: "a correct
  input in ~50% of cases. In 41% of the cases either a syntactic or semantic error was
  identified and for ~7% of cases, Mutalyzer was able to automatically correct the
  description." It does not say the 41% "could not be fixed", that is read from the 3 shares
  summing to 98.7%.]
- **(as typed, 2026-12-10):** add "unique" to my sentence. I feel "what the user intended"
  is implied whenever you fix something. ["26 million unique descriptions". Nothing about
  intent is added to the Introduction.]

### I2a. The Python HGVS libraries and their data backends

- **Job:** Introduce the libraries and the idea of a swappable data backend.
- **Opens with:** two dominant Python HGVS libraries.
- **Lands on:** the standard backend for biocommons/hgvs is UTA, a PostgreSQL database.
- **Beats:**
  1. biocommons/hgvs [@Wang2018] and PyHGVS.
  2. biocommons/hgvs reads transcript data through a pluggable provider interface. Other tools
     (hgvs-weaver [@HgvsWeaver]) implement it too, so one backend serves several clients.
     PyHGVS uses its own structures.
  3. The standard backend is UTA [@Hart2020], which stores alignments in PostgreSQL.
- **Must keep:** `[@Wang2018]`, `[@HgvsWeaver]`, `[@Hart2020]`.
- **Your version (as dictated):** The two main Python HGVS libraries are Biocommons HGVS and
  PyHGVS. Biocommons gets its transcript genome data from the data provider interface, which
  has become a bit of a standard, having been adopted by a number of other tools. PyHVS
  provides its own simple data structures.

  The default and only implementation of the Biocommons HTTPS data provider library is UTA,
  the Universal Transcript Archive. And this works by performing its own transcript to genome
  alignments and storing it in a Postgres database.

  *Informality pass (as dictated, 2026-11-24):* Biocommons abstracts transcript data retrieval
  inside the data provider interface, which has become a standard being adopted by a number of
  other tools, including Variant Validator and MaveDB.
- **Feedback pass, first sentence (as typed, 2026-12-10, B5):** "The 2 most popular Python
  HGVS libraries are biocommons HGVS and PyHGVS. Biocommons is actively maintained while
  PyHGVS was last updated over 6 years ago...." or "The 2 most popular Python HGVS libraries
  are biocommons HGVS (actively maintained) and PyHGVS (last updated over 6 years ago)" [The
  second is in, with `[@PyHGVS]` added at this first mention. The first would have put 2
  sentences starting "Biocommons" next to each other. Checked 2026-12-10: the last commit to
  `counsyl/hgvs` is 2020-03-19, to `biocommons/hgvs` 2026-12-09; GitHub stars 176 and 295.
  A survey the same day backs "most popular": they are first and second by GitHub stars
  (TransVar is next with 127) and by PyPI downloads last month among packages that parse and
  map HGVS (`hgvs` 103,151, `pyhgvs` 5,638, `hgvs-weaver` 4,234).]
- **(as typed, 2026-12-10):** Say "last updated in 2020". [Swapped in for "last updated over
  6 years ago".]

### I2b. UTA's limits: access and coverage

- **Job:** The gap cdot fills.
- **Opens with:** UTA has two problems, access and coverage.
- **Lands on:** no Ensembl at all.
- **Beats:**
  1. Access: install PostgreSQL locally, or connect remotely over the PostgreSQL protocol.
     Hospital and corporate networks often block that, and it's slow (~1 transcript/s at best,
     N HGVS/s in our measurement, Table 1).
  2. Coverage: ~N versioned alignments in the 2021 release, RefSeq only, limited history.
  3. Ensembl is absent entirely, though it's widely used in research and the main source in
     Europe.
- **Must keep:** `benchmark.uta_remote_tps`, `literature.uta_count`; `[@Hart2020]`.
  *Checked:* "about one transcript per second at best"; "RefSeq only ... absent entirely".
- **Your version (as dictated):** This is a great resource, but has a number of drawbacks.
  Firstly, doing its own alignment means that it's quite an effort to do this, and for
  instance, Ensemble is not supported. The other drawback of a Postgres SQL database is that
  either if you set it up locally, it requires quite a bit of configuration work, or you
  connect over the internet, many workplaces or clinical hospitals basically only allow HTTPS
  out and block postgres conneections
- **Accepted (your words, cut and joined only; Pangram 100% human):**

  The two main Python HGVS libraries are biocommons HGVS [@Wang2018] and PyHGVS. Biocommons
  gets its transcript genome data from the data provider interface, which has become a bit of
  a standard, having been adopted by a number of other tools, including VariantValidator
  [@Freeman2018] and MaveDB [@Rubin2025]. We found
  {{ adoption.n_interface_implementers | number_word }} by searching public GitHub
  repositories, so this is a lower bound. PyHGVS provides its own simple data structures.

  The default implementation of the biocommons HGVS data provider is UTA, the Universal
  Transcript Archive [@Hart2020]. This works by performing its own transcript to genome
  alignments and storing them in a Postgres database.

  This is a great resource, but has a number of drawbacks. Firstly, doing its own alignment
  means that it's a large amount of effort to add new transcripts, and for instance, Ensembl
  is not supported. The total number of transcript alignments is
  {{ coverage.uta_count | commas }}, RefSeq only, and it provides a limited amount of
  historical support. The other drawback of a PostgreSQL database is that if you set it up
  locally, it requires quite a bit of configuration work. Many workplaces, clinical labs and
  hospitals firewall off all connections other than HTTPS, which means that they are unable
  to connect to the public Postgres instance.
  The protocol for communication with UTA requires several round trips to perform the
  conversion, which means the performance is {{ benchmark.uta_remote_tps | dp(2) }} HGVS/s
  (Table 1).

  *Informality pass (as dictated, 2026-11-24):* UTA's popularity demonstrates it is an excellent
  resource, though the Postgres implementation has a number of drawbacks.

  Performing their own alignments means that the process is lengthy and complex, and  Ensemble
  is not supported, and many historical refseq transcripts are missing.

  *Mechanical fixes he approved:* deleted "Postgres" from "the Postgres implementation",
  "their" → "its", dropped the first "and" before "Ensembl", and cut "RefSeq only, and it
  provides a limited amount of historical support" from the UTA count sentence (repeated).

  *Informality pass (as dictated):* A drawback of Postgres database is that setting up a local
  instance requires systems administration capability.

  *Changed 2026-12-07 (review of past versions, item 3, why Ensembl matters), as typed:*
  "Ensembl (widely used in Europe) is not supported"

  No citation: it is his statement. The 44% RefSeq/Ensembl loss-of-function agreement
  [@McCarthy2014] was offered and not used.

  *Informality pass, I3 (as dictated):* These often went back many years.

   One of the most critical problems in Sharint was how to resolve historical Hgvs that were
  often many years old.

  *Changed 2026-12-07 (review of past versions, item 13, the 15 years), as typed:* "These
  often went back many years" -> "These records were up to 15 years old"

  The 15 is `{{ historical.oldest_classification_years }}`. Of item 13's other three points
  (c. HGVS often the only coordinates, UTA under half of RefSeq versions, the public UTA server
  blocked by our firewall) none was asked for.

  *Changed 2026-12-07, second round (item 13b, c. HGVS often the only coordinates), as
  typed:* These records were up to 15 years old, and frequently c. HGVS was the only form
  available. Thus, resolving historical HGVS was one of the most critical problems in Shariant

  Replaces both the 15 years sentence and "One of the most critical problems in Shariant was
  how to resolve historical HGVS that were often many years old." Full stop added. "many
  years" is now gone from I3.

  *Informality pass, I3 search box and three problems (as dictated):* People were searching
  using HTVSs with many subtle and different problems, and we tried to resolve these to what
  the users actually intended.

  We had to solve a number of problems. Cleaning invalid HTTPSs, collecting as many historical
  transcript versions as possible, and conversion between different genome builds.

  As not all transcript versions were available in all builds, we attempted to find the nearest
  transcript version available for that build that had the same exonic structure and was safe
  to substitute. Brackets opt-in and flagged.

  *Cut:* "There were often no official releases of a transcript version against a particular
  genome build." (now said by "As not all transcript versions were available in all builds").

  *Informality pass, I4 (as dictated):* Almost all languages have JSON libraries that have been
  highly optimized.

  JSON is also the standard protocol for transferring data across the internet via a REST
  server, which means it was easy to provide a web server which can be accessed through most
  workplace Firewalls.

  We provide our cleaning library, which fixes many common mistakes and returns a record of
  what fixes were made.

  *Approved fix:* "standard protocol" → "standard format" (JSON is a format; HTTP is the protocol).

  *Informality pass, I4 last paragraph (as dictated):* We validate and benchmark CDOT by
  comparing it against UTA on ClinVar VCV XML, which records the original transcript version
  that was submitted by the lab at the time, giving a historical test record.

- **Feedback pass, UTA and Ensembl (as typed, 2026-12-10, B6):** Ensembl transcripts (widely
  used in Europe) are un-versioned, so cannot be safely used for HGVS resolution. The total
  number of transcript alignments usable for HGVS resolution is 391,352 [In, with
  "un-versioned" as "unversioned" and the number as `coverage.uta_count`. His existing words
  were cut and joined around it: "Performing its own alignments means that the process is
  lengthy and complex, and many historical RefSeq transcripts are missing." keeps its place
  before the 2 new sentences, without "Ensembl (widely used in Europe) is not supported". The
  claim check now quotes "are unversioned, so cannot be safely used for HGVS resolution".]
- **(as typed, 2026-12-10):** "Ensembl transcripts (widely used in Europe) are stored in UTA
  without versions... " [Swapped in for "are unversioned", which could be read as a statement
  about Ensembl itself. The claim check quotes the new wording.]

### I3. Shariant, and cdot's three-part approach

- **Job:** Why cdot exists and how it attacks the problem.
- **Opens with:** cdot was built for Shariant.
- **Lands on:** the three parts: coverage, cleaning, safe substitution.
- **Beats:**
  1. Shariant [@Tudini2022]: a national platform pooling lab classifications.
  2. Classifications build up over years, each against whatever transcript version the lab
     used.
  3. To resolve as many as possible, cdot does three things: broad versioned coverage (the
     cited version is there), string cleaning (a malformed string still parses), and opt-in,
     coordinate-safe version substitution (for when the version really is gone).
- **Must keep:** `[@Tudini2022]`.
- **Your version (as dictated):** CDOT was split out of the Australian Genomic Shariant
  project. The goal of Shariant is to collect HGV, or to collect variant classifications from
  the different labs across Australia. We found the most common form that these variants were
  stored in was HGVS, but they came from dozens of different systems. So there were multiple
  commercial systems, custom built software solutions, and also spreadsheets. And these often
  went back many, many years. So one of the great problems in Shariant was how to resolve all
  of these HGVSs including transcript versions that are many years old.

  We also found that one of the most common features in the web interface was people entering
  HGVSs in the search box, looking for existing classifications against this. And we found
  that people were using all kinds of invalid HGVSs, and we basically tried to do all we can to
  resolve these to what the people want, the people actually intended.

  there are a number of problems that we had to solve. So there was the cleaning. There was
  also the just collecting as many historical transcript versions as we could. And the other
  problem was a lot of, well, some labs were on GRCH 38 and some on 37, and we had to convert
  between them. And there were often no official releases of a transcript version against a
  particular genome build. So what we did then was try and find the nearest version,
  transcript version available for that build that still had the same exonic structure and
  thus was safe to substitute.
- **Accepted (your words, cut and joined only; Pangram 100% human):**

  cdot was split out of the Australian Genomics Shariant project [@Tudini2022]. The goal of
  Shariant is to collect variant classifications from the different labs across Australia. We
  found the most common form that these variants were stored in was HGVS, but they came from
  dozens of different systems. There were multiple commercial systems, custom built software
  solutions, and also spreadsheets. These often went back many, many years. So one of the
  great problems in Shariant was how to resolve all of these HGVSs including transcript
  versions that are many years old.

  We also found people entering HGVSs in the search box, looking for existing
  classifications. People were using all kinds of invalid HGVSs, and we tried to resolve these
  to what the people actually intended.

  We had to solve a number of problems. There was the cleaning. There was also
  collecting as many historical transcript versions as we could. And the other problem was
  some labs were on GRCh38 and some on GRCh37, and we had to convert between them. There were
  often no official releases of a transcript version against a particular genome build. So
  what we did then was try and find the nearest transcript version available for that build
  that still had the same exonic structure and thus was safe to substitute (opt-in and
  flagged).
- **Added 2026-12-02 (the central goal, typed by him):** "cdot provides a number of additional
  functions and resources to existing HGVS libaries... appears to do many things but they are
  all in service of the central goal of correctly resolving as many HGVS strings as possible."
  Accepted, cut only, as the first sentence of the "We had to solve a number of problems"
  paragraph: "cdot appears to do many things but they are all in service of the central goal
  of correctly resolving as many HGVS strings as possible."
- **Added 2026-12-02 (the two ways strings fail, typed by him while thinking about D1):**
  "Valid HGVS strings can fail to resolve (lack of data or tool support) and many real world
  strings are invalid. We aim to fix both". Accepted after the goal sentence, with "or tool
  support" cut (he agreed): valid HGVS that biocommons can't parse, repeats and alleles, is a
  D4 limitation, and a trailing count such as "dup5" is invalid and is a cleaning fix.
- **2026-12-02:** he approved changing every "HGVSs" in `introduction.md` to "HGVS strings".
  The dictations and accepted text above are left as recorded.
- **Formality pass, problems sentence (as typed, 2026-12-09):** We had to solve a number of
  problems including cleaning invalid HGVS strings, collecting as many historical transcript
  versions as possible, and converting between different genome builds. [Swapped in as
  typed.]


### I4. What cdot provides and what the paper tests

- **Job:** The concrete product and a preview of the evaluation.
- **Opens with:** cdot builds JSON from every RefSeq and Ensembl release.
- **Lands on:** what the paper evaluates (on ClinVar against UTA: coverage, accuracy on
  historical strings, speed, cleaning, substitution safety).
- **Beats:**
  1. Compact JSON from all RefSeq GFF3 and Ensembl GTF releases: N alignments across GRCh37,
     GRCh38, T2T-CHM13v2.0 [@Nurk2022].
  2. Loads locally in seconds, also served by REST (cdotlib.org).
  3. New: one sentence on what the paper measures.
- **Must keep:** `coverage.total_count`; `[@Nurk2022]`. *Checked:* "from all available RefSeq
  GFF3".
- **Your version (as dictated):** So what CDOT does is it goes and reads the official GFF or
  GTF releases from RefSeq and Ensemble, and then converts them into a JSON format that allows
  us to basically collect all of the 1.9 million version transcript alignments across 37, 38,
  and T2T genome builds. We conver that into JSON a widely supported data format. Almost all
  languages have libraries that have been highly optimized so that you can load it very
  rapidly. The same data can also be transferred across the internet via a REST server, which
  means that workplaces with web access can retrieve them without local copies.

  We provide our cleaning library, which goes and fixes a lot of common mistakes, giving a
  record of what substitutions were made.

  We validate and benchmark this by comparing C. and versus UTA on the historical ClinVar
  submissions, the VCV XML, which records the original transcript version that was submitted
  at the time, giving a historical test record. We also benchmark, we also use our private
  search history of invalid HGVSs and compare our fix rate versus other HGVS fix tools,
  including X, whatever they are.
- **Accepted (your words, cut and joined only):**

  cdot reads the official GFF or GTF releases from RefSeq and Ensembl, and then converts them
  into a widely supported JSON format that allows us to collect all of the
  {{ coverage.total_count | commas }} versioned transcript alignments across GRCh37, GRCh38,
  and T2T genome builds [@Nurk2022]. Almost all languages have libraries that have been highly
  optimized so that you can load it very rapidly. The same data can also be transferred across
  the internet via a REST server, which means that workplaces with web access can retrieve them
  without local copies. We provide our cleaning library, which fixes a lot of common mistakes,
  giving a record of what fixes were made.

  We validate and benchmark this by comparing cdot versus UTA on the historical ClinVar
  submissions, the VCV XML, which records the original transcript version that was submitted
  at the time, giving a historical test record. We measure performance in HGVS resolved per
  second, as well as the number resolved. To test the HGVS cleaning and fixes, we take public
  ClinVar data and then synthetically modify it to match the problems we found in the invalid
  HGVSs from our own private search data, and we compare our fixes to other tools, including
  LOVD, VariantValidator and Mutalyzer.
- **Feedback pass, REST sentence (as typed, 2026-12-10):** JSON is also the standard format
  for transferring data across the internet via a REST server, which we provide at
  cdotlib.org, allowing access through most workplace firewalls which typically permit web
  traffic. ["typically" added.]
- **(as typed, 2026-12-10):** Or better? JSON is also the standard format for transferring
  data across the internet via a REST server, which we provide at cdotlib.org. This allows
  access through most workplace firewalls which typically permit web traffic. [In: the
  sentence is split in 2, one "which" clause in each. A comma was added after "firewalls" on
  his yes.]

---
- **Added 2026-12-02 (cdot extends the existing libraries):** joined from three versions he
  wrote. Feedback note of 2026-06-18: "cdot does not do HGVS resolution, but instead extends
  existing tools and fits into the existing ecosystem". Typed 2026-12-02: "cdot provides a
  number of additional functions and resources to existing HGVS libaries" and "cdot does not
  perform its own hgvs resolution, rather it works with existing tools, as a cleaning
  pre-processor, or providing transcript resources". Accepted as the first sentence of the
  paragraph, with "by" added and the list reordered at his request (transcripts first,
  cleaning last): "cdot does not perform its own HGVS resolution, but instead extends
  existing libraries, by providing transcript resources or as a cleaning pre-processor."
- **Formality pass, JSON and REST sentence (as typed, 2026-12-09):** JSON is also the standard
  format for transferring data across the internet via a REST server, making it possible to
  access through most workplace firewalls which allow web traffic. [Swapped in as typed.]
  Told the sentence no longer said cdot provides a REST server, he retyped it the same day:
  JSON is also the standard format for transferring data across the internet via a REST
  server, which we provide at cdotlib.org, making it possible to access through most
  workplace firewalls which allow web traffic. [Swapped in as typed.]
  Retyped again the same day for "making it possible to access": JSON is also the standard
  format for transferring data across the internet via a REST server, which we provide at
  cdotlib.org, allowing access through most workplace firewalls which permit web traffic.
  [Swapped in as typed.]


# Methods

**Status: the move below has been applied to the files.** `methods.md` holds cut-down old
text as placeholders for these six paragraphs, and the full old Methods is in
`supplementary.md` ("... (detail)" subsections).

**First pass: most of Methods moves to Supplementary Methods.** The current Methods is about
1,500 words. The plan below keeps six short paragraphs in the main text (about 500 words) and
moves the detail to the supplement, saving about 1,000 words. That roughly cancels the
overrun. The moved text stays as it is for now. It's supplementary, so it can be lightly
edited later rather than rewritten.

**Flow:** where the data comes from and how it is built (M1) → the file format (M2) →
cleaning (M3) → version substitution (M4) → how clients reach the data (M5) → how the
results were measured (M6).

## Moving to Supplementary Methods

| Current text | Goes to |
|---|---|
| Per-source release counts, RS_2025_08 / RS_2024_08 detail, why GTF not GFF3 | Tables S1/S2 notes (new "Data sources" subsection) |
| Pipeline steps (HTSeq, bioutils, CDS from codons, gene metadata) | new "Data generation pipeline" subsection |
| JSON per-build fields, gap-to-CIGAR conversion, unaligned bases between exons, canonical tags | Table S3 (already the schema) |
| `HGVSFix` fields, unfixable cases, the accession-prefix repair in full | Table S7 (already the operation catalogue) |
| Substitution strategies, the three safety conditions in full | "Version-substitution safety gate detail" (exists) |
| Per-provider detail (lazy interval trees, `prefetch()`, TARK), code example, `FastaSeqFetcher` RefSeq caveat, `ChainedSeqFetcher`, PyHGVS | new "Data providers and clients" subsection (the RefSeq caveat subsection exists) |
| `resolve_gene_hgvs()` / MANE selection | same new "Data providers and clients" subsection |
| Script names, ClinVar pair construction, submitted-corpus build | "Submitted-string corpus construction" (exists) |
| LOVD and VariantValidator/Mutalyzer scoring rules, service dates | "LOVD head-to-head scoring detail" (exists, widened) |
| Throughput protocol (N passes, IQR, shared SeqRepo, remote UTA subset) | "Throughput measurement detail" (exists) |
| Version-stability sample and positional bins | "Version-substitution safety gate detail" (exists) |

Facts and claims checks travel with their text (`sources.*`, `benchmark.n_*`,
`lovd_comparison.lovd_version`, `vv_mutalyzer_comparison.service_date`,
`version_stability.sample_n`, and the `methods.claims.toml` quotes).

### M1. Data sources and generation

- **Job:** Where the data comes from and how it becomes one file.
- **Opens with:** cdot merges every historical RefSeq GFF3 and Ensembl GTF release, plus UTA,
  per genome build (Figure 1A).
- **Lands on:** newest wins, which also backfills fields missing from early files.
- **Beats:**
  1. RefSeq GFF3 [@OLeary2016] and Ensembl GTF [@Martin2023], every archived release, for
     GRCh37, GRCh38 and T2T (Tables S1, S2).
  2. UTA alignments fill gaps from before the oldest releases, and official annotation
     overrides them.
  3. Merged oldest to newest, newer wins. This also backfills fields that early files lack.
  4. A Snakemake pipeline does the parsing and writes gzipped JSON (Supplementary Methods).
- **Must keep:** `[@OLeary2016]`, `[@Martin2023]`. (The `sources.*` counts move to the
  supplement.)
- **Your version (as dictated):** CDOT data collection works via a snake make pipeline that
  downloading all of the official RefSeq GFF3 and Ensemble GTF releases for 37, 38, and T2T.
  We also use download UTA, which, as it computes its own alignments, has a few accessions
  that were never in any of the official releases.

  We convert these the the JSON format

  We then also provide a release which takes all of the historical releases for such as
  RefSeq for 38 and merges them chronologically, with older data being replaced by new, which
  sometimes contains new information such as cigar strings for alignment gaps.

  *Corrections (as dictated):* The historical versions are loaded with UTA first and then
  chronologically. So the official releases will override any custom UTA, and older versions
  will be overwritten by newer ones which contain new information such as gaps. Say any
  custom alignments performed by UTA.

  *Corrections after acceptance (as dictated):* We also provide a cdot release which includes all of the historical releases RefSeq or Ensemble have made for a particular genome build.
- **Accepted (your words, cut and joined only):**

  cdot data collection works via a Snakemake pipeline downloading all of the official RefSeq
  GFF3 [@OLeary2016] and Ensembl GTF [@Martin2023] releases for GRCh37, GRCh38, and T2T
  (Figure 1A; Supplementary Tables S1 and S2). We also download UTA, which, as it computes its
  own alignments, has a few accessions that were never in any of the official releases. We
  also provide a cdot release which includes all of the historical releases RefSeq or Ensembl
  have made for a particular genome build. The historical versions are loaded with UTA first
  and then chronologically, so the official releases will override any custom alignments
  performed by UTA, and older versions will be overwritten by newer ones which contain new
  information such as gaps.


- **Added 2026-12-03** (typed, appended to the end of M1 in `methods.md` as given): Updating a
  data release involves adding a new GTF/GFF to a YAML file then triggering a workflow on
  GitHub.
- **Feedback pass, what overwrites what (as typed, 2026-12-10, B8):** The historical versions
  are loaded with UTA first and then chronologically, so the official releases will override
  any custom alignments performed by UTA, and older data for a transcript version will be
  overwritten by a newer copy, which contain new information such as alignment gaps. [In,
  with "contain" as "contains" to agree with "a newer copy". The exception (#303, a
  chromosome alignment from an earlier release stays the primary one when the later release
  has the transcript only on a patch or alt scaffold) went into Supplementary Methods.]
- **(as typed, 2026-12-10):** the same sentence ending "... by a newer copy, which contain
  corrections or new information such as alignment gaps." ["corrections or" added, "contain"
  again as "contains".]
- **(as typed, 2026-12-10):** "We also provide a cdot download which" ... "The cdot JSON
  files for a release are loaded" [Both in. "a cdot release" is "a cdot download", so
  "release" is no longer used for the merged file, and "The historical versions are loaded" is
  "The cdot JSON files for a release are loaded": the pipeline converts each annotation
  release to its own cdot JSON, and `merge_historical` loads those.]
- **(as typed, 2026-12-10):** How about "The individual cdot files are loaded with UTA first
  and then chronologically" [In, for "The cdot JSON files for a release are loaded", which
  could be read as the files of one cdot data release.]

### M2. JSON format

- **Job:** What a file holds.
- **Opens with:** each transcript entry holds its metadata plus its alignment on each build.
- **Lands on:** `schema_version`, so clients can reject incompatible files (full schema in
  Table S3).
- **Beats:**
  1. One entry per transcript version, with a `genome_builds` dict, so one entry carries all
     builds. A single-build file can stand in for a GTF/GFF.
  2. Per-exon alignment gaps (transcript vs genome indels), applied during conversion.
  3. Canonical tags (MANE, RefSeq Select, Ensembl canonical).
  4. `schema_version`.
- **Must keep:** nothing fact-bound. (I4 already says why JSON, so don't repeat it.)
- **Your version (as dictated):** The JSON format has one entry per transcript version with
  build specific alignment data in a genome_builds dictionary kedyed by build. This gives the
  same structure for a JSON result, whether there is information to align it to 1, or multiple
  builds.

  The Exxon data contains a gap field that records the indels between found during alignment,
  and can be applied for covering gaps during conversion. We can tag transcripts marking them
  as MANE select and other information

  We include a top-level schema version, which can be used to check what information it
  contains and whether it can be parsed by older clients.

  *Corrections (as dictated):* Covering was used to describe handling. And for the, I guess,
  we copy tags from the original GFF, such as main plus clinical, ref select, and sonical
  canonical.

  For the JSON, I was describing the layout of the JSON data is the same whether genome builds
  contain one or multiple genome builds, which means loadder we can handle it the same from
  various sources

  *Corrections (as dictated):* add in main select and GFF or GTF.

  *Corrections after acceptance (as dictated):* For M2, I think we can just say that it's consistent and then cut everything else.
- **Accepted (your words, cut and joined only):**

  The JSON format has one entry per transcript version with build-specific alignment data in a
  `genome_builds` dictionary keyed by build. The layout of the JSON data is the same whether
  `genome_builds` contains one or multiple genome builds. The exon data contains a `gap` field
  that records the indels found during alignment, and can be applied for handling gaps during
  conversion. We copy tags from the original GFF or GTF, such as MANE Select, MANE Plus
  Clinical, RefSeq Select, and Ensembl canonical. We include a top-level `schema_version`,
  which can be used to check what information it contains and whether it can be parsed by
  older clients (Supplementary Table S3).


### M3. String cleaning

- **Job:** The cleaning API: `fix_hgvs()` (the recommended entry point) and `clean_hgvs()`
  (the pure string function inside it, for callers who want only that).
- **Opens with:** `fix_hgvs()` is the one call we recommend: HGVS string in, repaired string
  plus a record of each fix out.
- **Lands on:** `clean_hgvs()` is available on its own as a pure function, for callers who want
  string repair with no data.
- **Beats:**
  1. `fix_hgvs()` always cleans the string first (a fixed order of small steps, Table S7).
  2. With a data provider it also: restores a dropped accession prefix (only when exactly one
     candidate exists in the loaded data) and, given a genome build, resolves a gene symbol to
     its MANE transcript [@Morales2022; @Wright2023].
  3. Each fix is recorded (`HGVSFix`), so a caller can audit what changed. It never raises an
     error by default, and it flags what it cannot fix.
  4. The string step is exposed as `clean_hgvs()`: needs no genome, sequence, parser or data
     provider, so it runs anywhere, before any library.
- **Must keep:** `[@Morales2022; @Wright2023]` (moved here from M5, since gene resolution is
  part of `fix_hgvs()`).
- **Your version (as dictated):** For cleaning HTTPS strings, we provide a method fixHTTPS. So
  you pass in an HTTPS string and get back the repaired string plus a list of the fixes
  applied. Some examples include whitespace quoting, double dots, the uppercase, lowercase,
  and or the swapped gene and transcript examples. If you pass a data provider to fix HTTPS, it
  can also look up, fix some transcript errors, such as a dropped accession prefix. It only
  does this when exactly one candidate is possible, and give the example you gave. If you also
  pass a genome build, it resolves a gene-only string, such as BRCA2 C68del, by looking up the
  main transcript. And so every change is recorded as an HTTPS fix enumeration, which has
  severity, code, and before after, so a caller can audit what was changed or present them to
  the user. What it can't fix is flagged as an error level fix. By default, it returns errors
  instead of raising them, but you can pass a flag to throw an exception. Internally, we also
  have another function called clean HTTPS, which is called by fix HTTPS, but it is a pure
  string conversion function and doesn't load any data

  *Corrections (as dictated):* For the examples, just sub in the examples that we used
  previously, because there's no way to tell the difference between just including examples,
  AI and humans. Yeah, change method fix HVS to function. And yeah, feel free to trim it down
  if there's some superfluous words there.
- **Accepted (your words, cut and joined only):**

  For cleaning HGVS strings, we provide a function `fix_hgvs()`. You pass in an HGVS string
  and get back the repaired string plus a list of the fixes applied. Some examples include
  whitespace, quoting, double dots (`NM_000059..4`), uppercase, lowercase (`c.123delg`), and
  the swapped gene and transcript (`BRCA2(NM_000059.4)` → `NM_000059.4(BRCA2)`)
  (Supplementary Table S7). If you pass a data provider to `fix_hgvs()`, it can also fix some
  transcript errors, such as a dropped accession prefix (`000059.4:c.68del` →
  `NM_000059.4:c.68del`). It only does this when exactly one candidate is possible. If you
  also pass a genome build, it resolves a gene-only string, such as `BRCA2:c.68_69del`, by
  looking up the MANE transcript [@Morales2022; @Wright2023]. Every change is recorded as an
  `HGVSFix`, which has severity, code, and before/after, so a caller can audit what was
  changed or present them to the user. What it can't fix is flagged as an error-level fix. We
  also have `clean_hgvs()`, which is called by `fix_hgvs()`, but it is a pure string
  conversion function and doesn't load any data.

  *Informality pass, M3 (as dictated):* You call the function with an HGVS string and it returns
  the repaired string plus a list of fixes applied.

  For the last one, change if you Pass to passing a [applied to both "If you pass" and "If you
  also pass"]

  Change you Call the function to calling the function. [Cut "and it" to make it grammatical;
  cut ", it" from both "Passing a ..., it" sentences to fix the dangling modifier.]

  What cannot be fixed is flagged as an error

  The pure string conversion function is exposed as clean HTTPS, which doesn't load any data.
  It is called by fixHTTPS. ["doesn't" → "does not"]

  When the requested transcript version is not available, fix HTTPS can substitute another
  version.

  The function accepts a parameter version fallback, where the caller sets the resolution
  strategy, such as trying higher versions then lower, closest or the latest.

  It is returned as an HGVS fix, so the user has visibility on what operations were performed.

  Checks are made to ensure the substituted transcript version has an identical CDS structure,
  the CDs length plus the length of coding exons.

  All string modifications return an accompanying HGVS fix, so the user has visibility on what
  operations were performed.

  [Cut from M4 at his request, as it repeats M3's "Every change is recorded as an `HGVSFix`".]
  [Then, at his request, M3's sentence was replaced by joining the two: his newer wording plus
  M3's "which has severity, code, and before/after".]
- **Feedback pass, data provider and gene strings (as typed, 2026-12-10, B9):** Passing a
  data provider to fix_hgvs() provides transcripts and can fix additional errors, such as a
  dropped accession prefix (000059.4:c.68del → NM_000059.4:c.68del). It only does this when
  exactly one candidate is possible. Another conversion that requires transcripts is
  converting a gene HGVS string, such as BRCA2:c.68_69del, to a transcript versions, by
  substituting the MANE transcript. [In, with "a transcript versions" as "a transcript
  version". The text no longer says a gene string also needs a genome build.]

### M4. Version substitution

- **Job:** The opt-in helper and its safety check.
- **Opens with:** when the cited version is missing, `get_best_transcript_version()` offers the
  nearest available version, opt-in and reported.
- **Lands on:** it is only offered as safe when the coding structure matches (validated in
  R5).
- **Beats:**
  1. Opt-in, returned as an `HGVSFix`. The caller decides.
  2. Safety check: a version's intrinsic CDS structure (CDS length and coding-exon lengths in
     transcript coordinates) is the same on every build, so two versions can be compared even
     where one was never aligned to that build.
  3. Safe only if the structures match (plus gap and UTR conditions, Supplementary Methods).
- **Must keep:** nothing fact-bound.
- **Your version (as dictated):** When the requested transcript version isn't available, Fix
  HTTPS can substitute in another version. This is off by default because it can be wrong. You
  can pass in a strategy, version fallback, which you can set to either try higher versions
  than lower, closest, or the latest. It's reported back as an HTTPS fix, so the user can see
  what happened. We have a check that each version has, transcript version has a CDS
  structure. The CDF length plus the length of coding exons. This is the same on every genome
  build, so the two versions can be compared even when one of them is not aligned or not
  available for the genome build you request. For instance, if you can read the old version
  structure from 37 and compare it to the current version in 38. It's safe to swap only if the
  structures match. There are two extra conditions which are gone into in the supplementary
  methods. The alignment gaps must also match, and for a variant in the UTR length must match
  as well.

  *Corrections (as dictated):* We have a check that each transcript version has an identical
  CDS structure

  For a UTR variant, the UTR lengths must be the same.

  If the version substitution doesn't match, by default we don't just leave the string
  unchanged and it returns an error HTTPS fix. You can override this to make it only a
  warning.

  You can override this to change the string and return a warning that the coordinates may
  have moves

  *Edits after acceptance (author: "Feel free to chop words when you think it makes sense"):* cut "either", the GRCh37/GRCh38 example sentence, and the "two extra conditions" sentence (Supplementary Methods reference moved onto the next sentence).

  *Informality pass, M4 (as dictated, 2026-11-26):* for the requested genome build [replaces
  "for the genome build you request"]

  The string is left unchanged if the version substitution is unsafe, and a HGVSFix error is
  returned

  It is possible to override this to return a changed string and a warning that the
  coordinates may have moved. Feel free to cut repetition if you think it is unecessary

  [Cut, at his go-ahead: "It's safe to swap only if the structures match." (repeats the CDS
  structure check sentence).]
- **Accepted (your words, cut and joined only):**

  When the requested transcript version isn't available, `fix_hgvs()` can substitute in
  another version. This is off by default because it can be wrong. You can pass in a strategy,
  `version_fallback`, which you can set to try higher versions then lower, closest, or the
  latest. It's reported back as an `HGVSFix`, so the user can see what happened. We have a
  check that each transcript version has an identical CDS structure: the CDS length plus the
  length of coding exons. This is the same on every genome build, so the two versions can be
  compared even when one of them is not aligned or not available for the genome build you
  request. It's safe to swap only if the structures match. The alignment gaps must also match,
  and for a UTR variant, the UTR lengths must be the same (Supplementary Methods). If the
  version substitution doesn't match, by default we just leave the string unchanged and it
  returns an error `HGVSFix`. You can override this to change the string and return a warning
  that the coordinates may have moved.
- **Added 2026-12-07 (review of past versions, item 4, substitution is a client feature), as
  typed:** fix_hgvs() offers the novel ability to substitute another version (replacing "can
  substitute another version" in the first sentence). Claude flagged that "novel" is wider
  than what is known: biocommons HGVS has no version substitution with any data provider, but
  other tools were not checked.
- **Feedback pass, what the check is (as typed, 2026-12-10, B10):** Checks are made to ensure
  the substituted transcript version has an identical CDS structure, alignment gaps, UTR
  lengths (UTR variants) and contig if on the same genome build. [In, for "Checks are made to
  ensure the substituted transcript version has an identical CDS structure: the CDS length
  plus the length of coding exons." Cut as now said twice: "The alignment gaps must also
  match, and for a UTR variant, the UTR lengths must be the same", with its "(Supplementary
  Methods)" moved to the end of the new sentence. Open: "This is the same on every genome
  build" now follows a list, and only the CDS structure is the same on every build.]
- **(as typed, 2026-12-10):** "and contig/position on the same genome build" and "The CDS
  structure is the same on every build" [Both in: "contig if on the same genome build" is
  "contig/position on the same genome build", and "This is the same on every genome build"
  is "The CDS structure is the same on every build".]
- **Novelty claim (as typed, 2026-12-10):** fix_hgvs() offers the ability to substitute
  another version. This can be dangerous, and we believe we are the first to investigate the
  safety of this and propose checks to reduce the risk of doing so [In, for "offers the novel
  ability to substitute another version". A search the same day found substitution without a
  check in TransVar, PyHGVS, ferro-hgvs before 0.7.0, Ensembl VEP and Shariant, and no tool
  that compares the versions first (see `todo.md`). ferro-hgvs measured the danger in its
  issue #714, opened 2026-06-15; cdot's check was first committed 2026-06-18.]
- **(as typed, 2026-12-10):** first to quantify the safety of this at scale, and propose
  checks [In, for "first to investigate the safety of this and propose checks". "First to
  report?" was not used: ferro-hgvs reported it first, in a GitHub issue.]
- **(as typed, 2026-12-10):** This can be dangerous, which is why it is off by default. We
  believe... [In. "This is off by default because it can be wrong." is cut, as it is now
  said in the sentence before.]
- **The check's name in Methods (as typed, 2026-12-10):** The version substitution check
  ensures the substituted transcript versions have an identical CDS structure, alignment
  gaps, UTR lengths (UTR variants) and contig/position on the same genome build
  (Supplementary Methods). [In, for "Checks are made to ensure the substituted transcript
  version has ...", with one name fix: "version substitution check" is "version substitution
  safety check", the name he chose the same day and the one Results points here with. He
  was told that "the substituted transcript versions" (plural) can be read as several
  substitutes, where the check compares the requested version with the substitute.]

### M5. Data providers and client libraries

- **Job:** How software reaches the data.
- **Opens with:** cdot implements the biocommons/hgvs data provider interface, so it drops in
  for UTA.
- **Lands on:** sequence can come from SeqRepo or a local genome FASTA, so it can run fully
  offline.
- **Beats:**
  1. Three providers: local JSON (in memory), REST (cdotlib.org, with batch prefetch), and
     Ensembl TARK.
  2. PyHGVS supported but unmaintained.
  3. Sequence from SeqRepo [@Hart2020] or `FastaSeqFetcher`, tried in order.
- **Must keep:** `[@Hart2020]`. (The MANE lookup and its citations moved to M3.)
- **Your version (as dictated):** C.Dot implements a Biocommons HTTPS data provider, so it
  can be swapped in to load the C.Dot transcript versions. We provide 3 providers: JSON data
  provider, which loads the gzip JSON into memory; REST data provider, which makes network
  calls to c.lib.org. It also has a prefetch, which batches things into more efficient calls;
  and Ensemble Tark data provider, which reads from Ensemble's official transcript archive,
  Tark. We also make a PyHVS data loader, but PyHVS is no longer maintained. In order to load
  we also need to be able to load the sequences. So the Biocommons HTTPS provide seq repo, but
  we also make a seq fetcher that can load a local FASTA file, which pulls out the exon
  sequences from the FASTA file and pastes them together to make a transcript. This works
  perfectly for Ensemble transcripts, which exactly match the exon, the genome, but the might
  have some troubles with refseq, where the transcript reference and the genome reference can
  have gaps and mismatches. In this case, we recommend that we've also made a chained seq
  fetcher, which can try several data sources and then fall back on others. And you can use
  this to take the seq repo sequences when available and then fall back on the other sources.

  *Corrections (as dictated):* Just cut what you think we can.

  *Edits after acceptance:* cut "We also need to be able to load the sequences."

  *Informality pass, M5 (as dictated, 2026-11-26):* "batches them into" [replaces "batches
  things into"]

  biocommons uses the SeqFetcher interface for sequence retrieval and provides a SeqRepo
  implementation [@Hart2020]. cdot implement a SeqFetcher (FastaSeqFetcher) that can load a
  local FASTA file, which pulls out the exon sequences and pastes them together to make a
  transcript. ["implement" → "implements"]

  genome, but is not guaranteed to be safe for RefSeq [replaces "genome, but might have some
  troubles with RefSeq"]

  We also provide ChainedSeqFetcher which can configured with other SeqFetchers and take the
  first that succeeds. This can be used to prefer SeqRepo sequences when available, and fall
  back on the Fasta file. ["can configured" → "can be configured"; replaces the last two
  sentences]

  *Informality pass, M6 (as dictated, 2026-11-26):* We ran only { benchmark } pairs on the
  public UTA instance for performance reasons [replaces "For the UTA remote, we run only N
  pairs because it is slow."]
  [At his request, "We ran" → "We run" to match the present tense of the rest of M6.]
- **Accepted (your words, cut and joined only):**

  cdot implements a biocommons HGVS data provider, so it can be swapped in to load the cdot
  transcript versions (Figure 1B). We provide three providers: `JSONDataProvider`, which loads
  the gzipped JSON into memory; `RESTDataProvider`, which makes network calls to cdotlib.org
  (it also has a prefetch, which batches things into more efficient calls); and
  `EnsemblTarkDataProvider`, which reads from Ensembl's official transcript archive, TARK.
  biocommons provides SeqRepo [@Hart2020], but we also make a seq fetcher (`FastaSeqFetcher`)
  that can load a local FASTA file, which pulls out the exon sequences and pastes them
  together to make a transcript. This works perfectly for Ensembl transcripts, which exactly
  match the genome, but might have some troubles with RefSeq, where the transcript reference
  and the genome reference can have gaps and mismatches. We've also made a chained seq fetcher
  (`ChainedSeqFetcher`), which can try several data sources and then fall back on others. You
  can use this to take the SeqRepo sequences when available and then fall back on the other
  sources.


- **Added 2026-12-07 (review of past versions, supplement-only list, PyHGVS is supported), as
  typed:** We also provide transcripts to PyHGVS

  After the three providers ("...official transcript archive, TARK."). Full stop added.

### M6. Evaluation

- **Job:** One overview of how each result was measured. The detail is in the supplement.
- **Opens with:** every measurement comes from scripts committed in `paper/scripts/`.
- **Lands on:** what **[private data]** means (frozen aggregates, everything else reproducible
  from public data).
- **Beats:**
  1. Resolution (R2): ClinVar pairs, current-version and submitted strings (VCV XML 2026-10),
     scored against ClinVar's VCF coordinate.
  2. Throughput (R3): the same ClinVar pairs through every backend, with engine and sequence
     layer held fixed, so only the transcript data varies.
  3. Cleaning (R4): the production search corpus, plus corrupted public ClinVar strings run
     through cdot, LOVD [@LovdHgvsChecker], VariantValidator [@Freeman2018] and Mutalyzer
     [@Lefter2021].
  4. Substitution safety (R5): consecutive versions compared on GRCh38.
  5. [private data] marker.
- **Must keep:** `[@LovdHgvsChecker]`, `[@Freeman2018]`, `[@Lefter2021]`.
- **Your version (as dictated):** a reproducible script to calculate all of the benchmarks and
  stats in this paper is available in the repository under paper/scripts and described in the
  SuP.

  For HGVS resolution, we use ClinVar version 2026-10, and we score converting c.hgvs to
  genomic coords against ClinVar's own VCF coordinate, CROMPOS ref alt.

  We should say all data in this paper can be produced from a reproducible pipeline in the
  repository.

  For a performance benchmark, we run the 500 of the same ClinVar pairs through every backend.
  C.local JSON, REST, UTA, local and remote. The HTTPS engine and sequence source are held
  consistent betweenr runs

  we use two data sets. Our own production search bar collection, which is 32,000 queries and
  private data, and the 998 clean public ClinVar strings with synthetically injected errors.
  3.419 thousand cases in total. This is run through CDOT and the LOVD checker, variant
  validator, and mutilator.

  Transcript version substitution safety is run on consecutive transcript versions from GRCH38
  from a sample of 12,000.

  *Corrections (as dictated):* Results from this paper that involve public data can be
  reproduced from a pipeline in this repository. The invalid HGVs from production searches
  used as examples of real world data cleaning are private because they contain clinical
  information. We have converted this to aggregate counts which are included in the
  repository.

  The HCVSs sent from clinical labs into ShareAnt are also used as a benchmark. Again, we
  cannot provide this as it is private clinical data.

  We use 2 data sets to test cleaning functionality.

  And the synthetic data was also run on third-party cleaners such as LOVD, Variant Validator,
  and Mutilizer.

  remove the such as, and I thought I mentioned the clinvar pairs with VCV XML, just copy
  paste that from when I said it before. [Inserted from I4: "the historical ClinVar
  submissions, the VCV XML, which records the original transcript version that was submitted
  at the time"]

  Also uses the VCV XML as historical data, which contain the original C.HVS with the
  transcript versions provided by labs at submission time

  *Corrections after acceptance (as dictated):* For a performance benchmark, we ran 500 clinvar pairs through the c.local JSON REST and the UTA local. For the UTA remote, we ran only 25 pairs because it was slow.

  *Corrections after acceptance (as dictated):* We check transcript version substitution safety by comparing 12,000 consecutive transcript versions each from both refseq and ensemble GCHR38.

  *Corrections after acceptance (as dictated):* For one, delete the versions. Feel free to change the tense to be consistent. It's a very mechanical change. Feel free to chop words when you think it makes sense.
- **Accepted (your words, cut and joined only):**

  Results from this paper that involve public data can be reproduced from a pipeline in this
  repository (`paper/scripts`, described in the Supplementary Methods). For HGVS resolution,
  we use ClinVar version {{ clinvar_vcf._prov.tools.clinvar }} and the VCV XML as historical
  data, which contain the original c.HGVS with the transcript versions provided by labs at
  submission time. We score converting c.HGVS to genomic coordinates against ClinVar's own VCF
  coordinate (CHROM/POS/REF/ALT). For a performance benchmark, we run
  {{ benchmark.n_pairs | int }} ClinVar pairs through the cdot local JSON, REST and the UTA
  local. For the UTA remote, we run only {{ benchmark.uta_remote_n | int }} pairs because it
  is slow. The HGVS engine and sequence source are held consistent between runs. We use two
  data sets to test cleaning functionality: our own production search bar collection, which is
  {{ cleaning_corpus.corpus_n | commas }} queries and private data, and the
  {{ cleaning.inject_sample_size | commas }} clean public ClinVar strings with synthetically
  injected errors, {{ lovd_comparison.n_cases | commas }} cases in total. The synthetic data
  is also run on third-party cleaners LOVD [@LovdHgvsChecker], VariantValidator
  [@Freeman2018], and Mutalyzer [@Lefter2021]. We check transcript version substitution safety
  by comparing consecutive versions of {{ version_stability.sample_n | commas }} transcripts
  each from both RefSeq and Ensembl GRCh38. The invalid HGVS from production searches, used as
  examples of real-world data cleaning, are private because they contain clinical information.
  The HGVS sent from clinical labs into Shariant [@Tudini2022] are also used as a benchmark.
  We cannot provide this as it is private clinical data. We have converted this to aggregate
  counts which are included in the repository.

- **Added 2026-12-07 (supplement-only list, the throughput conditions), as typed:**
  Benchmarks run after warm up and SeqRepo file descriptor cache enabled. Initial load and
  timings recorded separately.

  After "held consistent between runs." Put into past tense with "were" twice (M6 is past
  tense). Briefed for the Table 2 caption first; he moved it ("This sounds more like methods").
- **Formality pass, throughput conditions (as typed, 2026-12-09):** "Benchmarks were taken
  after an initial untimed run, with SeqRepo file descriptor cache enabled. The initial JSON
  load and hgvs resolution timings were recorded separately" [Swapped in: "hgvs" to "HGVS"
  and a full stop.]
  Told "initial" was in both sentences, he retyped the first the same day: "Benchmarks were
  taken after a untimed run, with SeqRepo file descriptor cache enabled." [Swapped in: "a"
  to "an".]
- **Feedback pass, where 998 comes from (as typed, 2026-12-10, B11):** I feel that we should
  add a TODO then switch to using facts, so eg "and the {} unique public ClinVar strings ({}
  from RefSeq, {} from Ensembl)" then we'll have automatically deal with it when we fix it
  [In: "the 998 clean public ClinVar strings" is "the 998 unique public ClinVar strings (498
  from RefSeq, 500 from Ensembl)", all 3 numbers facts. `inject_and_clean.py` now writes
  `inject_sample_refseq_n` and `inject_sample_ensembl_n`. The 2 missing strings are
  duplicate rows in `clinvar_hgvs_500.tsv`; replacing them is on `todo.md`.]
- **Feedback pass, how the cache was handled (as typed, 2026-12-10, B14):** Benchmarks were
  taken after an untimed run to warm the cache, with the SeqRepo file descriptor cache
  enabled. Biocommons HGVS internally caches transcripts, so this measures retrieving each
  transcript once each. [In, with the second "each" cut. Open: the text does not say the
  HGVS library's cache is cleared before every timed pass, which is why each pass fetches
  every transcript again.]
- **(as typed, 2026-12-10):** Benchmarks were taken after an untimed run to warm the OS cache
  and file systems, with the SeqRepo file descriptor cache enabled. Biocommons HGVS
  internally caches transcripts, so this measures retrieving each transcript once each.
  ["to warm the OS cache and file systems" is in, the second "each" cut again.]

---

# Results

**Flow:** coverage (R1) → correctness on ClinVar (R2a) → old transcript versions in submitted
strings and Shariant (R2b) → speed (R3) → cleaning (R4a) → other tools (R4b) → version
substitution, risk and check (R5). The labels follow the `## R1` to `## R5` section headings
in `results.md`, which the supplement cross-references ("Results R2").

### R1a. Transcript coverage (in `results.md`)

- **Job:** Headline coverage figure and where the gain comes from.
- **Opens with:** the unit (one transcript version aligned to one build).
- **Lands on:** T2T, a first for the Python HGVS libraries.
- **Beats:**
  1. Unit definition.
  2. N alignments vs ~N in UTA 2021 [@Hart2020], an N-fold increase.
  3. Gain 1, history: an old NM_ version still resolves after NCBI retires it.
  4. Gain 2, Ensembl: N on GRCh38 alone, none in UTA.
  5. T2T adds N, the first source to bring T2T to the Python HGVS libraries.
- **Must keep:** `coverage.total_count`, `literature.uta_count`, `coverage.improvement_fold`,
  `coverage.ensembl_unique_count`, `coverage.t2t_unique_count`; `[@Hart2020]`. *Checked:* "cdot
  covers … such alignments across all builds and sources", "Ensembl itself, absent from UTA
  entirely".
- **Your version (as dictated):** The following counts refer to a transcript version aligned to
  a particular genome build. C.Dot has 1.9 million alignments compared to 300,000 in the 2024
  UTA release, 6.5 times as many.

  This gain comes from ingesting every archived refseq release, and also from bringing in
  ensemble transcripts which UTA lacks. Bringing in Ensemble GRCH30 alone accounts for 850,000
  transcript versions. adding T to T brings in 186,000.

  *Corrections (as dictated):* The following counts are of a transcript version aligned to a
  particular genome build.
- **Accepted (your words, cut and joined only):**

  The following counts are of a transcript version aligned to a particular genome build.
  cdot has {{ coverage.total_count | commas }} alignments compared to
  {{ coverage.uta_count | commas }} in the 2024 UTA release [@Hart2020],
  {{ coverage.improvement_fold | dp(1) }} times as many. This gain comes from ingesting every
  archived RefSeq release, and also from bringing in Ensembl transcripts which UTA lacks.
  Ensembl GRCh38 alone accounts for {{ coverage.ensembl_unique_count | commas }} transcript
  versions. Adding T2T brings in {{ coverage.t2t_unique_count | commas }}.
- **Added 2026-12-07 (review of past versions, item 2, T2T first), as typed:** Adding T2T
  (previously unavailable to Python HGVS libraries) brings in 425,133
- **Added 2026-12-07, his sentence (as typed, replacing Claude's placeholder):** after "which
  UTA lacks." `results.md` now has "Of the {{ coverage.refseq_grch38_count | commas }} RefSeq
  GRCh38 transcript versions, just over a third are in the latest release (Table 1)", with a
  claim in `results.claims.toml` that the share is between 33.3% and 37%. New facts `coverage.refseq_grch38_latest_count` and
  `coverage.refseq_grch38_latest_pct` (`compute_coverage.py`, the release with the highest
  RS tag). The abstract Motivation (A1) uses the same figure. The sentence points at a new
  Table 1 (transcript versions and the count in the latest release, for RefSeq GRCh37, GRCh38
  and T2T and Ensembl GRCh37 and GRCh38, `coverage.*_latest_count` and `*_latest_pct`, with
  a total alignments row and a distinct transcript versions row, `coverage.distinct_count`).
  Ensembl T2T was added to the counts the same day at his request (`coverage.ensembl_t2t_count`,
  a sixth table row; `total_count`, `distinct_count`, `improvement_fold` and `t2t_unique_count`
  now include it, so "Adding T2T brings in" counts both RefSeq and Ensembl T2T). Its
  caption is his (as typed, 2026-12-07): "cdot transcript versions by source/build, and number
  in latest release". The throughput table is now Table 2 and the cleaning table Table 3;
  dictations recorded in this directory keep the numbers they were written with.
- **Formality pass (as typed, 2026-12-07):** "Subsequent counts are of alignments: a
  transcript version aligned against a particular genome build." [replaces the first
  sentence] and "... brings in 425,133 additional alignments" [end of the last sentence].
  Swapped in as typed.
- **Feedback pass, where the gain comes from (as typed, 2026-12-10, B12):** This gain comes
  from ingesting every archived RefSeq release, and also from bringing in Ensembl transcript
  versions (UTA only has un-versioned Ensembl transcripts) [In, with "un-versioned" as
  "unversioned", for "... bringing in Ensembl transcripts which UTA lacks."]
- **T2T (as typed, 2026-12-10):** T2T brings in 427,035 additional alignments. [In, for
  "Adding T2T (previously unavailable to Python HGVS libraries) brings in 427,035 additional
  alignments." UTA `uta_20241220` has 89,126 RefSeq transcripts aligned to T2T.]
- **Churn and the releases column (as typed, 2026-12-10, B12):** I like the idea of bringing
  in the column but do we need to say ingested if we brought in them all? Just say Number of
  Releases. Then if we can use "churn" - GRCh38 has had many releases, so transcript versions
  have churned. Of the 542,381 RefSeq GRCh38 transcript versions, just over a third are in
  the latest release (Table 1). ["GRCh38 has had many releases, so transcript versions have
  churned." is in before the existing sentence. Table 1 has a "Number of releases" column
  from `sources.*_releases`, in sentence case like the other headers.]
- **Table 1 caption (as typed, 2026-12-10):** "Table 1. cdot transcript versions by
  source/build" is enough? No need to restate all columns? [In, ", and number in latest
  release" cut.]

### R1b. Alignment gaps

- **Job:** Coverage includes correct gap information, which another major tool ignores.
- **Opens with:** the JSON stores per-exon alignment gaps, which libraries apply.
- **Lands on:** VEP doesn't apply them, so it can misplace variants after an indel in a gapped
  RefSeq alignment.
- **Must keep:** `[@VepHgvsGaps]`.
- **Cut (author's decision, 2026-11-26).** Not a measured result, and M2 already says the
  exon data has a `gap` field applied during conversion. When Results goes in, drop the VEP
  sentence from R1 in `results.md`. The `VepHgvsGaps` bib entry can stay (unused entries do
  not render).

### Restructure (agreed and applied 2026-11-26)

Each paragraph has one central result about cdot (see `paper/AGENTS.md`), so Results went from 20
paragraphs to 7. What wasn't about cdot moved to Supplementary Results in `supplementary.md`,
and the two-corpora point (old R4.4) moved to the start of the Discussion for D1. R1b and the
hot/cold cache sentence were cut. R2a to R5 in `results.md` hold the old wording, cut, as
placeholders until his dictation replaces them; the dictation briefs are in
`results_briefs.md`.

### R2a. cdot reproduces ClinVar's coordinates

- **One-line result:** across every c.HGVS in ClinVar, cdot reproduces ClinVar's own genomic
  coordinate for 99.95% of the variants it resolves.
- **Opens with:** every c.HGVS in ClinVar's variant_summary ({{ clinvar_vcf.n_pairs }} =
  4,583,798 pairs, essentially all RefSeq), scored against ClinVar's VCF coordinate.
- **Lands on:** the residual is small and listed in Table S4 (one clause), or the Ensembl
  clause.
- **Beats:**
  1. 99.46% resolve (`clinvar_vcf.resolved_pct`), 99.954% of those match
     (`clinvar_vcf.matched_of_resolved_pct`). Residual 0.05% (`clinvar_vcf.incorrect_pct`),
     Table S4.
  2. Ensembl, which UTA can't do at all: of 818 Ensembl pairs (`clinvar.n_ensembl`), cdot
     resolves 99.8% (`clinvar.cdot_ensembl_pct`), UTA 0% (`clinvar.uta_ensembl_pct`).
     [@Landrum2025].
- **Must keep:** the facts above; `[@Landrum2025]`. *Checked:* "effectively all RefSeq" (an
  [[ok]]), "UTA stores no Ensembl alignments" (`clinvar.uta_ensembl_pct == 0`).
- **Your version (as typed, 2026-11-30):** As a test of real world c.HGVS, we used ClinVar
  (2026-X?) VCV XML variant summary (4.58M pairs, almost all RefSeq). Cdot was able to resolve
  99.5%, and 99.95% of those that resolved matched ClinVar's provided genomic (VCF)
  coordinates. The 0.05% that could not be resolved were mostly indel representations, and
  paralog transcripts with multiple loci. See Supp Table S4. ClinVar had 818 Ensembl pairs and
  cdot was able to resolve 99.8% of them (UTA was unable to resolve these)
  *Corrections (as typed):* "The 0.05% that resolved to a different coordinate than ClinVar
  were mostly indel representations... ". "As a test of resolving c.HGVS to genomic
  coordinates...". "mostly differences in indel representation" if that's accurate [it is:
  1,248 of 2,082]. Leave out the Ensembl bit (separate 818-pair ClinGen MANE set, and its
  result is R1's; it stays in Supplementary Results).
- **Accepted (your words, cut and joined only):** As a test of resolving c.HGVS to genomic
  coordinates, we used ClinVar ({{ clinvar_vcf._prov.tools.clinvar }}) variant summary
  [@Landrum2025] ({{ clinvar_vcf.n_pairs | commas }} pairs, almost all RefSeq). cdot was able
  to resolve {{ clinvar_vcf.resolved_pct | pct(1) }}, and
  {{ clinvar_vcf.matched_of_resolved_pct | pct(2) }} of those that resolved matched ClinVar's
  provided genomic (VCF) coordinates. The {{ clinvar_vcf.incorrect_pct | pct(2) }} that
  resolved to a different coordinate than ClinVar were mostly differences in indel
  representation, and paralog transcripts with multiple loci (Supplementary Table S4).

### R2b. Labs cite old transcript versions, which cdot has and UTA doesn't

- **One-line result:** most transcript versions labs submitted to ClinVar are superseded, so
  cdot resolves 99.3% of submitted strings against 81.9% for UTA. The same holds on Shariant's
  clinical data.
- **Opens with:** the corpus in R2a uses ClinVar's recomputed names, always at the current
  version. The strings labs actually submitted (from the VCV XML, Methods) are the historical
  record: 3,245,277 pairs (`clinvar_submitted.full_n`).
- **Lands on:** Shariant, one sentence: 36,010 strings (`historical.n_lines`) from clinical
  labs [@Tudini2022], cdot 99.6% vs UTA 93.7% (`historical.cdot_resolved_pct`,
  `historical.uta_resolved_pct`). Details in the supplement.
- **Beats:**
  1. 74.7% cite a version that is no longer current (`clinvar_submitted.version_not_current_pct`),
     and cdot holds 99.3% of those (`clinvar_submitted.not_current_in_cdot_pct`).
  2. cdot 99.3% vs UTA 81.9% against a local UTA release
     (`clinvar_submitted._prov.tools.uta`), because UTA has no alignment for 17.9% of the cited
     versions (`clinvar_submitted.uta_no_data_pct`).
  3. Shariant sentence.
- **Must keep:** the facts above; `[@Tudini2022]`. *Checked:* cdot "versus" UTA on submitted
  pairs, and on Shariant.
- **Watch:** 99.3% appears twice (versions held, and strings resolved). Say them so they
  aren't confused.
- **Your version (as typed, 2026-11-30):** ClinVar provide a VCV XML which contains historical
  submissions, including the original c.HGVS and transcript provided by the lab at submission
  time (of which 74.7% use non-current transcript versions). We use these 3.2M unique pairs as
  a historical test. cdot has 99.3% of the historical transcript versions used (vs UTA 82.1%)
  and resolves 99.3% (vs uta_20241220 at 81.9%). From our own Shariant historical submissions
  from Australian clinical labs (36,010) cdot resolves 99.6% vs UTA 93.7% (we have no ground
  truth genomic coordinate for these, so test conversion only)
  *Corrections (as typed):* UTA versions held measured properly (new fact
  `clinvar_submitted.not_current_in_uta_pct` = 76.1%, replaces 82.1%). Everything past tense
  (Methods too). Use UTA instead of uta_20241220. Keep the VCV XML mention. Add after
  "submission time (of which ...)": ", compared to the ClinVar summary VCF which uses current
  versions."
  *Corrections (as typed):* "compared to the ClinVar variant summary file which uses current
  versions". [Methods: "ClinVar's own VCF coordinate" -> "ClinVar's own genomic coordinate".]
- **Accepted (your words, cut and joined only):** ClinVar provide a VCV XML which contains
  historical submissions, including the original c.HGVS and transcript provided by the lab at
  submission time (of which {{ clinvar_submitted.version_not_current_pct | pct(1) }} used
  non-current transcript versions), compared to the ClinVar variant summary file which uses
  current versions. We used these {{ clinvar_submitted.full_n | commas }} unique pairs as a
  historical test. cdot had {{ clinvar_submitted.not_current_in_cdot_pct | pct(1) }} of the
  historical transcript versions used (vs UTA
  {{ clinvar_submitted.not_current_in_uta_pct | pct(1) }}) and matched
  {{ clinvar_submitted.cdot_resolved_pct | pct(1) }} (vs UTA at
  {{ clinvar_submitted.uta_resolved_pct | pct(1) }}). From our own Shariant [@Tudini2022]
  historical submissions from Australian clinical labs ({{ historical.n_lines | commas }})
  cdot resolved {{ historical.cdot_resolved_pct | pct(1) }} vs UTA
  {{ historical.uta_resolved_pct | pct(1) }} (we had no ground truth genomic coordinate for
  these, so test conversion only).

- **Added 2026-12-07 (review of past versions, item 6, Shariant version multiplicity), as
  typed:** (36,010 - 3,731 distinct transcripts of which 1,654 have >1 version)
- **Formality pass, first sentence (as typed, 2026-12-07):** "ClinVar release a VCV...
  transcript versions). This is not available in the ClinVar variant summary VCF which uses
  current transcript versions." [replaces "ClinVar provide ... versions), compared to the
  ClinVar variant summary file which uses current versions."] Swapped in with one fix:
  "VCF" → "file", his own correction of 2026-11-30, because the variant summary is a
  tab-separated text file (`variant_summary.txt.gz`), not a VCF. "ClinVar release" keeps his
  plural verb.
- **Formality pass, cdot vs UTA sentence (as typed, 2026-12-07):** "matched 99.3% of provided
  genomic coordinates (UTA: 76.1%) .... (UTA: 81.9%, ...." Read as: "(vs UTA 76.1%)" →
  "(UTA: 76.1%)" after "versions used", "matched 99.3%" gains "of provided genomic
  coordinates", and "(vs UTA at 81.9%, see" → "(UTA: 81.9%, see".
- **Formality pass, Shariant parenthesis (as typed, 2026-12-07):** "clinical labs (36,010
  comprised of 3,731 distinct transcripts, of which 1,654 have more than 1 version)". Swapped
  in with one tense fix, "have" → "had". The rest of the sentence ("vs UTA", "so test
  conversion only") was left as it was.

  Replaces "(36,010)". The two new numbers are `historical.n_unique_tx` and
  `historical.n_multi_version`.

- **Printed edit, the noun for 36,010 (as typed, 2026-12-10):** 36,010 was unique alleles (ie
  cross genome builds GRCh37/GRCh38) so "36,010 unique alleles, composed of"

  He was told that `historical.n_lines` counts the lines of
  `shariant_imported_alleles_uniq.txt`, which the supplement and `PROVENANCE.md` call
  strings, and that the benchmark resolved them on GRCh38 only.
  *Correction (as typed):* Actually I think they are unique HGVS strings, really

  He was told that "composed of" says the strings are made of transcripts.
  *Correction (as typed):* 36,010 unique HGVS strings, with 3,731 distinct transcripts

  Swapped in: "(36,010 unique HGVS strings, with 3,731 distinct transcripts, of which 1,654
  had more than 1 version)" replaces "(36,010 comprised of ...". "From our own ... from",
  "vs UTA" and "so test conversion only" are as they were.

  *Correction (as typed, 2026-12-11):* so this only tests transcript availability

  Swapped in for "so test conversion only" in the parenthesis.

- **Added 2026-12-07 (supplement-only list, the era split of the submitted strings), as
  typed:** (see Supp results for submissions by date range)

  Joined into the "(vs UTA at ...)" parenthesis with a comma, "Supp results" spelled out. He
  was told the era numbers are not monotonic for UTA (76.2%, 88.9%, 81.1%), so the text makes
  no claim about age.

- **Feedback pass, B13, the variant summary sentence (as typed, 2026-12-10):** This is not
  available in the ClinVar variant summary file which provides a "preferred name" which uses
  current transcript versions.

  *Correction (as typed):* or if you think better: "preferred name" using current transcript
  versions

  Swapped in with his second wording ("using" for the second "which uses", so the 2 "which"
  clauses do not stack), replacing "This is not available in the ClinVar variant summary
  file which uses current transcript versions." "preferred name" is ClinVar's term for the
  `Name` column in its README for the tab-delimited files. He was told that "current
  transcript versions" is assumed by the pipeline and not counted over the 4,583,798 names.

- **Printed edit, "ClinVar release a VCV XML" (as typed, 2026-12-10):** they regularly
  release new VCV XMLs

  Read as the opening clause with "they" as ClinVar: "ClinVar regularly release new VCV XMLs
  which contain historical submissions" replaces "ClinVar release a VCV XML which contains
  historical submissions" ("contains" to "contain" to agree with "XMLs"). "regularly"
  stops "ClinVar release" reading as a noun, and the plural verb is his. The rest of the
  sentence is unchanged, "(of which 74.8% ...)" still follows "submission time".

### R3. cdot is faster than UTA

- **One-line result:** cdot is about 4× faster than UTA locally and about 830× faster
  remotely; all of ClinVar takes 2 hours, where the public UTA would take over a year.
- **Opens with:** Table 1, same 500 pairs, engine and sequence layer held constant.
- **Lands on:** all of ClinVar: 4,583,798 pairs in about 121 minutes
  (`benchmark_clinvar_pairs.wall_min`); public UTA extrapolates to over a year
  (`benchmark_clinvar_pairs.uta_remote_days` = 408 days).
- **Beats:**
  1. Local: cdot JSON 741 HGVS/s vs UTA 187 (`benchmark.uta_local_tps`, about a quarter).
  2. Remote: cdot REST 108 vs public UTA 0.13, about 830× (`benchmark.cdot_rest_vs_uta_remote_ratio`).
  3. After one `prefetch()`, REST is within 0.7% of local JSON
     (`benchmark.rest_prefetch_vs_local_diff_pct`).
  4. GRCh38 file loads in about 5 s (`benchmark.grch38_load_time_s`), then all of ClinVar.
- **Must keep:** the facts above. *Checked:* "about a quarter of local-JSON throughput".
- **Overlap:** I2b already gives UTA remote at 0.13 HGVS/s. Don't repeat it, use the ratio.
- **Your version (as typed, 2026-11-30):** Using local resources, cdot JSON resolves 741 HGVS/s,
  and outperforms UTA by a factor of 4x. Using remote without batch requests, cdot REST runs at
  108 HGVS/s against public UTA's 0.13 (830x faster). Using batch pre-fetching cdot REST runs at
  similar speeds to local JSON (746 HGVS/s) - 5,738x faster. A local process resolved all 4.5M
  ClinVar pairs in 121 minutes. We estimate the same run would take over a year using remote UTA
  *Corrections (as typed):* "...(746 HGVS/s), 5,738x faster than public UTA." [New fact
  `benchmark.cdot_rest_prefetch_vs_uta_remote_ratio`.]
- **Accepted (your words, cut and joined only):** Using local resources, cdot JSON resolved
  {{ benchmark.cdot_local_tps | int }} HGVS/s, and outperformed UTA by a factor of
  {{ benchmark.cdot_local_vs_uta_local_ratio | dp(0) }}. Using remote without batch requests,
  cdot REST ran at {{ benchmark.cdot_rest_tps | int }} HGVS/s against public UTA's
  {{ benchmark.uta_remote_tps | dp(2) }}
  ({{ benchmark.cdot_rest_vs_uta_remote_ratio | int }}x faster). Using batch pre-fetching,
  cdot REST ran at similar speeds to local JSON
  ({{ benchmark.cdot_rest_prefetch_tps | int }} HGVS/s),
  {{ benchmark.cdot_rest_prefetch_vs_uta_remote_ratio | int | commas }}x faster than public
  UTA. A local process resolved all {{ benchmark_clinvar_pairs.n_pairs | commas }} ClinVar pairs in
  {{ benchmark_clinvar_pairs.wall_min | int }} minutes. We estimate the same run would take
  {{ benchmark_clinvar_pairs.uta_remote_days | approx(per=365, noun='year') }} using remote UTA.
- **Added 2026-12-07 (review of past versions, item 1, JSON load time), as typed:** Using
  local resources, cdot JSON takes 5.2 seconds initially to load, averaging 741 HGVS/s
  ("takes" made "took" for the past tense of Results; the rest of his sentence, ", and
  outperformed UTA by a factor of", is kept; 5.2 is `benchmark.grch38_load_time_s`).
  *Correction (as typed):* took 5.2 seconds initially to load, once loaded it averages 741
  HGVS/s ("averages" made "averaged"). The rate excludes the load, which he had assumed it
  included; see `compute_benchmark.py` (load, prefetch and warm-up are untimed).
- **Formality pass, first sentence after Table 2 (as typed, 2026-12-07):** A local cdot JSON
  file took 5.2 seconds to initially load. Once loaded, it averaged 741 HGVS/s, and
  outperformed UTA by a factor of 4. [Swapped in as typed. Noted to him and not changed:
  741 is the median of the timed passes (Table 2).]
  *Correction (as typed):* outperformed local UTA
  *Printed edit, "averaged" (as typed, 2026-12-10):* ran at a median of 737 HGVS/s
  [Replaces "averaged 737 HGVS/s".]
- **Formality pass, second sentence after Table 2 (as typed, 2026-12-07):** The remote REST
  server (without batch requests), ran at 108 HGVS/s against public UTA's 0.13 (830x faster).
  [Swapped in with the comma after the parenthesis cut.]
  *Correction (as typed):* The remote cdot REST server

### R4a. Cleaning makes most failing real-world queries usable [private data]

- **One-line result:** on real search-box queries, cleaning makes 67% of the failing strings
  parseable (91.7% → 97.3%) with no regressions.
- **Opens with:** 32,671 real queries (`cleaning_corpus.corpus_n`) from VariantGrid-based
  platforms [@VariantGrid], whatever people pasted or typed.
- **Lands on:** the rarest fix, restoring a dropped accession prefix, needs the transcript
  data, which a string-only checker doesn't have (Table 2). Or the Table S6 pointer for what's
  left.
- **Beats:**
  1. The corpus, and briefly what the damage looks like (Word/PDF whitespace, casing,
     punctuation).
  2. 91.7% → 97.3% (`cleaning_corpus.as_submitted_pct`, `after_pct`), 1,828 rescued
     (`rescued`), 67% of failures (`rescued_share_pct`), 0 regressions (`regressions`).
  3. Table 2: punctuation and whitespace dominate. The dropped-prefix point.
  4. Optional clause: what still fails is mostly incomplete input (Table S6).
- **Must keep:** the facts above; `[@VariantGrid]`. *Checked:* "rescued, about … of those that
  failed".
- **Your version (as typed, 2026-11-30):** We evaluate our invalid HGVS fixing against our
  private real-world corpus of 32,671 hgvs-like strings entered into production search boxes by
  users searching for variants. These are typically white-space and non-printable characters
  from copy/pasting from Word and PDFs, lost casing, re-arranged syntax and genes and protein
  pasted before/after (See Table 2). Those resolvable by biocommons HGVS rises from 91.7% to
  87.3% after cleaning (additional 1,828 strings rescued, 67% of those that failed originally).
  *Corrections (as typed):* "Those parseable by biocommons HGVS rose from 91.7% to 97.3%"
  *Corrections (as typed):* "Errors are typically white-space and non-printable characters"
  *Corrections (as typed):* "that failed originally). All parseable strings remained so after
  cleaning" [checked 2026-11-30 on the private corpus, counts only: 0 of 29,956 parseable
  strings fail after cleaning; 239 are changed, all deliberate case/accession-form repairs]
- **Accepted (your words, cut and joined only):** We evaluated our invalid HGVS fixing against
  our private real-world corpus of {{ cleaning_corpus.corpus_n | commas }} HGVS-like strings
  entered into production search boxes by users searching for variants. Errors are typically
  white-space and non-printable characters from copy/pasting from Word and PDFs, lost casing,
  re-arranged syntax and genes and protein pasted before/after (Table 2). Those parseable by
  biocommons HGVS rose from {{ cleaning_corpus.as_submitted_pct | pct(1) }} to
  {{ cleaning_corpus.after_pct | pct(1) }} after cleaning (additional
  {{ cleaning_corpus.rescued | commas }} strings rescued,
  {{ cleaning_corpus.rescued_share_pct | pct(0) }} of those that failed originally). All
  parseable strings remained so after cleaning.
- **Added 2026-12-07 (supplement-only list, what cleaning cannot fix), as typed:**
  (additional 1,828 strings rescued, 67% of those that failed originally, detailed breakdown
  in Supp)

  "Supp" became "Supplementary Table S6" (the classes of the 887 strings that still failed).
  A pointer only: the text does not say that most of the residual is unfixable.

- **Added 2026-12-07 (review of past versions, item 5, VariantGrid as the corpus source), as
  typed:** production search boxes on VariantGrid based platforms (Shariant, variantgrid.com,
  RUNX1db (citation: doi: 10.3324/haematol.2021.278762), SA Pathology Clinical intranet
  server) by users searching for variants. In `results.md` with `[@VariantGrid]` and a new
  `[@Homan2021]` bibliography entry made from the DOI's Crossref record.
- **Formality pass, first sentence (as typed, 2026-12-07):** We evaluated HGVS string cleaning
  against our private... [replaces "We evaluated our invalid HGVS fixing against our
  private"; the rest of the sentence is unchanged.]
- **Formality pass, second sentence (as typed, 2026-12-07):** Errors were typically ...
  copy-pasting .... genes and protein pasted before or after. ["are" → "were",
  "copy/pasting" → "copy-pasting", "before/after" → "before or after"; "(Table 3)" kept.]
- **Formality pass, third sentence parenthesis (as typed, 2026-12-07):** (rescuing 1,828
  strings, or 67% of those that failed originally, see Supplementary Table S6 for more
  details). [Swapped in as typed.]
  *Correction (as typed):* see Supplementary Table S6 for details on what could not be fixed)

### R4b. Other tools repair only part of the same errors

- **One-line result:** on the same injected errors, LOVD repairs 69%, VariantValidator 54%
  and Mutalyzer 34% (weighted by the production error mix), and none of them changes a valid
  input.
- **Opens with:** the injected corpus: 998 clean ClinVar strings with each cleaning error
  injected, 3,419 cases (`lovd_comparison.n_cases`), run through LOVD
  (`lovd_comparison.lovd_version`), VariantValidator and Mutalyzer
  (`vv_mutalyzer_comparison.service_date`).
- **Lands on:** no tool falsely corrected a valid input.
- **Beats:**
  1. Caveat early: these are `clean_hgvs()`'s own targets, so it gets 100% by construction.
     The question is how much of that ground each tool also covers.
  2. LOVD 69% weighted (34% unweighted), VariantValidator 54%, Mutalyzer 34% (Table S5).
  3. No false corrections (`lovd_false_corrections`, `vv_false_corrections`,
     `mut_false_corrections` all 0).
- **Must keep:** `lovd_comparison.n_cases`, `lovd_comparison.lovd_version`,
  `lovd_comparison.lovd_top1_weighted_pct`, `lovd_comparison.lovd_top1_pct`,
  `vv_mutalyzer_comparison.vv_weighted_pct`, `vv_mutalyzer_comparison.mut_weighted_pct`;
  `[@LovdHgvsChecker]`, `[@Freeman2018]`, `[@Lefter2021]`. *Checked:* "no tool falsely
  corrected a valid input".
- **Moves from:** the Discussion (D3/D4 keep only what the numbers mean).
- **Your version (as typed, 2026-11-30):** We produced a synthetic test set of invalid HGVS
  strings with errors matching those seen in our production data. It is an unfair comparison to
  benchmark other tools using our own data set (which we tuned our own tool to fix), though
  doing so using their public APIs in August 2026, LOVD fixes 69%, VariantValidator 54% and
  Mutalyzer 34%. None alter a valid input. See Supp Table S5
  *Corrections (as typed):* We produced a synthetic test set of invalid HGVS strings with errors
  weighted by our production data. It is an unfair comparison to benchmark other tools using
  our own data set (which we tuned our own tool to fix), though doing so LOVD fixes 69%, and
  using their public APIs in August 2026 VariantValidator 54% and Mutalyzer 34%. See Supp
  Table S5. None alter a valid input. [The weighting is applied to the per-type scores, not the
  sampling; the result is the same, so the wording stands.]
- **Accepted (your words, cut and joined only):** We produced a synthetic test set of invalid
  HGVS strings with errors weighted by our production data. It is an unfair comparison to
  benchmark other tools using our own data set (which we tuned our own tool to fix), though
  doing so LOVD fixed {{ lovd_comparison.lovd_top1_weighted_pct | pct(0) }}, and using their
  public APIs in August 2026 VariantValidator
  {{ vv_mutalyzer_comparison.vv_weighted_pct | pct(0) }} and Mutalyzer
  {{ vv_mutalyzer_comparison.mut_weighted_pct | pct(0) }} (Supplementary Table S5). None
  altered a valid input.
- **Formality pass, tool comparison sentence (as typed, 2026-12-07):** "In the unfair
  comparison to benchmark other tools using our own data set (which we tuned our own tool to
  fix), LOVD fixed 69%, and  VariantValidator 54% and Mutalyzer 34% using their public APIs
  in August 2026. (See supplementary Table S5)." [Swapped in with the pointer joined to the
  sentence as "(see Supplementary Table S5)".]
- **2026-12-11, date and LOVD version as facts (as typed):** "can we make the run date a
  fact, and LOVD tool version also a fact. Then new sentence: Using their public APIs on
  {date} VariantValidator ...." [Now: "LOVD {{ lovd_comparison.lovd_version }} fixed 69%.
  Using their public APIs on {{ vv_mutalyzer_comparison.service_date }} VariantValidator
  fixed 54% and Mutalyzer 34% (see Supplementary Table S5)." The second "fixed" is his word
  repeated, since the new sentence has no verb to borrow.]

### R5. Version substitution: risky without a check, safe with cdot's

- **One-line result:** swapping to a neighbouring version moves coordinates for about 4% of
  RefSeq version pairs, and cdot's structure check accepted 8.4 million ClinVar substitutions
  with no coordinate changes.
- **Opens with:** the risk: of 19,393 consecutive RefSeq version pairs
  (`version_stability.refseq_pairs`), 96.0% keep every coding coordinate
  (`refseq_preserving_pct`); Ensembl 98.0% of 12,377.
- **Lands on:** 8,411,749 accepted substitutions (`version_safety_validation.n_safe_substitutions`),
  0 coordinate changes (`n_coordinate_changes`).
- **Beats:**
  1. The risk (one measure, per pair; the per-base figures go to the supplement).
  2. The check works across builds: structure identical on GRCh37/GRCh38/T2T for 99.4% of
     RefSeq and 100% of Ensembl versions (`refseq_struct_portable_pct`,
     `ensembl_struct_portable_pct`).
  3. On ClinVar: 8,411,749 accepted, 8,411,000 resolve under the substitute
     (`n_resolved_under_w`), 0 coordinate changes. Figure S1 pointer for how drift happens.
- **Must keep:** the facts above. *Checked:* "every one that resolves under the substitute",
  "was never aligned".
- **Your version (as typed, 2026-11-30):** We report the risks of transcript version
  substitution: Checking 19,393 consecutive RefSeq version pairs, 4% move. In 12,377 Ensembl
  pairs, 2% move. Details are in Supp Results and Figure S1. Comparing transcript structures
  across genome builds, 99.4% of RefSeq and 100% of Ensembl are identical across GRCh37, GRCh38
  and T2T, so the check is robust even if the requested transcript version was never aligned
  to your desired build. Evaluating cdots check on 8.4M ClinVar variants, 8.4M resolve to
  identical coordinates under a substitute, and 0 give different coordinates.
  *Corrections (as typed):* "Evaluating cdot's check on 8.4M ClinVar transcript version
  substitutions"
  *Corrections (as typed):* "so the check (Methods M4) is robust" [as "(Methods)", the paper's
  convention]. "4% moved coordinates."
- **Accepted (your words, cut and joined only):** We report the risks of transcript version
  substitution: Checking {{ version_stability.refseq_pairs | commas }} consecutive RefSeq
  version pairs, {{ 100 - version_stability.refseq_preserving_pct }}% moved coordinates. In
  {{ version_stability.ensembl_pairs | commas }} Ensembl pairs,
  {{ 100 - version_stability.ensembl_preserving_pct }}% moved. Details are in Supplementary
  Results and Supplementary Figure S1. Comparing transcript structures across genome builds,
  {{ version_stability.refseq_struct_portable_pct | pct(1) }} of RefSeq and
  {{ version_stability.ensembl_struct_portable_pct | pct(0) }} of Ensembl are identical across
  GRCh37, GRCh38 and T2T, so the check (Methods) is robust even if the requested transcript
  version was never aligned to your desired build. Evaluating cdot's check on
  {{ version_safety_validation.n_safe_substitutions }} ClinVar transcript version
  substitutions, {{ version_safety_validation.n_resolved_under_w }} resolved to identical
  coordinates under a substitute, and {{ version_safety_validation.n_coordinate_changes }} gave
  different coordinates.

---

# Discussion

**Restructured 2026-11-30** from six paragraphs to five, against the Discussion rules:
open on the main finding, one point per paragraph, interpret rather than repeat
Results, no new results, compare with prior work, limitations with what they mean, close on
the implication. Old D1 was four beats (now only the two-corpora point; the data-format beat
went to D2, and its 1,468 cleaning count went to Supplementary Results). Old D3 and D4 (other
tools, and why they score differently) are merged into D3. Old D6 restated Methods; D5 now
lands on what cdot makes possible.

**Flow (since 2026-12-09):** what fails in real-world HGVS and why (D1) → how it fits with
other repair tools (D3) → limitations (D4) → cdot as a general source others already use
(D2). D5 is cut.
- **Formality pass, first sentence (as typed, 2026-12-07):** Checking 19,393 consecutive
  RefSeq transcript version pair substitutions, 4% moved genomic coordinates. [replaces "We
  report the risks of transcript version substitution: Checking ... moved coordinates."]
- **Formality pass, fourth sentence (as typed, 2026-12-07):** "Transcript structures were
  compared across genome builds: 99.4% of RefSeq and 100% of Ensembl transcript versions were
  identical across GRCh37, GRCh38 and T2T, so the check (Methods) is robust even when the
  requested transcript version was never aligned to the desired build." [Swapped in as
  typed.]
- **Formality pass, last sentence (as typed, 2026-12-07):** "The check flagged only 749 of
  ClinVar's 8,411,749 transcript version substitutions, the rest gave identical genomic
  coordinates after substitution." Not swapped in: the 749 passed the check and then did not
  resolve; the check flagged 2,571,471 others (`version_safety_validation.csv`).
  *Retyped:* "The check flagged 23.4% of the ~11M potential ClinVar transcript version
  substitutions. Of the 8,411,749 that could be attempted, 749 failed to resolve, the rest
  produced identical genomic coordinates after substitution." [Swapped in as typed; 23.4%
  and 11M are computed in the template from `n_unsafe_substitutions` and
  `n_safe_substitutions`.]
- **Feedback pass, B15 (as typed, 2026-12-10):** Pre: "Substituting 19,787 consecutive RefSeq
  transcript version pairs with no check, 4.5% moved genomic coordinates. " then add new
  sentence: The check catches all that move. (unless you think it's too informal?) and do we
  need to mention structure vs whole? Does anyone care?

  First sentence swapped in as typed, replacing "Checking 19,787 consecutive RefSeq
  transcript version pair substitutions, 4.5% moved genomic coordinates." The new sentence
  went in after the Ensembl sentence, so that "all" covers both, with the tense of Results:
  "catches all that move" is "caught all that moved", which is also what was measured (every
  pair that moved in this sample, `refseq_drift_flagged_pct` and `ensembl_drift_flagged_pct`
  both 100.0, claim check in the sidecar). The split between the structure step and the
  whole check stays in the supplement.
  *Added (as typed):* Maybe we should consistently label it? How about "version substitution
  safety check"

  The name is in at the first mention in Results, and "(Methods)" moved there from the
  second: "The version substitution safety check (Methods) caught all that moved." The 2
  later mentions stay "the check". The supplement's "safety gate" and the Figure 1 caption's
  "coordinate-safety check" (AI text) now use the name. Methods uses it too (M4).
- **Printed edit, "~11M" (as typed, 2026-12-10):** turn it into a fact with exact count

  "~11M" is `{{ version_safety_validation.n_potential_substitutions | commas }}`
  (11,368,691), and the 25.9% beside it is `unsafe_substitutions_pct`. Both are new facts
  written by `validate_safe_versions.py`; the 2 rows in `empirical_results/` were added by
  hand from the accepted and refused counts already there, and a `[[check]]` in the sidecar
  holds them to those counts. The words of the sentence are unchanged.
- **Printed edit, the comma splice in the last sentence (as typed, 2026-12-10):** Of the
  8,426,763 that passed the check, 749 failed to resolve. The rest produced identical genomic
  coordinates after substitution. [Swapped in as typed, for "Of the 8,426,763 that could be
  attempted, 749 failed to resolve, the rest produced ...".]

### D1. Two corpora, two failure modes

- **One-line point:** real-world HGVS fails in two different ways, depending on where it
  comes from: database submissions are well-formed but cite old transcript versions, and
  typed input is damaged formatting. cdot handles both.
- **Opens with:** the main finding, framed as the answer to the Introduction's problem
  (resolving historical, messy HGVS such as Shariant's).
- **Lands on:** both are needed: history depth for submissions, cleaning for typed input.
- **Beats:**
  1. Submitted strings (R2b): well-formed, fail on version age. Cleaning repaired only
     1,468 of 3,245,277 (0.05%), against 1,828 of 32,671 (5.6%) typed queries (Supplementary
     Results; refer to it, don't restate).
  2. Typed input (R4a): fails on formatting damage, which cleaning repairs.
- **Must keep:** nothing fact-bound (refer back to R2b, R4a and Supplementary Results).
- **Your version:** (as typed, three passes; accepted version below)

  (typed 2026-12-03) Clinical high throughput sequencing is in its second decade, and many labs
  are sitting on many years of reports, with results stored against HGVS. It is important for
  auditing and data sharing to be able to resolve these years later. These HGVS strings are
  valid, but due to legacy transcript versions were previously unresolvable. There are also
  invalid HGVS strings moving through labs, being copied out of reports, or typed by hand. cdot
  helps with both.

  (typed 2026-12-03, replaces sentence 3) These HGVS strings are almost all valid, but due to
  legacy transcript versions, a fraction were previously unresolvable. cdot recovers almost all
  of them (Results X).

  (typed 2026-12-03) Yes turn to nearly all of them. "or typed by hand. Our private free text
  search for HGVS provides real production use, allowing us to quantify the types of errors, and
  provide fixes to rescue a <large/whatever> proportion of these (results ZZ). If you think we
  need a sentence to say they are different: "cdot helps with both" -> "These are distinct
  problems, cdot helps with both by providing existing HGVS libraries more transcripts, and a
  preprocessing fixing step"

  (typed 2026-12-03) I'm happy to cut last sentence really

  (typed 2026-12-03) "Our private free-text search for HGVS gives us real production examples of
  invalid HGVS stirngs"

  (2026-12-03) Asked whether "These are distinct problems" was needed, then: "Cut it. Also cut
  invalid hgvs strings duplication"

- **Accepted 2026-12-03 (his words, cut and joined only):**

  Clinical high-throughput sequencing is in its second decade, and many labs are sitting on many
  years of reports, with results stored against HGVS. It is important for auditing and data
  sharing to be able to resolve these years later. These HGVS strings are almost all valid, but
  due to legacy transcript versions, a fraction were previously unresolvable. cdot recovers
  nearly all of them (Results R2). There are also invalid HGVS strings moving through labs,
  being copied out of reports, or typed by hand. Our private free-text search for HGVS gives us
  real production examples, allowing us to quantify the types of errors, and provide fixes to
  rescue a large proportion of these (Results R4).
- **Formality pass, first sentence (as typed, 2026-12-07):** ... many labs have large
  historical data sets, with coordinates stored as HGVS [replaces "many labs are sitting on
  many years of reports, with results stored against HGVS"].
- **Formality pass, fifth sentence (as typed, 2026-12-07):** There are also invalid HGVS
  strings circulating through labs, being copied out of reports, or typed by hand.
  ["moving" → "circulating"]
  *Retyped:* Invalid HGVS strings are circulating through labs, being copied out of reports,
  or typed by hand.
- **Formality pass, last sentence (as typed, 2026-12-07):** Our private corpus of free-text
  HGVS strings from production searches provide real world examples, allowing the
  quantification of error types, and benchmark our cleaning function (Results R4).
  [Swapped in with "provide" → "provides". The "a large proportion" claim was removed from
  `discussion.claims.toml` with the wording.]
- **2026-12-09, his decision:** the `R1:` to `R5:` prefixes on the Results headings are
  dropped, and with them "(Results R2)" and "(Results R4)" in this paragraph and "(Results
  R4)" in D3 (cuts only). The supplement points by heading name instead ("Results,
  Throughput").
- **Last sentence (2026-12-11, his words):** "benchmark" is "benchmarking". He also allowed
  hyphens to be fixed mechanically over the whole paper. Applied that day: "real-world
  examples" here, "open-source project" (abstract), "transcript-to-genome alignments"
  (Introduction), "whitespace", "rearranged" and "prefetching" (Results, to match Methods)
  and "easy-to-parse JSON" (last Discussion paragraph). Left as typed: "genome build
  independent" (Introduction).

### D2. A general source of versioned alignments

- **One-line point:** cdot is used as a general source of versioned alignments beyond Python
  and biocommons HGVS.
- **Opens with:** the data itself: RefSeq and Ensembl, three builds, full history, in JSON any
  language can read (from old D1 beat 4).
- **Lands on:** the Rust projects read cdot JSON directly with only a JSON parser.
- **Beats:** GitHub search (2026-11-20): 12 projects outside our group (a lower bound). 9 use
  the Python providers, including MaveDB [@Rubin2025]. 3 are Rust: mehari [@Hartmann2026],
  hgvs-rs [@HgvsRs], ferro-hgvs [@FerroHgvs].
- **Must keep:** `adoption.census_date`, `adoption.n_projects`, `adoption.n_python_projects`,
  `adoption.n_rust_projects`; the four citations. *Checked:* "The other … are written in
  Rust".
- **Watch:** the Introduction already names MaveDB as a data-provider adopter.
- **Your version:** (as typed, three passes; accepted version below)

  (typed 2026-12-03) HGVS libraries require sources of transcript alignments, and transcript and
  DNA sequences. Existing solutions required large, complicated local deployments, or slow
  internet retrieval which was often blocked by workplace firewalls. cdot significantly reduces
  the complexity of this down to a single file, or allows high throughput internet resource
  (cdot REST). This has proven useful to the community, demonstrated by adoption by 12 groups
  outside our lab (Github search November 2026). Nine use Python data providers and 3 read the
  JSON data (including 2 Rust projects)

  Aside he asked with it: have we compared the size of SeqRepo / UTA vs cdot? Not yet. cdot
  data_v0.2.38 files are 90 MB (RefSeq GRCh38), 104 MB (Ensembl GRCh38), 135 and 149 MB (all
  builds). UTA and SeqRepo sizes not measured.

  (typed 2026-12-03) There are 3 Rust projects that use the JSON data, showing usefulness
  outside Python ecosystem. "Adoption by 12 projects outside our lab". "cdot reduces the
  complexity of this down to a single transcript file and a geome fasta most labs already have."
  "or allows zero local deployment via high throughput internet resource (cdot REST). Change
  tense

- **Accepted 2026-12-03 (his words, cut and joined only):**

  HGVS libraries require sources of transcript alignments, and transcript and DNA sequences.
  Existing solutions require large, complicated local deployments, or slow internet retrieval
  which is often blocked by workplace firewalls. cdot reduces the complexity of this down to a
  single transcript file and a genome FASTA most labs already have, or allows zero local
  deployment via high-throughput internet resource (cdot REST). This has proven useful to the
  community, demonstrated by adoption by {{ adoption.n_projects }} projects outside our lab
  (GitHub search November 2026). {{ adoption.n_python_projects | number_word | capitalize }} use
  Python data providers. There are {{ adoption.n_rust_projects }} Rust projects [@Hartmann2026;
  @HgvsRs; @FerroHgvs] that use the JSON data, showing usefulness outside Python ecosystem.

  Notes: citations for mehari, hgvs-rs and ferro-hgvs added as markup; he did not name them.
  MaveDB [@Rubin2025] is no longer cited here (it is in the Introduction).
  `adoption.census_date` is not used (he wrote "November 2026"), so handle it under lint
  --unused when the section goes in. Left for his paper edit: missing articles ("via high-
  throughput internet resource", "outside Python ecosystem"); "large" has no number behind it
  until the UTA and SeqRepo sizes are measured.

- **Added 2026-12-03** (typed, appended to the end of D2 as given, after he asked whether the
  paper says GTF/GFF is redundant and painful to parse; it did not):

  GTF/GFF file format is large, highly redundant and difficult to parse, and there are
  historical changes, and differences between RefSeq and Ensembl. cdot does this once and
  presents it as quick, compact and easy to parse JSON for others to use.

  For his hand edit: no article before "GTF/GFF file format", and "and there are ..., and".
  He also raised agents calling the REST server (MCP). Not added: nothing in Results tests
  it and `cdot_rest` has no MCP code.
  On 2026-12-03 he asked for this to go in, with general gene and transcript annotation and
  coordinates outside HGVS: see "Open decisions for the author" in `todo.md`.

- **Added 2026-12-07 (review of past versions, item 12, MaveDB uses cdot), as typed:** Nine
  use Python data providers (including MaveDB)

  Citation `[@Rubin2025]` added. Checked the same day: `VariantEffect/mavedb-api` subclasses
  cdot's `RESTDataProvider` and uses `ChainedSeqFetcher` and `FastaSeqFetcher`.
- **Formality pass, third sentence (as typed, 2026-12-07):** cdot reduces local deployment to
  a single transcript file and a genome FASTA most labs already have, or requires no setup at
  all using the high-throughput internet resource (cdot REST). [Swapped in as typed.]
- **Formality pass, GTF/GFF sentence (as typed, 2026-12-08, with "..." for the words kept):**
  "The GTF/GFF files are large ... parse, complicated by historical changes ..." [Swapped in:
  The GTF/GFF files are large, highly redundant and difficult to parse, complicated by
  historical changes, and differences between RefSeq and Ensembl.]
- **Formality pass, sentence after it (as typed, 2026-12-08):** cdot handles this complexity
  and makes it available as quick, compact and easy to parse JSON for others to use. [Swapped
  in as typed.] Retyped the same day with "the data" for "it": cdot handles this complexity
  and makes the data available as quick, compact and easy to parse JSON for others to use.
  [Swapped in as typed.]
- **Formality pass, Rust sentence (as typed, 2026-12-08):** "There are 3 Rust projects that
  use the JSON data" [Swapped in: ", showing usefulness outside Python ecosystem" cut.] "Nine
  use Python data providers (including MaveDB)." stays as it is, with "Nine" as a word
  because it starts the sentence.
- **Formality pass, adoption sentence (as typed, 2026-12-08):** "cdot has proven useful" for
  "This has proven useful". He asked about "adoption from" and kept "adoption by"; he is not
  concerned by the double "by". [Swapped in: the opening two words only.]

### D3. Other tools that repair HGVS

- **One-line point:** the other tools validate against the reference and report what they
  can't parse; `clean_hgvs()` repairs the string before parsing, so they complement each
  other.
- **Opens with:** cdot isn't the first to repair HGVS.
- **Lands on:** complementary (cdot supplies the coordinate layer and pre-parse repair).
- **Beats:** VariantValidator [@Freeman2018] (biocommons + own UTA) corrects what it can
  interpret. Mutalyzer [@Lefter2021] (its rates are in I1b, don't repeat). LOVD
  [@LovdHgvsChecker] suggests ranked corrections without a reference. ClinGen Allele Registry
  [@Pawliczek2018] normalises on registration. Why they scored lower in R4b: they validate,
  so an unparseable string is an error. Since VV 4.0.0 (June 2026) it embeds the LOVD checker
  [@VariantValidator400] and returns its suggestions with the error, without applying them.
- **Must keep:** `[@Freeman2018]`, `[@Lefter2021]`, `[@LovdHgvsChecker]`, `[@Pawliczek2018]`,
  `[@VariantValidator400]`.
- **Your version:** (as typed, three passes; accepted version below)

  (typed 2026-12-03, from the brief reframed the same day around "a lightweight python library
  that you can use easily"; see `discussion_briefs.md`) Other tools exist to repair invalid HGVS
  strings, such as webapps (VV, Mutalzyer) and LOVD (php command line). The advantageous use
  case for cdot's fix_hgvs is as a lightweight Python library, where it is used before calling a
  Python HGVS library, and requires no web requests or separate tools. We have tuned it on our
  own errors, so the comparison vs other tools is unfair, but we hope our errros and fixes
  identified from our users at 18 Australian clinical labs are somewhat representative of
  general patterns, and thus useful for other.

  (typed 2026-12-03, on the 18 labs) I looked up the 18 labs on Shariant.org.au just then.
  You'll need to add citations etc I expect

  Done: fact `literature.shariant_n_labs` (18), bib entry `ShariantSite`, note in PROVENANCE.md.
  Not yet cited anywhere, so `vibepaper lint --unused` will flag it until D3 is in
  `discussion.md`. A fetch of the site could not confirm the number (the page loads its content
  in the browser). Still open from the feedback: sentence 1 calls VariantValidator and Mutalyzer
  webapps (both can be installed locally); `fix_hgvs()` vs `clean_hgvs()` for "no web requests";
  whether to cut the repeated "comparison is unfair" clause; a clause on the others checking
  against the reference sequence.

  (typed 2026-12-03, second pass, after the first was returned with notes in capitals) Other
  tools exist to repair invalid HGVS strings, such as VV, Mutalyzer and LOVD, though these
  involve installing tools and data. cdot's hgvs repair can be used as a lightweight Python
  library where fixes are pure string operations and don't require data or a separate tool. We
  have tuned it on our own errors (Results R4) but we hope our errors and fixes identified from
  our users at 18 Australian clinical labs and research users are somewhat representative of
  general patterns, so categorising and fixing them are hopefully useful for others.

  He chose not to add a chaining sentence ("chaining other tools is implied by just saying they
  can clean it"). Feedback given on the second pass, not yet accepted: "though these involve
  installing tools and data" is not true as written (VariantValidator and Mutalyzer have public
  web APIs, which is how we tested them, and LOVD needs no data), so cut the clause or retype
  it; "we hope ... hopefully" repeats, cut "hopefully". The one-line point and beats above
  are the old framing; the brief in `discussion_briefs.md` has the current one. The accepted
  text drops `[@Pawliczek2018]` and `[@VariantValidator400]`.

  (typed 2026-12-03, corrections) installing tools or data, or making web requests. yes cut
  hopefully maybe say "should prove useful for others"

- **Accepted (2026-12-03):**

  Other tools exist to repair invalid HGVS strings, such as VariantValidator [@Freeman2018],
  Mutalyzer [@Lefter2021] and LOVD [@LovdHgvsChecker], though these involve installing tools or
  data, or making web requests. cdot's HGVS repair can be used as a lightweight Python library
  where fixes are pure string operations and don't require data or a separate tool. We have tuned
  it on our own errors (Results R4) but we hope our errors and fixes identified from our users at
  {{ literature.shariant_n_labs }} Australian clinical labs [@ShariantSite] and research users are
  somewhat representative of general patterns, so categorising and fixing them should prove useful
  for others.

- **Changed 2026-12-07 (review of past versions, item 7, the other tools answer a different
  question), as typed:** Other tools exist to repair invalid HGVS strings, such as LOVD HGVS
  checker. VV and Mutalzyer can also repair some errors, though they are designed more as
  validators which report, rather than fix errors.

  It replaces the first sentence of D3, so "though these involve installing tools or data, or
  making web requests" is gone. Fixes: "VV" and "Mutalzyer" spelled out, citations added.

- **Changed 2026-12-07 (review of past versions, item 8, LOVD is the closest comparator), as
  typed:** How about just "Other tools exist to repair invalid HGVS strings, the closest being
  LOVD HGVS checker"

  Replaces "such as LOVD HGVS checker" in the first sentence. Citation kept. The brief's
  detail (offline, no reference sequence, a PHP command line tool) was left out.

- **Formality pass, first sentence (as typed, 2026-12-08):** Other tools exist to repair
  invalid HGVS strings, such as the LOVD HGVS checker [LovdHgvsChecker] [Swapped in as typed,
  full stop added. "the closest being" (item 8 of the review of past versions) is gone again.]
- **Formality pass, library sentence (as typed, 2026-12-08):** cdot's HGVS repair is a
  lightweight Python library where fixes can be pure string operations and do not require
  transcript data or a separate tool. [Swapped in as typed.]
- **Formality pass, last sentence (as typed, 2026-12-08, with "..." for the words kept):**
  "... Our cleaning tool is tuned on our own errors (Results R4) but they are generated by
  users from multiple clinical labs [ShariantSite] so should be representative of general
  patterns..." [Swapped in as typed, with the end of the sentence kept: ", so categorising
  and fixing them should prove useful for others." The lab count
  (`literature.shariant_n_labs`), "Australian" and "and research users" are gone.]
- **Formality pass, second sentence (as typed, 2026-12-08):** "they are primarily
  validators" [Swapped in for "they are designed more as validators"; "which report, rather
  than fix errors" kept, with its comma.]
- **2026-12-09, his decisions:** the last sentence ends at "general patterns" (", so
  categorising and fixing them should prove useful for others" cut), and "(Results R4)" is
  cut with the `R1:` to `R5:` prefixes of the Results headings (see D1).
- **2026-12-11, his decision:** the comma in "which report, rather than fix errors" is
  removed.
- **2026-12-11, his decision:** the name is "HGVS string cleaning", applied mechanically
  where the terms differ: "cdot's HGVS repair" and "Our cleaning tool" here, and "the HGVS
  cleaning and fixes" in I4.
- **Third sentence (as typed, 2026-12-11):** cdot's HGVS cleaning can be used as a lightweight
  Python library where fixes can be pure string operation [Swapped in for "cdot's HGVS string
  cleaning is a lightweight Python library where fixes can be pure string operations", with
  "operations" kept plural. "HGVS cleaning" without "string" is deliberate, "string" comes
  later in the sentence. The rest of the sentence is unchanged.]

### D4. Limitations

- **One-line point:** what cdot doesn't cover, and what each limit means.
- **Opens with:** the main limit is currency.
- **Lands on:** your call; the Ensembl test set is the natural last item.
- **Beats:**
  1. Currency: a version released after the last ingest isn't covered until regeneration;
     automating it is planned.
  2. Grammar: some residue is valid HGVS that biocommons doesn't parse (repeats, alleles;
     Tables S6, S8). A parser limit, not a data one.
  3. Ensembl evidence: ClinVar is almost all RefSeq, so Ensembl accuracy rests on the
     818-pair MANE set (Supplementary Results), and Shariant has no ground truth.
- **Must keep:** nothing fact-bound.
- **Your version:**

- **Your version:** (as typed 2026-12-03, two passes; accepted version below)

  Limitations include some potentially unsafe operations such as version substitution and
  genome sequence in place on missing transcript sequence. We have defaulted to safe operations,
  and allowing users to override this at their own risk. Future work includes retrieving these
  transcript sequences, comparing them to genome and explicitly handling them.

  He dropped the grammar, Ensembl evidence and currency limits. Feedback: "in place on" is a
  slip for "in place of"; "and allowing" clashes with "have defaulted" (cut "and"); "defaulted
  to safe operations" is true of version substitution (off unless asked for) but
  `FastaSeqFetcher` by default builds the sequence from the genome and warns
  (`genome_mismatch='warn'`; `'raise'` is the opt-in), so the sentence needs a word from him.
  The brief's "mismatches are not stored" was imprecise: the data records which RefSeq
  transcripts differ from each genome build and how many bases (`genome_mismatch`), not the
  positions or the bases, which is what his future-work sentence covers.

  (typed 2026-12-03, second pass, from his first pass returned with notes in capitals)
  Limitations include some potentially unsafe operations such as version substitution and
  genome sequence in place of missing transcript sequence (RefSeq transcript can differ from
  genome). Version substitution is off by default, and we warn when a RefSeq transcript is known
  to differ from the genome safe operations (users can set this to error, and fall back to other
  sources with ChainedSeqFetcher). Future work includes retrieving transcript sequences, comparing
  them to the genome and explicitly handling them.

  Checked: a `FastaSeqFetcher` set to `genome_mismatch='raise'` raises `GenomeMismatchError`, a
  `HGVSDataNotAvailableError`, so a `ChainedSeqFetcher` moves on to the next source. Cut: the
  leftover "safe operations" before the bracket. For his hand edit: "(RefSeq transcript can
  differ from genome)" has no articles.

- **Accepted (2026-12-03):**

  Limitations include some potentially unsafe operations such as version substitution and
  genome sequence in place of missing transcript sequence (RefSeq transcript can differ from
  genome). Version substitution is off by default, and we warn when a RefSeq transcript is known
  to differ from the genome (users can set this to error, and fall back to other sources with
  `ChainedSeqFetcher`). Future work includes retrieving transcript sequences, comparing them to
  the genome and explicitly handling them.

- **Formality pass, first sentence (as typed, 2026-12-08):** Limitations include the
  potentially unsafe operations of version substitution and genome sequence in place of
  missing transcript sequence (RefSeq transcript can differ from genome). [Swapped in as
  typed.]
- **Formality pass, last sentence (as typed, 2026-12-08):** Future work includes retrieving
  transcript sequences, flagging mismatches to the genome and raising errors on affected
  bases [Swapped in as typed, full stop added.]
- **First sentence, the parenthesis (as typed, 2026-12-11):** RefSeq transcripts can differ
  from the genome [Swapped in for "RefSeq transcript can differ from genome".]
- **First sentence (as typed, 2026-12-11):** "potentially unsafe substitutions of transcript
  versions, and genome sequence in place of missing transcript sequence" [Swapped in for
  "potentially unsafe operations of version substitution and genome sequence in place of
  missing transcript sequence".]
- **B16, the liftover comparison (as typed, 2026-12-11):** In Shariant, we only use version
  substititon where we have something to check against, and manually review. Variants are
  lifted over between builds in genomic coordinates, then we re-generate the c.HGVS in the
  destination build, substiting the transcript build if it is not available. We can then
  check whether the coding position has changed.
  [Put in before "Future work includes", with the 2 typos fixed, "transcript build" →
  "transcript version" (his correction) and reordered at his request so the liftover comes
  first: "In Shariant," now opens the liftover sentence and "We only use version
  substitution ..." is last. No words added. "manually review" had no object; he answered "we review whether the
  coding position has changed", so "manually review" moved from the end of the last
  sentence to replace "check" in "We can then check whether ...". Pointed out and not
  answered: "coding position" is narrower than the c. position, reference and alt he
  described on 2026-12-09, and "re-generate" keeps its hyphen as typed.]
- **B16, last 2 sentences (as typed, 2026-12-11):** We can then check if the coding position
  has changed, and flag it for manual review [Swapped in for "We can then manually review
  whether the coding position has changed. We only use version substitution where we have
  something to check against." "coding position" stays, he was told it is narrower than c.
  position, reference and alt.]
- **B16, a leading sentence (as typed, 2026-12-11):** It is best to do this when you have
  something to check against. [Put in before "In Shariant, variants are lifted over". Told
  him "this" follows a sentence that ends on the genome mismatch warning and
  `ChainedSeqFetcher`, so it does not clearly point at version substitution.]
- **B16, the check sentence (as typed, 2026-12-11):** We can then check if the coding position
  or reference base has changed, flagging potential substition problems for manual review
  [Swapped in for "We can then check if the coding position has changed, and flag it for
  manual review", typo fixed. He said "do this" in the leading sentence means both
  substitutions of the paragraph's first sentence: re-generating the c.HGVS checks both, a
  version substitution moves the coding position and a sequence difference changes the
  reference base.]

### D5. Closing: what cdot makes possible

- **One-line point:** your call. Possibly: pooled clinical histories like Shariant become
  usable, safely.
- **Opens with:** safe by default: unambiguous cleaning is automatic, heuristics (adjacent
  version, canonical transcript) are opt-in and reported as an `HGVSFix`. One clause; Methods
  already explains it.
- **Lands on:** the implication.
- **Must keep:** nothing.
- **Your version:** (as typed 2026-12-03, two passes; accepted version below)

  cdot came from solving our own problem of resolving as many HGVS strings as possible, including
  valid (legacy transcripts) and invalid user searches. We have built this into a standalone open
  source project at <github> released under the MIT licence so that the community can build upon
  our efforts.

  He asked first whether the paper says it is open source, MIT and on GitHub: only the
  abstract's Availability block did, so it went here. `<github>` filled with the repository
  URL. Feedback given: "valid (legacy transcripts) and invalid user searches" reads as if the
  valid strings were also user searches.

  (typed 2026-12-03, replacing that clause) including valid strings from legacy data using
  obsolete transcripts, and invalid strings from user searches.

- **Accepted (2026-12-03):**

  cdot came from solving our own problem of resolving as many HGVS strings as possible, including
  valid strings from legacy data using obsolete transcripts, and invalid strings from user
  searches. We have built this into a standalone open source project at
  https://github.com/SACGF/cdot released under the MIT licence so that the community can build
  upon our efforts.

- **Formality pass, first sentence (as typed, 2026-12-08, with "..." for the words kept):**
  "cdot arose from... using historical transcripts" [Swapped in: "arose" for "came",
  "historical" for "obsolete".]
- **Formality pass, last sentence (as typed, 2026-12-08, with "..." for the words kept):** "We
  have built an open source...." [Swapped in for "We have built this into a standalone open
  source"; the rest of the sentence kept.]

**Discussion subheadings removed (2026-12-08).** The `## D1:` to `## D5:` headings were
Claude's words. He said to remove them if a Discussion does not usually have subheadings. The
Bioinformatics author guidelines give no rule on headings, and of 4 recent Bioinformatics
software papers read (PMC12208055, PMC12034383, PMC12202049, PMC11904302) none had Discussion
subheadings (one had a Discussion section, 3 had none). 2 of the 4 had Results subheadings,
numbered by the journal (2.1, 3.1). The D1 to D5 labels remain in this outline only.

---
- **Outside HGVS and AI agents (as typed, 2026-12-11):** While initially intended for HGVS,
  the JSON format is also suitable for general use in gene/transcript coordinates. Our REST
  server hosts API documentation and llms.txt, to make it more accessible for AI agents. We
  gave Claude Opus 5.5 the prompt "Using cdotlib.org, please provide the coordinates for
  GATA2 (MANE transcript) in GRCh37 and GRCh38" and it produced the correct answer, checked
  against RefSeq's site. [Put in the last Discussion paragraph after "There are 3 Rust
  projects that use the JSON data." The trial was run on 2026-12-11: a new Claude Opus 5.5
  agent in Claude Code (shell access, no other context) was given exactly that prompt, with
  cdotlib.org on data 0.2.39. It answered in 28 seconds and 7 tool calls: `NM_032638.5`,
  `NC_000003.11` 128,198,270 to 128,212,044 on GRCh37 and `NC_000003.12` 128,479,427 to
  128,493,201 on GRCh38, minus strand, with the 6 exons and the genomic CDS range. All of
  these equal the NCBI Datasets API (gene 2624 product report, GRCh38) and the UCSC
  `ncbiRefSeq` track (hg19 and hg38). One detail it added was wrong by 1: it gave the CDS
  start as transcript position 348 (cdot's 0-based `start_codon`; NCBI has 349 to 1791).
  The MANE endpoint returns nothing for GRCh37 (the tag is on GRCh38), so it had to take
  the accession from GRCh38 and look it up. One run, not a measurement.]
- **The prompt (as typed, 2026-12-11):** "Using cdotlib.org, please provide the coordinates of
  GATA2 in GRCh38?" [Swapped in for the MANE transcript prompt, so the NCBI gene page's
  location line is the check: `NC_000003.12 (128479422..128493201, complement)`, which he
  looked up. Runs of this prompt on a new Claude Opus 5.5 agent in Claude Code, 2026-12-11:
  (1) before cdot_rest#41, on data 0.2.39, it gave cdot's 0-based start 128,479,421 as the
  answer and only guessed at the 1-based range, because the server's docs did not give the
  convention; (2) after #41 was deployed with data 0.2.40, it gave the stored values, said
  they are 0-based half-open and gave "chr3:128,479,422-128,493,201" as the 1-based form
  NCBI writes, in 11 seconds and 3 tool calls. Run 2 is the one the sentence describes.]
- **The date (as typed, 2026-12-11):** "We gave Claude Opus 5.5 (December 2026)" [Put in.
  The sentence stays "We gave Claude Opus 5.5 ... the prompt": he entered the prompt in the
  chat interface on 2026-12-11, first with Fable and then with Opus 5.5 (the model the
  sentence names). Opus 5.5 gave the stored start 128,479,421 and stop 128,493,201 on
  `NC_000003.12`, minus strand, said the API is 0-based with an exclusive end and gave
  chr3:128,479,422-128,493,201 as the 1-based form, from `/gene/GATA2`. So it does not
  depend on Claude Code.]

# Abstract (do last)

**Done 2026-12-07.** A1 and A2 are in `abstract.md` in his words, cut for length by cutting
only (he approved the list): 160 + 142 words, from 183 + 184. Cut: "(coding)", the release
name, "historical" before ClinVar records, "Often c. HGVS were the only coordinates available,
so", "and blocked by our firewall", "searching for HGVS on our site", "(a first for Python HGVS
libraries)", "across the internet", "Over the internet,", "or 5,738x using batch prefetch",
"used in our production systems", the rescued-strings parenthesis, and the sentence on 8.4M
substitutions. The entries below keep the uncut versions. Offered and not taken: cutting the
deployment sentence, "and data source", and the version substitution sentence.

**Cut again the same day to 74 + 94 = 168 words**, after he pasted the author guidelines ("A
maximum of 150 words is recommended"). Cutting only, his approved list: "typically",
"(NM_000492.3)", "with their releases containing only the current versions, for instance",
"Thus over time,", the two Shariant sentences, "holding less than half of RefSeq transcript
versions that we could find,", the deployment sentence, "and data source", the list after "as
possible", "including for T2T-CHM13v2.0", the local speed sentence, ", and benchmarked against
a private corpus of 32,671 HGVS search strings", and the version substitution sentence. At his
request the 74.7% moved from the Motivation into the Results ClinVar sentence as a
parenthesis chopped from his own sentence: "(74.7% using versions that are no longer
current)". `historical.oldest_classification_years` and `literature.shariant_n_labs` are no
longer cited from the abstract.

*Corrections (as typed, 2026-12-07):* Just cut "over time". Change to "Cleaning invalid
strings, we were able to".

### A1. Motivation

- **Beats:** Shariant pools lab classifications against whatever version each lab used.
  Making it usable means resolving as many real-world strings as possible, including
  malformed ones and old versions. UTA means either a local PostgreSQL or a slow,
  often-firewalled public server, has ~N alignments (December 2024 release), limited history,
  no Ensembl. Churn (agreed 2026-12-07): only N% of RefSeq GRCh38 transcript versions are in
  the latest RefSeq release.
- **Must keep:** `coverage.uta_count`, `coverage.refseq_grch38_latest_pct`; `[@Tudini2022]`.
- **Your version (as typed, 2026-12-07):** Clinical labs typically report variants using HGVS
  c. (coding) strings, which use a transcript version (NM_000492.3) as the reference sequence.
  RefSeq/Ensembl create new transcript versions over time, with their releases containing only
  the current versions, for instance 66% of RefSeq GRCh38 transcript versions are not present
  in the latest release RS_2026_11. Thus over time, a large proportion of historical clinical
  data becomes stored against legacy transcripts - 74.7% of historical ClinVar records were
  submitted using non-current versions.

  Our team works on the Australian Genomics project Shariant, which collects clinical variants
  from 18 Australian clinical labs, including historical data up to 15 years old. Often c.
  HGVS were the only coordinates available, so resolving legacy HGVS became critical to the
  project. We found existing transcript resources such as Universal Transcript Archive were
  incomplete, holding less than half of RefSeq transcript versions, and lacking Ensembl. Local
  installation was difficult, and using the public server was slow and blocked by our
  firewall. We also noticed users searching for HGVS on our site were often using invalid
  HGVS.
  *Correction (as typed, 2026-12-07):* 74.7% of historical ClinVar records were submitted
  using versions that are no longer current
  *Correction (as typed, 2026-12-07):* half of RefSeq transcript versions than we could find
  then "that we could find". When this goes into `abstract.md`, add a claim to
  `abstract.claims.toml`: `coverage.uta_count < 0.5 * (coverage.refseq_grch37_count +
  coverage.refseq_grch38_count)`, which is 42% now.
- **Accepted 2026-12-07 (your words, numbers as facts, nothing cut).** "(UTA)" inserted at
  his request; delete it if A2 does not use the abbreviation.

  Clinical labs typically report variants using HGVS c. (coding) strings, which use a
  transcript version (NM_000492.3) as the reference sequence. RefSeq/Ensembl create new
  transcript versions over time, with their releases containing only the current versions,
  for instance {{ (100 - coverage.refseq_grch38_latest_pct) | dp(0) }}% of RefSeq GRCh38
  transcript versions are not present in the latest release
  {{ coverage.refseq_grch38_latest_release }}. Thus over time, a large proportion of
  historical clinical data becomes stored against legacy transcripts -
  {{ clinvar_submitted.version_not_current_pct | pct(1) }} of historical ClinVar records were
  submitted using versions that are no longer current.

  Our team works on the Australian Genomics project Shariant, which collects clinical variants
  from {{ literature.shariant_n_labs }} Australian clinical labs, including historical data up
  to {{ historical.oldest_classification_years }} years old. Often c. HGVS were the only coordinates available, so resolving legacy HGVS
  became critical to the project. We found existing transcript resources such as Universal
  Transcript Archive (UTA) were incomplete, holding less than half of RefSeq transcript versions that
  we could find, and lacking Ensembl. Local installation was difficult, and using the public server was slow
  and blocked by our firewall. We also noticed users searching for HGVS on our site were often
  using invalid HGVS.

- **Formality pass, second sentence (as typed, 2026-12-08):** RefSeq/Ensembl create new
  transcript versions, leading to replacement over time. For instance, 66% of RefSeq GRCh38
  transcript versions are not present in the latest release. [Swapped in as typed, the 66%
  as the fact expression.]
- **Formality pass, sentence after it (as typed, 2026-12-08):** A large proportion of
  historical clinical data is recorded against legacy transcripts. [Swapped in as typed.]
- **Formality pass, UTA sentence (as typed, 2026-12-08):** Existing transcript resources
  such as the Universal Transcript Archive (UTA) were incomplete, and lacking Ensembl
  transcripts. [Swapped in as typed.]
- **Formality pass, last Motivation sentence (as typed, 2026-12-08):** "User searched for
  invalid HGVS strings" [Swapped in for "We also noticed users were often using invalid
  HGVS.", in the same place, with "Users" for "User" and a full stop.]
  Moved the same day to its own paragraph at the end of the Motivation, at his request: it
  is a separate problem from the UTA one.
  Retyped the same day, after he said the Motivation is the place for the story: Users
  searching for variants often entered invalid HGVS strings. We could often tell what they
  intended, and wanted to redirect them to the correct results. [Swapped in as typed.]

### A2. Results

- **Beats:** N alignments, RefSeq + Ensembl, three builds (first T2T for the Python
  libraries), JSON.gz or REST, no database. ClinVar submitted strings (X% non-current): cdot X%
  vs UTA X%. ~N HGVS/s in memory, Nx local UTA. REST orders of magnitude faster than public
  UTA. Cleaning: add the R4a rescue figure. Opt-in substitution only when the safety check
  passes.
- **Must keep:** `coverage.total_count`, `clinvar_submitted.version_not_current_pct`,
  `clinvar_submitted.cdot_resolved_pct`, `clinvar_submitted.uta_resolved_pct`,
  `benchmark.cdot_local_tps`, `benchmark.cdot_local_vs_uta_local_ratio`,
  `benchmark.cdot_rest_vs_uta_remote_ratio`. *Checked:* "with no database required", "cdot
  reproduced ClinVar's genomic coordinate for … versus … for UTA".
- **Your version (as typed, 2026-12-07):** We introduce cdot, an open source project and data
  source that complements existing HGVS libraries in support of the goal of resolving as many
  HGVS as possible: providing transcript versions, fixing malformed strings and substituting
  versions.

  We provide 1.9M transcript/genome alignments (6.5x UTA) including for T2T-CHM13v2.0 (a first
  for Python libraries). We validate against 3.2M historical ClinVar HGVS submissions, cdot
  matches ClinVar's coordinate 99.3% vs UTA's 81.9%.

  Data can be loaded from a single gzipped JSON file or via a REST API across the internet.
  Our performance is 741 HGVS/s from local JSON, 4x as fast as local UTA. Over the internet,
  cdot REST is 831x faster than public UTA or 5,738x using batch prefetch.

  We clean invalid strings, and benchmark against a private corpus of 32,671 HGVS search
  strings used in our production systems. We were able to improve parsing from 91.7% to 97.3%
  (rescuing 1,828 additional strings - 67% of those that failed).

  To resolve transcript versions unavailable in a build, we allow opt-in version substitution
  with structure checks. Of the 8.4M where the check passed, none changed coordinates.
  *Correction (as typed, 2026-12-07):* "resolving as many HGVS strings as possible"
  *Correction (as typed, 2026-12-07):* A first for Python HGVS libraries.
- **In `abstract.md` since 2026-12-07, with A1, not yet cut for length (183 + 184 words).
  Draft (your words, numbers as facts, minimal fixes he asked Claude to make).**
  The fixes: measurements put in past tense (validated, matched, was, was, benchmarked; what
  the software is or does stays present), the ClinVar sentence split at its comma with "for"
  added before the percentage, "substitutions" added after 8.4M, and the spaced hyphen before
  67% made a comma. He typed 1.9M and 6.5x, the
  counts before Ensembl T2T was added; the facts render 2.2M and 7.3x.

  We introduce cdot, an open source project and data source that complements existing HGVS
  libraries in support of the goal of resolving as many HGVS strings as possible: providing
  transcript versions, fixing malformed strings and substituting versions.

  We provide {{ (coverage.total_count / 1e6) | dp(1) }}M transcript/genome alignments
  ({{ coverage.improvement_fold | dp(1) }}x UTA) including for T2T-CHM13v2.0 (a first for
  Python HGVS libraries). We validated against {{ (clinvar_submitted.full_n / 1e6) | dp(1) }}M
  historical ClinVar HGVS submissions. cdot matched ClinVar's coordinate for
  {{ clinvar_submitted.cdot_resolved_pct | pct(1) }} vs UTA's
  {{ clinvar_submitted.uta_resolved_pct | pct(1) }}.

  Data can be loaded from a single gzipped JSON file or via a REST API across the internet.
  Our performance was {{ benchmark.cdot_local_tps | int }} HGVS/s from local JSON,
  {{ benchmark.cdot_local_vs_uta_local_ratio | dp(0) }}x as fast as local UTA. Over the
  internet, cdot REST was {{ benchmark.cdot_rest_vs_uta_remote_ratio | int }}x faster than
  public UTA or {{ benchmark.cdot_rest_prefetch_vs_uta_remote_ratio | int | commas }}x using
  batch prefetch.

  We clean invalid strings, and benchmarked against a private corpus of
  {{ cleaning_corpus.corpus_n | commas }} HGVS search strings used in our production systems.
  We were able to improve parsing from {{ cleaning_corpus.as_submitted_pct | pct(1) }} to
  {{ cleaning_corpus.after_pct | pct(1) }} (rescuing {{ cleaning_corpus.rescued | commas }}
  additional strings, {{ cleaning_corpus.rescued_share_pct | pct(0) }} of those that
  failed).

  To resolve transcript versions unavailable in a build, we allow opt-in version substitution
  with structure checks. Of the
  {{ (version_safety_validation.n_safe_substitutions / 1e6) | dp(1) }}M substitutions
  where the check passed, none changed coordinates.

- **Formality pass, first sentence (as typed, 2026-12-08):** We introduce cdot, an open
  source project that complements existing HGVS libraries with the goal of resolving as many
  HGVS strings as possible. [Swapped in as typed: "with" for "in support of".]
- **Formality pass, alignments and ClinVar sentences (as typed, 2026-12-08):** We provide 2.2M
  transcript/genome alignments (7.3x UTA). We validated this by performing c. HGVS to genomic
  coordinate conversion against 3.2M historical ClinVar HGVS submissions (74.7% using versions
  that are no longer current). cdot matched ClinVar for 99.3% vs UTA's 81.9%. [Swapped in as
  typed, numbers as facts. The claim quote in `abstract.claims.toml` was updated.]
- **Formality pass, REST sentence (as typed, 2026-12-08):** cdot REST was 830x faster than
  the public UTA database. [Swapped in as typed; claim quote updated.]
- **Formality pass, cleaning sentence (as typed, 2026-12-08):** After cleaning invalid
  strings, improve parsing from 91.7% to 97.3%. [As typed it has no subject. Swapped in as
  "After cleaning invalid strings, parsing improved from ...": his words reordered and
  "improve" put in the past tense. Pointed out to him.]
- **Cuts for length (2026-12-09), proposed by Claude and accepted by him, cuts only:** from
  the Motivation, "RefSeq/Ensembl create new transcript versions, leading to replacement
  over time. For instance, 66% of RefSeq GRCh38 transcript versions are not present in the
  latest release." and the second "often" ("We could often tell"); from the Results,
  "existing" (HGVS libraries), "by performing c. HGVS to genomic coordinate conversion",
  "HGVS" (ClinVar HGVS submissions), "that are" (no longer current), "single gzipped" and
  "database". The two parts went from 193 words to 152.

**Abstract edits, 2026-12-11 (as typed).**

- UTA sentence: "are incomplete, and Ensembl Transcripts lack versions and only support
  GRCh37" ["Transcripts" lowercased.]
- Last Motivation paragraph, on tense: "But the motivation was in the past, now it's solved.
  Eg now we do direct them to correct results" [Left as it was: what is still true of the
  world is present, his own story is past.]
- Alignments sentence: "We provide 2.3M transcript/genome alignm35 RefSeq GFF3, 41 Ensembl
  GTFs (X Gb total), which is 5.8x the size of UTA", then "just leave out the gb I guess"
  ["alignm35" read as "alignments from 35". The 2 counts are sums of the
  `sources.*_releases` facts.]
- REST sentence: "2 orders of magnitude?" [Swapped in for "983x".]
- "make the first 2 cuts" ["an open-source project that" is now "which", and "Data can be
  loaded from a JSON file or via a REST API." is cut.]

**Abstract, notes from the printed copy, 2026-12-11 (as typed or dictated).**

- First sentence: "HGVS c. strings" to "c.HGVS strings" [Swapped.]
- UTA sentence: end at "incomplete" [Cut ", and Ensembl transcripts lack versions and only
  support GRCh37". He was told the clause read as a statement about Ensembl, which is true
  only of Ensembl transcripts as stored in UTA, as the Introduction says.]
- First Results sentence: "which complements existing HGVS libraries by providing them with
  more transcript versions, and cleaning invalid HGVS strings" [In for "which complements
  HGVS libraries with the goal of resolving as many HGVS strings as possible", which
  repeated the title.]
- Cleaning sentence: "After cleaning free text HGVS entered by users in a search box,
  parsing improved from 91.7% to 97.3%." [In, the 2 numbers as facts. On "often" in the
  Motivation against 8.3% failing: "Often is a lot when they search tens of thousands of
  times". Left.]

**Introduction, notes from the printed copy, 2026-12-11 (as dictated).**

- "(lack of data)" to "transcript versions unavailable" [Swapped.]
- Shariant sentence: "just say different labs" [Cut "across Australia" and the "the" before
  "different labs".]

**Results, notes from the printed copy, 2026-12-11 (as typed).**

- Churn sentence: "many releases since 2014" [In, the year as
  `sources.grch38_first_release_year`. He recalled 13 years, which is the age of the
  assembly (December 2013). The first GRCh38 annotation cdot holds is RefSeq Annotation
  Release 106 of 3 February 2014, and Ensembl's oldest here is release 81 of 2015.]

- Results: the 2 "[private data]" markers and the "(Private data; frozen constants.)" line
  under Table 3 are cut at his request. The supplement keeps its marker.

**Discussion, notes from the printed copy, 2026-12-11 (as typed).**

- D1: "a substantial fraction could not easily be resolved" [In for "a fraction were
  previously unresolvable". "significant" was not used: it reads as a statistical claim.]

- Limitations, future work: "errors on affected bases, rather than the whole transcript as
  we do now." [In. He was told the data records that a RefSeq transcript differs from the
  genome and by how much, not where (#283), so the seqfetcher warns or raises for the whole
  transcript, and that the default is a warning.]

- The agent prompt: the question mark is dropped at his request ("Using cdotlib.org, please
  provide the coordinates of GATA2 in GRCh38"). Run again without it on 2026-12-11, on a new
  Claude Opus 5.5 agent in Claude Code with no other context, cdotlib.org on data 0.2.40:
  `NC_000003.12`, start 128,479,421, stop 128,493,201, minus strand, said the start is
  0-based and gave chr3:128,479,422-128,493,201 as the 1-based form, from `/gene/GATA2`, in
  11 seconds and 2 tool calls. That is NCBI's `NC_000003.12 (128479422..128493201,
  complement)`. He then entered it in the chat interface without the question mark: "I had
  the chatbot do it, it worked fine."

**Leftovers, 2026-12-11 (as typed).**

- Methods, the substitution check: "original and substituted" [In: "ensures the original
  and substituted transcript versions have".]
- Introduction, Mutalyzer: "had errors that could be fixed, and 41% had errors that could
  not be" [In, with "reports" and "its" for "report" and "their". He was told Lefter 2021
  says an error was identified in the 41%, not that a fix was tried.]
- Methods, Evaluation: "drop the 2nd one" [Cut "We cannot provide this as it is private
  clinical data."]
- Methods, String cleaning: "conversion that requires transcripts and a genome build is"
  [In.]

## Review edits of 2026-12-12

What the author typed or agreed while answering the review of 2026-12-11. Everything else
applied that day was a cut, a move or a word swap he approved (`todo.md` had the list).

- **Abstract, Motivation, as typed:** "of our production systems" inserted after "Users".
  "often" changed to "regularly" (his word). "RefSeq GFF3," changed to "RefSeq GFF3s and".
  Review item 3, 2026-12-12: "2 orders of magnitude" to the measured multiplier as a
  fact, "{n}x" (he first said "about 1000 times", then "just use the actual multiplier").
- **Introduction, as typed:** "We found {{ adoption.n_interface_implementers }} public GitHub
  repositories via a search, so this is a lower bound." And, replacing the list item "and
  converting between different genome builds": "Shariant needed to lift over
  classifications between builds then re-generate the c.HGVS." Word changes he agreed:
  "often" to "regularly", "historical RefSeq transcripts" to "legacy", "T2T" to
  "T2T-CHM13v2.0 (T2T)" at first mention, "(Table 2)" cut. Review item 4, as typed on
  2026-12-12, after "(opt-in and flagged).": "We evaluate version substitution safety and
  our flag's performance by substituting all adjascent versions, and recording whether
  coordinates change." ("adjascent" spelt "adjacent"; "all" cut because the test is of a
  sample of 12,000 transcripts per consortium; "adjacent" to "consecutive" at his word.)
  "collecting as many historical transcript versions" to "legacy", the word agreed for the
  motivation.
- **Methods, Access and client libraries, as typed:** "cdot data records if
  transcript/genome mismatches from the original GTF/GFF. FastaSeqFetcher gives a warning on
  first use of this transcript by default, which can be configured by the user to raise an
  error. If used in ChainedSeqFetcher, this will cause the next SeqFetcher (if available) to
  be used." (class names put in code format).
- **Methods, Evaluation:** split into an opener and 4 paragraphs in the order of Results,
  his sentences moved. As typed: "ClinVar 2026-10 (GRCh38 coordinate version)" for "ClinVar
  GRCh38 version 2026-10", and the new last sentence of the cleaning paragraph, "We measure
  only whether the HGVS could be parsed without error, as there was no correct coordinate to
  validate against." Moved in from Results: the "preferred name" sentence and the Shariant
  size parenthetical. Cut: "and private data". Inserted as typed on 2026-12-12 (review
  item 1): "(without cleaning or version substitution)" after "We scored converting
  c.HGVS". The versions sentence ("We used cdot code version ...") moved up to the opener
  so it covers every comparison, with "latest" inserted before "UTA" as he gave it ("latest
  UTA uta_2024..."), and "(GRCh38)" cut from its end at his word. Results (Transcript
  coverage), as typed: "in the latest 2024 UTA release".
- **Methods, Evaluation, performance paragraph (review item 3), as typed on 2026-12-12**,
  over 3 turns, numbers as facts: "For the internet servers, the round trip between client
  and server takes part of the time, and will vary based on location. The client and
  cdotlib.org are in the ARDC Nectar Research Cloud in Adelaide (routed through Cloudflare),
  while UTA is in AWS us-west-2 in San Francisco." ("in San Francisco" cut at his word:
  us-west-2 is Oregon.) "For UTA, {0.56} s of ~{12.5} s per HGVS ({4%}) is round trip, so a
  closer server would be marginally faster. The cdot REST server is so fast that even in the
  same data centre the network accounts for 71% of the time (xms of yms), so individual
  calls would be much slower from the other side of the world. Batch requests require fewer
  network trips, so we estimate they would only be 20% slower". Then retyped: "Even with
  client and cdot REST server in the same city, the network accounts for x%..." for "The
  cdot REST server is so fast that even in the same data centre the network accounts for".
- **Methods, Version substitution (review item 4), 2026-12-12:** "believe we are the first
  to" cut at his word, leaving "We quantify the safety of this at scale, and propose checks
  to reduce the risk of doing so." It stays in Methods. A literature search found no earlier
  measurement, but the priority claim was not worth defending.
- **Methods, String cleaning and Version substitution:** `fix_hgvs()` to
  `clean_hgvs_with_transcripts()` (the function is renamed in cdot 0.2.42, #318).
- **Results, Transcript coverage, as typed:** "cdot has 2,258,107 total alignments compared
  to 391,352 in the 2024 UTA release, 5.8 times as many. Only counting RefSeq GRCh37 and
  GRCh38, cdot provides 744,570 compared to UTA with 391,352, 1.9x as many." (numbers are
  facts). Table 1: column "Alignments", caption "cdot alignments by source/build".
- **Results, ClinVar:** cut ", including the original c.HGVS and transcript provided by the
  lab at submission time"; "historical transcript versions used" to "non-current".
- **Results, Throughput:** "similar speeds to" replaced by "{{ benchmark.rest_prefetch_vs_local_pct }}
  of the throughput of" (his words: "say something like 80% of the throughput of local",
  with the percent as a fact).
  Review item 3, as typed on 2026-12-12: "A local cdot JSON file containing all,
  {total_count_fact} RefSeq GRCh38 transcript versions (77.1MB on disk) took 6.1 seconds to
  initially load, taking up 2.55GB of memory." (numbers as facts, the count is
  `coverage.refseq_grch38_count`, which is counted on the file the benchmark loads).
- **Results, Version substitution (review item 4), as typed on 2026-12-12:** "The version
  substitution safety check (Methods) identified all coordinates that moved, with a 0.03%
  false positive rate for RefSeq and 1% for Ensembl" (percentages as facts), for "The
  version substitution safety check (Methods) caught all that moved."
- **Results, String cleaning, as typed:** "(which we tuned our own tool to fix, so it scores
  100%)"; "In the unfair comparison" to "In an unfair comparison".
- **Discussion, as typed:** "It is best to only perform these unsafe operations when you can
  validate the output." The last paragraph split in 2, the general-use paragraph first so
  the paper ends on adoption. The Claude prompt sentence and the Shariant liftover sentence
  stay as they are (the liftover is in genomic coordinates, which is why there is something
  to compare against).


## Introduction edits of 2026-12-14 (data 0.2.41: cdot's own splign alignments, UTA's alignments)

UTA does not compute its own alignments: its build parses NCBI's GFF `cDNA_match` rows
(`sbin/uta-extract` in biocommons/uta), plus Ensembl `genebuild` and old UCSC `blat`
alignments; it ran splign itself only for `splign-manual` (15 exon sets in uta_20241220).
Releases are manual (README "UTA update procedure", biocommons/uta#261) and each load reads
only the current GFF of each assembly. The 2 Introduction sentences that said UTA performs
its own alignments were wrong.

- **I2a (paragraph 4), as typed, replacing "This works by performing its own
  transcript-to-genome alignments and storing them in a Postgres database.":**
  "The default implementation of the biocommons HGVS data provider is UTA, the Universal
  Transcript Archive [@Hart2020], which stores its transcript version alignments in a
  Postgres database. Adding new transcripts is a complex manual process that typically only
  ingests one new release at a time, so some historical releases are not present."
- **I2b (paragraph 5), 2026-12-14:** cut at his word: "Performing its own alignments means
  that the process is lengthy and complex, and many legacy RefSeq transcripts are missing."
- **New paragraphs after I2b (why versions lack official alignments, why labs want them,
  aligning them), as typed on 2026-12-14, with his edits of the same day:**
  - "There are many transcript versions which have no official alignments released for a
    genome build. RefSeq and Ensembl only provide new transcript version alignments to the
    current builds (GRCh37 stopped receiving updates in {year}), and many older ones that
    were obsolete before newer builds were never aligned there. NCBI released a historical
    alignments file (RS_2024_08) which cdot uses, but it is incomplete. Some RefSeq
    transcript versions are also only placed on patch / alt scaffolds where they have the
    best alignments, but not to the transcript's locus on the main chromosomal contigs."
    ({year} is `sources.refseq_grch37_last_release_year`, RefSeq 105.20220307.)
  - "Labs may have a need for these alignments, for instance to use the same transcript after
    a liftover, or resolve historical c.HGVS from one build onto another. A small fraction
    ({pairs}, {pct}) of ClinVar submissions were against transcript version/genome build
    combinations with no official release." (`clinvar_submitted.n_no_official_alignment`,
    `no_official_alignment_pct`.)
  - "VariantValidator extends UTA and adds their own transcripts to create VVTA. cdot uses
    the official alignments where available, then aligns those that don't exist on a build
    or on the main chromosomal contigs with splign." ("VVUTA" to "VVTA", "add" to "adds",
    `[@Freeman2018]` and `[@Kapustin2008]` added.)
- **Same paragraphs, his edits later on 2026-12-14:** "(GRCh37 stopped receiving updates in
  {year})" replaced by his "The last GRCh37 alignments from RefSeq were in X and Ensembl in
  Y." (X `sources.refseq_grch37_last_release_year`, 2022, RefSeq 105.20220307; Y
  `sources.ensembl_grch37_last_release_year`, 2016, Ensembl 87), placed after the "many older
  ones" sentence, which he kept. The VariantValidator sentence is now his: "VariantValidator
  extends UTA and adds an extra {1754} alignments. These were transcript versions that NCBI
  only placed on a scaffold and VV aligned to the chromosomes." ("VV" written out;
  `[@Freeman2018]` not repeated, it is cited at first mention in the paragraph on the
  libraries; the count is `coverage.vvta_scaffold_only_chrom_count`: versions whose only
  official GRCh38 alignments are on a scaffold, that VVTA aligns to a chromosome and UTA
  does not, 1,754 on data 0.2.40 and 0.2.41.)

## Methods edits of 2026-12-14 (data 0.2.41: no UTA source)

- **M1 (Data sources and generation), as typed:** "We also download UTA, which, as it
  computes its own alignments, has a few accessions that were never in any of the official
  releases." replaced by "We also produce our own alignments to genome builds or main
  chromosomes that were never in the official releases." The loading-order sentence
  ("The individual cdot files are loaded with UTA first ... such as alignment gaps.")
  replaced by "The merged historical cdot releases are created using our alignments first,
  then official releases chronologically, so official and more recent releases will
  overwrite any custom or older alignments." ("release" to "releases".)
  Then, at his request, the dropped reason joined back on from his old sentence: "... any
  custom or older alignments with a newer copy, which contains corrections or new
  information such as alignment gaps." ("with" is the join word.)
- **I4 (cdot paragraph), as typed:** "cdot reads the official GFF or GTF releases from
  RefSeq and Ensembl, and then converts them into ..." now "... from RefSeq and Ensembl as
  well as produces additional alignments with splign, then converts them into ..." (he
  typed "produce" and "convert"; made to agree with "cdot reads").
- **R1a (Transcript coverage), as typed:** "This gain comes from ingesting every archived
  RefSeq release, bringing in Ensembl transcript versions (UTA only has unversioned Ensembl
  transcripts), and systematically performing our own alignments for transcript version /
  build combinations that were not officially released." (closing parenthesis added after
  "transcripts").
- **Abstract, Availability, as typed:** "Data files (JSON.gz) are published under CC0 on the
  GitHub releases page" (#333; "MIT licence" stays, for the code).
- **M5 (sequence paragraph), as typed:** "cdot data records if transcript/genome mismatches
  from the original GTF/GFF or our own splign alignments." (splign alignments write the same
  `genome_mismatch` record, `alignment_stats` in `splign_alignments.py`).
- **R1a, new sentence after the "gain" sentence, as typed:** "UTA and VVTA also produce some
  of their own alignments, comparing against cdot's exon/gaps UTA's {num} alignments agree
  x% of the time, VVTA's {num2} alignments agree y%." (`splign_comparison.n_uta_compared`,
  `uta_agree_pct`, `n_vvta_compared`, `vvta_agree_pct`: identical exons and gaps.)
- **D4 (limitations), as typed, placed after the "Version substitution is off by default"
  sentence:** "Performing our own alignments involves a number of choices and thresholds,
  and there is no way to be certain of the right answer. If users wish to only use official
  alignments they can pass `official_alignments_only=True` (default False - use cdot's own
  alignments)." ("involve" to "involves", `official_only` to the real option name.)
- **Methods, performance paragraph, as typed on 2026-12-14 (night):** "We did not benchmark VVTA
  performance as it is the same Postgres database, with some extra alignments." (after "... and
  the UTA local."). Abstract: "and VVTA {fact}" added to the accuracy sentence, then "VVTA" to
  "VariantValidator's VVTA" at his request. Results ClinVar parentheses: "VVTA: {fact}" added
  to both, his OK.
- Introduction: "VariantValidator extends UTA (VVTA) and ..." and Methods versions sentence
  "... latest UTA {uta} and VVTA {vvta_version}.", both as suggested, his OK (2026-12-14 night); "and latest UTA" to ", latest UTA".
- Results, Shariant sentence: "... vs UTA {uta} and VVTA {historical.vvta_resolved_pct}", the
  abstract's form, his OK (2026-12-14 night).
- Methods, merge order, as typed (2026-12-14 night): "using our alignments first, NCBI's archived
  knownrefseq_alignments files, then official releases chronologically".
- Introduction, as typed (2026-12-14 night): "NCBI released historical alignments (RS_2024_08)
  and daily knownrefseq_alignments until 2024" in place of "NCBI released a historical alignments
  file (RS_2024_08)"; kept ", which cdot uses, but they are incomplete" ("it is" to "they are"); "until 2024" to "until February 2024" at his request.

## Edits of 2026-12-15 (after the release)

- **R1a, comparison sentence:** UTA dropped (its "splign" rows are NCBI's alignments, not its
  own: the 108 compared were NCBI alignments UTA loaded in 2015 to 2018 and 2024 from files NCBI
  no longer publishes). Now, as typed: "VVTA also produces some of their own alignments,
  comparing against cdot's exon/gaps VVTA's {n} alignments agree {pct} of the time."
  (`splign_comparison.n_vvta_compared`, `vvta_agree_pct`; "produce" to "produces" at his
  request.) It stays after the RefSeq-only sentence.
- **R1a, RefSeq-only sentence:** "..., 2.6x as many" extended with VVTA in his wording, his OK:
  "..., and VVTA with {count}, {fold}x as many." (`coverage.vvta_refseq_grch37_grch38_count`,
  `refseq_grch37_grch38_vvta_fold`.)
- **Abstract, Motivation, as typed:** "Existing transcript resources such as the Universal
  Transcript Archive (UTA) and VariantValidator's VVTA are incomplete." The accuracy sentence's
  "VariantValidator's VVTA" back to "VVTA". "We could tell what they intended, and wanted to
  redirect them to the correct results." cut (abstract 149 words).
- **Table 1:** NCBI archived alignments and cdot (splign) are columns of the RefSeq rows (both
  RefSeq only), after "In latest release", renamed "Latest release / official releases" (his
  wording). The percentage stays out of the release alignments only. The snapshot counts are
  no longer given.
- **Table 1 caption:** "Each alignment is counted once, under the source it was taken from, so
  the NCBI archived and cdot (splign) columns only hold alignments missing from the official
  releases." added (AI text, at his request).

## Edits of 2026-12-15 (feedback on the print, one at a time)

- **Abstract, Motivation, sentence 2, as typed and joined to the old one:** "Transcripts are
  replaced over time, leaving a large proportion of historical clinical data recorded against
  legacy transcripts."
- **Introduction, UTA paragraph:** "... which means the performance is {uta_remote_s_per_hgvs}
  seconds per HGVS ({uta_remote_tps} HGVS/s)." (`uta_remote_s_per_hgvs` is 1 / the median.)
- **Introduction, Shariant paragraph, as typed:** "... dozens of different systems: multiple
  commercial and custom systems, as well as spreadsheets."
- **Introduction, "We aim to fix both" paragraph:** "We had to solve a number of problems
  including ..." cut whole; "available in all builds" to "officially released in all builds".
- **Introduction, VVTA paragraph (his OK on Claude's wording):** "VariantValidator extends UTA
  (VVTA) to {vvta total} alignments, including {vvta Ensembl GRCh38} versioned Ensembl GRCh38
  transcripts. VVTA uses UTA's schema, so it can be used with biocommons HGVS as a data provider,
  though like UTA it needs a local Postgres database. Of its alignments, {251} were transcript
  versions that NCBI only placed on a scaffold ..." (the old "adds an extra 251 alignments"
  understated VVTA).
- **Introduction, cdot paragraph:** "that allows us to collect all of the {total} versioned
  transcript alignments across ... genome builds [@Nurk2022]" cut; the T2T name and citation
  moved to Methods, Data sources ("T2T-CHM13v2.0 (T2T) [@Nurk2022]").
- **Introduction, last paragraph:** "ClinVar [@Landrum2025] {clinvar_version} VCV XML".
- **Methods, JSON format (his OK on Claude's wording of his draft):** "The schema remains the
  same for a single or multiple build file, except for having more entries in `genome_builds`."
- **Methods, Access:** "If used in `ChainedSeqFetcher`, this will cause the next `SeqFetcher`
  ... to be used." cut ("take the first that succeeds" covers it).
- **Methods, Evaluation, as typed:** "the network round trip to the server accounts for ...".
- **"private search corpus" everywhere** (Methods "production search corpus", Results
  "private real-world corpus", Discussion "Our private corpus of free-text HGVS strings from
  production searches" to "Our private search corpus of free-text HGVS strings").
- **Discussion, last paragraph, as typed:** "HGVS libraries require sources of transcript
  alignments, and transcript and DNA sequences, without which HGVS cannot be resolved. This was
  acutely felt by Ensembl transcript users." and, last sentence, "{Six} of {12} projects use
  cdot's Ensembl data, eg VarFish (Germany), showing cdot met a real need."
  (`adoption.n_ensembl_projects`, census note "Ensembl" section.)
- **Figure 1 caption, as typed** (bold "(B)", backticks and a final full stop added). The figure's
  UTA input box replaced by NCBI archived alignments and splign alignments.
- **Table 2 caption, as typed:** "Table 2. HGVS throughput by data provider: median
  (interquartile range, IQR) HGVS/s with {5} replicates of the identical {500}-pair ClinVar set,
  engine and sequence layer held constant (Methods). Public UTA uses first {25} pairs (measured on
  {date})".
- **Table 3 caption, as typed, with the dropped fact and the meaning of "rescued" added at his
  request:** "Table 3. HGVS string errors detected from private search corpus (N = {n}) by fix
  category ({7%} of searches had at least one fix). Last 2 columns count only rescued searches
  (those that parsed only after cleaning). Multiple fixes can be applied, so the counts add up to
  more than total."
- Supplement captions: rewritten by Claude for correctness (AI text, his OK).

## Edits of 2026-12-15 (web services, written against the final re-measure)

- **Methods, Evaluation, new 2 paragraphs after "The initial JSON load and HGVS resolution
  timings were recorded separately.", as typed:** "We also called public HGVS resolution REST
  services: VariantValidator, Mutalyzer and the ClinGen Allele Registry [@Pawliczek2018, bib
  entry added] on {date}. To test transcript version support and resolution accuracy, we sent a
  random sample of {n} historical ClinVar VCV XML records (c.HGVS as submitted by the lab) one
  request at a time, and scored ..." and "To benchmark performance, we sent the same first {25}
  pairs as public UTA ..." ("same", closing parentheses and backticks added with his OK). The
  Shariant "does not leave the lab" sentence from Claude's draft is not in it.
- **Results, Throughput, after the prefetch sentence, as typed:** "The public HGVS REST
  services ran at {mutalyzer_tps} (Mutalyzer) to {clingen_batch_tps} HGVS/s (ClinGen Allele
  Registry, one bulk request). We are using these services as a way for a user to resolve HGVS
  without local transcript data, but it is not a like for like comparison as they also perform
  validation, normalization and return other information." (The "..." filled with the range,
  slowest to fastest.)
- **Results, ClinVar historical test, after the VVTA parenthesis, as typed:** "On a random
  sample of {n} pairs, VariantValidator matched {vv}, the ClinGen Allele Registry {clingen} and
  Mutalyzer {mutalyzer}, with most of the failures being non-current versions (ClinGen: {x},
  Mutalyzer: {y})." ("VV" and "Clingen" written out.) He rejected the "ClinGen imports ClinVar,
  so an upper bound" point: ClinGen lacks many versions in his experience, and it answers an
  unknown version with "Unknown reference" whatever ClinVar sent it. cdot, UTA and VVTA are
  scored on the same sample (`web_services.sample_*`, `score_web_sample.py`), not cited yet.
- **Methods, web services, timing (Claude's wording, his OK):** "To benchmark performance, we
  timed each of the {1,000} requests above, reporting the median time per request, and sent
  batches (...) with {5} replicates of a different {75} pairs each. No pair was sent twice, so
  cached answers on the server did not inflate performance." (Timing changed to avoid
  server-side caches.)
- **Results, Throughput, after "... return other information." (Claude's wording, his OK):**
  "They also need a request for every HGVS, while cdot REST fetches each transcript once and
  resolves HGVS locally ({cdot_rest_requests_per_hgvs} requests per HGVS here, or a single
  request with prefetch)."
- **Table 2 caption, last sentence (Claude's wording, his OK):** "...; web services were timed on
  new pairs (Methods, measured on {date})."
- **Results, ClinVar web-services sentence (his OK):** "(cdot: {x}, UTA: {y}, VVTA: {z})" after
  "On a random sample of {n} pairs" (`web_services.sample_*_resolved_pct`, the same pairs).

## Edits of 2026-12-23 (sentences from the outside review, as typed)

- **R2a, new sentence after "almost all RefSeq)."**: "This is an end to end test of reading GTF/GFFs, converting to JSON then
  providing them to the biocommons hgvs library and ensuring we have the same result as NCBI."
- **R2b:** "cdot had all but 4 of the non-current transcript versions used" (was "100.0% of", which was rounded).
- **R3:** "network" deleted from "the network round trip to the server accounts for". The supplement says why the 83% is round trip.
- **I1b:** "had errors that they could not fix" (was "could not be").
- **M4:** "(before the variant)" added after "alignment gaps" (Claude's words, his OK).
- **Not changed:** the abstract stays at 174 words, Lansdon 2026 is not cited, the Discussion does not compare cdot with VVTA.
