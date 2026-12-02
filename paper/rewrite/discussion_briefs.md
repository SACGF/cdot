# Discussion briefs: one at a time

Five paragraphs. Each brief gives where it sits, the one-line point, the beats, and what not
to repeat. Discussion paragraphs interpret: refer back to Results ("R2b showed...") rather
than restating numbers, and don't add new results. Your words are only cut and joined.

`discussion.md` has the new shape, with the old AI wording cut down as placeholders.

Target: three to five sentences each, about 450 to 550 words in all. Main text is 3,362 of
5,000 words.

---

## D1. Two corpora, two failure modes

**Where you are:** first Discussion paragraph. Results showed coverage, accuracy, history,
speed, cleaning and version safety. This opens on what they mean together, answering the
Introduction's problem: resolving historical, messy HGVS like Shariant's.

**One-line point:** real-world HGVS fails in two ways depending on its source. Database
submissions are well-formed but cite old transcript versions; typed input has damaged
formatting. cdot handles both.

**Beats:**
- submissions (R2b): well-formed, fail on version age. Cleaning repaired only 1,468 of the
  3.2M submitted strings (0.05%), against 1,828 of 32,671 typed queries (5.6%). The numbers
  are in Supplementary Results; you can give the contrast without them
- typed input (R4a): fails on formatting, which cleaning fixes
- land on: you need both, history depth for submissions and cleaning for typed input

**Don't repeat:** the R2b and R4a percentages.

**Your text:** (accepted 2026-12-03)

Clinical high-throughput sequencing is in its second decade, and many labs are sitting on many
years of reports, with results stored against HGVS. It is important for auditing and data
sharing to be able to resolve these years later. These HGVS strings are almost all valid, but
due to legacy transcript versions, a fraction were previously unresolvable. cdot recovers nearly
all of them (Results R2). There are also invalid HGVS strings moving through labs, being copied
out of reports, or typed by hand. Our private free-text search for HGVS gives us real production
examples, allowing us to quantify the types of errors, and provide fixes to rescue a large
proportion of these (Results R4).

---

## D2. A general source of versioned alignments

**Where you are:** D1 said what fails and why. This says cdot is useful beyond this paper's
use, with evidence.

**One-line point:** others already use cdot as a general source of versioned alignments,
beyond Python and biocommons HGVS.

**Beats:**
- the data: RefSeq and Ensembl, GRCh37, GRCh38 and T2T, full history, JSON any language can
  read
- deployment (added 2026-12-03, his third "thing cdot does"; nowhere else in the
  Discussion): a file or an HTTPS call instead of a PostgreSQL server, so it works behind
  a firewall and without a sysadmin. We didn't measure ease of deployment, so the adoption
  below is the evidence for it
- GitHub search (20 November 2026): 12 projects outside our group use cdot, a lower bound
- 9 use the Python data providers, including MaveDB
- 3 are Rust and read cdot JSON directly with just a JSON parser: mehari (variant-effect
  annotator), hgvs-rs (a port of biocommons HGVS), ferro-hgvs (an independent HGVS parser)
- land on the Rust point: no Python needed

**Don't repeat:** the Introduction already names MaveDB as a data-provider adopter, so say
it briefly or leave it out.

**Your text:** (accepted 2026-12-03)

HGVS libraries require sources of transcript alignments, and transcript and DNA sequences.
Existing solutions require large, complicated local deployments, or slow internet retrieval
which is often blocked by workplace firewalls. cdot reduces the complexity of this down to a
single transcript file and a genome FASTA most labs already have, or allows zero local
deployment via high-throughput internet resource (cdot REST). This has proven useful to the
community, demonstrated by adoption by {{ adoption.n_projects }} projects outside our lab
(GitHub search November 2026). {{ adoption.n_python_projects | number_word | capitalize }} use
Python data providers. There are {{ adoption.n_rust_projects }} Rust projects [@Hartmann2026;
@HgvsRs; @FerroHgvs] that use the JSON data, showing usefulness outside Python ecosystem.

---

## D3. Other tools that repair HGVS

**Where you are:** R4b gave the numbers for LOVD, VariantValidator and Mutalyzer. This says
why they differ and how cdot fits.

**One-line point:** the other tools validate against the reference and report what they
can't parse, while `clean_hgvs()` repairs the string before parsing, so they complement each
other.

**Beats:**
- cdot isn't the first to repair HGVS
- VariantValidator (biocommons HGVS plus its own UTA) corrects what it can interpret
- Mutalyzer corrects descriptions (its rates are in the Introduction, don't repeat)
- LOVD's checker suggests ranked corrections without a reference sequence
- ClinGen Allele Registry normalises descriptions when they're registered
- why they scored lower: they validate, so an unparseable string is an error to report
- since VariantValidator 4.0.0 (June 2026) it includes the LOVD checker and returns its
  suggestions with the error, but doesn't apply them
- land on: complementary. cdot repairs before parsing (offline, every change reported) and
  supplies the coordinate layer these services sit on

**Don't repeat:** the R4b percentages, and the Mutalyzer numbers from the Introduction.

**Your text:**

---

## D4. Limitations

**Where you are:** after the comparison. Honest limits, each with what it means.

**One-line point:** what cdot doesn't cover, and what each limit means.

**Beats:**
- sequence (added 2026-12-03, his point): cdot stores alignment gaps but not mismatches,
  the single bases where a RefSeq transcript differs from the genome. `FastaSeqFetcher`
  builds the transcript from the genome, so at those positions it gives the genome's base.
  Ensembl isn't affected. What it means: where the exact RefSeq sequence matters, use
  SeqRepo first (`ChainedSeqFetcher`). Methods M5 says FASTA "might have some troubles with
  RefSeq"; this is where you say what the trouble is
- version substitution (added 2026-12-03, his point): the check compares structure (exons,
  gaps, UTR lengths), not sequence, and it was validated on ClinVar only (R5). A substitute
  can have the same coordinates and a different base. What it means: that's why it is
  opt-in and flagged, and a substituted result should be reviewed, not trusted silently
- currency: a version released after the last ingest isn't covered until the data is
  regenerated. Automating that is planned
- grammar: some of what's left in every corpus is valid HGVS that biocommons HGVS can't
  parse (repeats, alleles; Supplementary Tables S6 and S8). That's a parser limit, not a
  data one
- Ensembl evidence: ClinVar is almost all RefSeq, so Ensembl accuracy rests on the smaller
  818-pair MANE set (Supplementary Results), and Shariant has no ground truth

**Your text:**

---

## D5. Closing: what cdot makes possible

**Where you are:** the last paragraph of the paper.

**One-line point:** your call. A suggestion: pooled clinical histories like Shariant become
usable, safely.

**Beats:**
- safe by default: unambiguous cleaning is automatic, and heuristics that can be wrong
  (adjacent version, canonical transcript) are opt-in and always reported. One clause;
  Methods already explains it
- land on the implication: what someone can now do that they couldn't

**Don't repeat:** the Methods description of `HGVSFix` and `version_fallback`.

**Your text:**
