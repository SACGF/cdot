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
GTF/GFF file format is large, highly redundant and difficult to parse, and there are historical
changes, and differences between RefSeq and Ensembl. cdot does this once and presents it as
quick, compact and easy to parse JSON for others to use.

---

## D3. Other tools that repair HGVS

Revised 2026-12-03. He objected that cdot's cleaning is not different in kind from the other
tools (they also return corrected descriptions and could be chained), then gave the framing:
"it is a lightweight python library that you can use easily". The old "they validate, we
repair" framing is dropped.

**Where you are:** R4 gave the numbers for LOVD, VariantValidator and Mutalyzer. This says
honestly how cdot's cleaning relates to them.

**One-line point:** cdot's cleaning is a lightweight Python library you can call easily. It
overlaps with the other tools and can be chained with them.

**Beats:**
- open: cdot isn't the first to repair HGVS (LOVD, VariantValidator, Mutalyzer), and it
  overlaps with them
- what it is: a lightweight Python function, in the same process as the HGVS library. No web
  request per string, nothing else to install
- who it's for: a web app with an HGVS search box, or parsing reports in bulk locally (his
  own use)
- tuned on the errors seen in our search box, which is why it scores higher in R4 and why
  that comparison is unfair (R4 says so; a clause at most)
- what the others do that cdot doesn't: check the variant against the reference sequence.
  cdot leaves that to the HGVS library
- land on: chain them. Clean with cdot first, then validate with whichever tool you use

**Watch:** "no web requests" is true against VariantValidator and Mutalyzer as tested (public
web APIs), not against LOVD, which ran locally as a PHP CLI. Against LOVD the difference is
Python in-process, and that cdot applies the fix where LOVD suggests ranked options.

**Don't repeat:** the R4b percentages, or the Mutalyzer numbers from the Introduction.

**Your text:** (accepted 2026-12-03)

Other tools exist to repair invalid HGVS strings, such as VariantValidator [@Freeman2018],
Mutalyzer [@Lefter2021] and LOVD [@LovdHgvsChecker], though these involve installing tools or
data, or making web requests. cdot's HGVS repair can be used as a lightweight Python library
where fixes are pure string operations and don't require data or a separate tool. We have tuned
it on our own errors (Results R4) but we hope our errors and fixes identified from our users at
{{ literature.shariant_n_labs }} Australian clinical labs [@ShariantSite] and research users are
somewhat representative of general patterns, so categorising and fixing them should prove useful
for others.

---

## D4. Limitations

**Where you are:** after the comparison. Honest limits, each with what it means.

**One-line point:** what cdot doesn't cover, and what each limit means.

**Beats:**
- sequence (added 2026-12-03, his point; corrected the same day): cdot stores alignment gaps,
  and records which RefSeq transcripts differ from each genome build and by how many bases
  (`genome_mismatch`), but not the positions or the bases themselves. `FastaSeqFetcher` warns
  for those transcripts by default (`'raise'` and `'off'` are options). `FastaSeqFetcher`
  builds the transcript from the genome, so at those positions it gives the genome's base.
  Ensembl isn't affected. What it means: where the exact RefSeq sequence matters, use
  SeqRepo first (`ChainedSeqFetcher`). Methods M5 says FASTA "might have some troubles with
  RefSeq"; this is where you say what the trouble is
- version substitution (added 2026-12-03, his point): the check compares structure (exons,
  gaps, UTR lengths), not sequence, and it was validated on ClinVar only (R5). A substitute
  can have the same coordinates and a different base. What it means: that's why it is
  opt-in and flagged, and a substituted result should be reviewed, not trusted silently
- currency (revised 2026-12-03): a version released after the last data release isn't covered
  until the next one. The build is automated (a GitHub Actions workflow builds a data
  release, so a new source is a line of YAML and a manual start), so the old "automating
  that is planned" is wrong. What is still manual is noticing the upstream release and
  starting the build. A clause at most, or drop it. The automation itself is a Methods M1
  fact, not a Discussion one
- grammar: some of what's left in every corpus is valid HGVS that biocommons HGVS can't
  parse (repeats, alleles; Supplementary Tables S6 and S8). That's a parser limit, not a
  data one
- Ensembl evidence: ClinVar is almost all RefSeq, so Ensembl accuracy rests on the smaller
  818-pair MANE set (Supplementary Results), and Shariant has no ground truth

**Your text:** (accepted 2026-12-03)

Limitations include some potentially unsafe operations such as version substitution and
genome sequence in place of missing transcript sequence (RefSeq transcript can differ from
genome). Version substitution is off by default, and we warn when a RefSeq transcript is known
to differ from the genome (users can set this to error, and fall back to other sources with
`ChainedSeqFetcher`). Future work includes retrieving transcript sequences, comparing them to
the genome and explicitly handling them.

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

**Your text:** (accepted 2026-12-03)

cdot came from solving our own problem of resolving as many HGVS strings as possible, including
valid strings from legacy data using obsolete transcripts, and invalid strings from user
searches. We have built this into a standalone open source project at
https://github.com/SACGF/cdot released under the MIT licence so that the community can build
upon our efforts.
