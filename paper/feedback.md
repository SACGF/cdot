# Paper feedback

Dave's comments from reading the paper, dictated on 2026-12-09 and recorded as given. Nothing here has been applied yet. Once the dictation is finished, a separate pass goes through this file and makes the changes.

Status: the mechanical cuts are made, and what is left for Dave is in `edits_required.md`.

## Part 1

### Title

- The title needs work. It is long, and it only talks about providing transcripts. It says nothing about cleaning.
- Idea: several times in the paper we talk about resolving as many HGVS transcripts as possible (dictated as "HTTPS transcripts", taken to mean HGVS). That could be the title.
- If we do that, we then have to trim how many times we say it in the body of the paper.

### Abstract

- At the start we say clinical labs "report" variants. Should be "typically report".
- We say UTA "were incomplete". Which tense should we be using? Maybe "UTA is incomplete".
- In the results part we jump straight to saying we provide 2.3 million transcript genome alignments. Before that we should say how much work is involved in getting there, because that is the proof of how much benefit we give people: we went back and downloaded all of these RefSeq and Ensembl GTF files. It is the abstract so words have to stay down, but something short like "downloaded 18 files, 20 gigabytes" (numbers off the top of the head, to be replaced with the real ones) and then "provided as an easily downloadable" thing.

(The dictation cut off here mid-sentence, at "So".)

## Part 2

### Introduction

- "Medical scientists find it easier to reason about": needs changing. Easier to reason about is what they would like, but we should explain why they like c. HGVS (dictated as "CDOT", taken to mean the c. notation rather than the tool): it gives information about the coding change, or something like that.
- "To do this, we require the reference transcript to be at a specific version": useless sentence, drop it.
- We say things like "versions of the transcript". Consistently say "transcript versions" instead.
- "The exon coordinates from the transcript genome alignments can be used to convert them to genomic coordinates": useless sentence, drop it.
- The sentence about one of the surprising things we've seen being that HGVS strings are often broken (dictated as "HTTPS strings"): this jumps to cleaning in the middle of the second paragraph of the introduction and then jumps away again. The rest of the paper is structured as transcript coordinates first, then cleaning. Move it to the back, where we deal with cleaning, to match.
- "Custom-built software solutions and also spreadsheets": just say spreadsheets.
- "cdot appears to do many things, but they are all in service of the central goal of correcting as many HGVS strings as possible" (wording as dictated, check against the text): this sentence could be dropped if we frame the paper around that central idea and carry it through the title (see the Title comments in Part 1).

## Part 3

### Performance sentence (section not stated)

- "We measure performance in HGVS resolved per second as well as the number resolved": delete "as well as" (the rest of the sentence then needs to read properly without it).

### Methods

- Where we say older entries are "overwritten by newer ones which contain gaps": say "alignment gaps". Possibly also mention that the newer ones carry updated information or new corrections and the like.
- JSON format section: "the exon data contains a gap field that records the indels found during alignment", and how it can be applied to handle gaps during the conversion. That is an implementation detail and nothing novel to us, it is in biocommons HGVS. Drop it.

### Version substitution section

- A key point we missed: sometimes, in Shariant (dictated as "ShareInt"), we do this when we have something to compare the result against. For instance, when lifting an HGVS over from one build to the other, we generate the HGVS on the new build, possibly using a substituted transcript version, and compare the two: the one that came in on GRCh37 and the one we generated on GRCh38. We can look at the c. position and the reference and alt sequence. That gives us something to check against, and in that case substitution is much safer, because there is a check.

## Part 4

### String cleaning section

- Slightly earlier in the section we talk about passing in a data provider. Later we say that passing a genome build also resolves a gene-only string by looking up the main transcripts. But that lookup needs a data provider as well. So we mention passing in a data provider and then, separately, a genome build, when it is really all one thing: passing in a data provider so cleaning can look up transcript-level information. Present it that way.

## Part 5

### PyHGVS

- At the first mention of PyHGVS, give a bit more information: say it is an alternative Python library, and gently say that it has been abandoned.

### Evaluation

- Where we say "search bar", just say "search collection".
- We use 998 public ClinVar strings. An even 1,000 would be better, so it is clear we just picked an arbitrary number. (Changing this means re-running that evaluation, not only editing the text.)
- "We have converted this to aggregate counts": say "we have provided aggregate counts".

### Citations (whole paper)

- We seem to cite things every single time we mention them. For instance, every mention of Shariant (dictated as "Sherian") carries its citation. That is too much. Not sure whether the notes for authors require it, so check `bioinformatics_submission_guide.md` first, and if it is not a requirement, cite at first mention only.

## Part 6

### Results, Table 1

- The "in latest release" column gives the percentage of transcripts that are in the latest release. We only did this to demonstrate churn, meaning how often transcript versions change over time. Not sure it is worth its own column, though we need the facts, and it may be referenced somewhere else in the text (check before removing).
- If the column stays, explain why it is there: say it is about churn.
- Some sources, like Ensembl, appear to have almost no churn. Comment on that as well (check the table for which rows this applies to).

## Part 7

### Results, ClinVar and clinical resolution accuracy

- We say the ClinVar variant summary file "uses current transcript versions". We need to say more than that: ClinVar builds its own representation for each variant, a representative HGVS that they pick themselves. Can't remember the exact name they use for it, so look up ClinVar's term and use it.

### Results, throughput

- We use "IQR" and don't appear to define it anywhere. Define it.
- "We estimate the same run would take over a year using remote UTA": not sure this is believable. The client should cache, so in effect each transcript only has to be retrieved from UTA once, and it is hard to believe that adds up to a year. Double check the maths. As it stands it reads like we are throwing shade at them with something that is not true.

## Part 8

### Results, kinds of HGVS errors (the cleaning results, eg semicolon instead of dot)

- This is a really useful resource, and we do say we are providing an estimate of errors in the wild. But looking at it from a third party's perspective, the thing you would want to know about each kind of error is how often it occurs relative to total searches. The percentage of rescued strings matters less (maybe still worth having). Add a column giving each error kind as a percentage of all searches, probably more prominent than the percentage-of-rescued one.

## Part 9

### Results, transcript version substitution and coordinate safety

- We talk about "a check" here, but it is not clear we ever actually describe what the check is. Can't remember seeing it. Go through the paper and confirm the check is explained somewhere (Methods, most likely), and add the explanation if it is not. Related to the Part 3 comment on the version substitution section, about substitution being safer when there is something to compare against.

## Part 10

### Discussion

- "cdot recovers nearly all of them": say "cdot helps recover", because the result also depends on other people's HGVS libraries and so on (dictated as "HTTPS libraries").
- Final paragraph: inclined to just drop it. We have already said where the code is and what the license is, and "resolving as many strings as possible" has been said already too. Not fully decided though, because the paragraph before it does not end well either, so dropping the last one leaves the Discussion on a weak ending. Whichever way it goes, the Discussion needs a proper close.

## Found during the triage (2026-12-09), not from the dictation

### UTA does hold Ensembl transcripts

- The public UTA (`uta_20241220`) holds 172,965 `ENST` transcripts (origins `ensembl-79` and `ensembl-81`). 164,601 of them have a genome alignment (method `genebuild`, origin `ensembl-79`), every one on GRCh37. There are none on GRCh38. None carries a version (`ENST00000263100`, not `ENST00000263100.8`).
- Our UTA dump shows none because `generate_transcript_data/uta.template` keeps only `alt_aln_method = 'splign'`. The filter is needed as the query stands: it groups by transcript and contig, and 41,158 RefSeq transcripts on GRCh37 have both a `splign` and a `blat` alignment, which would be merged into one row.
- A dump of every alignment method, one row per transcript, contig and method, is in `/data/cdot_data/uta/UTA_20241220_all_methods.csv` (538,296 rows; the two existing dumps are untouched). What it shows:
  - All 164,601 Ensembl alignments have exons identical to a version cdot already holds on GRCh37 (compared with data 0.2.33, where each GRCh37 Ensembl accession has exactly one version). They add nothing to cdot's data.
  - Outside Ensembl, 93 alignments on GRCh37 have no `splign` alignment on that contig. 67 are for accessions cdot's RefSeq GRCh37 file lacks: 64 `blat`, 1 `splign-manual`, 2 `BLAST` (origin BIC). GRCh38 gains nothing.
  - So the data build's dump does not need replacing. The 64 `blat`-only RefSeq alignments could be looked at separately.
  - The query was `uta.template` with the `splign` condition removed, `aln_v.alt_aln_method` added to the select and the group by, `coalesce(aln_v.cigar, '')` in the CIGAR aggregate, and the origin name joined in as a last column. The public UTA server answered it in 3 minutes.
- For the paper, counting UTA's Ensembl alignments takes its total from 301,271 to about 465,872, and cdot's 7.5x to about 4.8x.
- Text to change: the abstract ("lacking Ensembl transcripts"), the Introduction ("Ensembl ... is not supported"), Results ("Ensembl transcripts which UTA lacks"), and "UTA holds no ENST at all" in `empirical_results/PROVENANCE.md`. What is true: UTA's Ensembl transcripts are unversioned, GRCh37 only, and need `alt_aln_method="genebuild"`; it has no Ensembl on GRCh38 or T2T. Decide whether the UTA count and the ratio include them, and say which in the text.
