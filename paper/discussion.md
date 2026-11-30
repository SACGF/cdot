# Discussion

## D1: Two corpora, two failure modes

Formal database submissions are largely well-formed and fail by transcript-version age,
whereas interactive human-typed input carries the formatting damage cleaning repairs
(Supplementary Results). The public submitted-string corpus (R2) is the complement of the
production corpus (R4), and the two corpora locate the two failure axes.

## D2: A general source of versioned alignments

cdot is a general-purpose source of versioned transcript-to-genome alignments: RefSeq and
Ensembl together, across GRCh37, GRCh38, and T2T-CHM13v2.0, with the full release history,
in a JSON format that can be read from any language. A search of public GitHub
({{ adoption.census_date }}) found {{ adoption.n_projects | number_word }} projects
outside our group whose code uses cdot, a lower bound since private use is not visible.
{{ adoption.n_python_projects | number_word | capitalize }} use its Python data
providers, among them the MaveDB variant-effect database [@Rubin2025]. The other
{{ adoption.n_rust_projects | number_word }} are written in Rust and load cdot JSON
directly as their transcript-to-genome alignment source, needing only a JSON parser: the
mehari variant-effect annotator [@Hartmann2026], hgvs-rs, a port of biocommons/hgvs
[@HgvsRs], and ferro-hgvs, an independent HGVS parser and normaliser [@FerroHgvs].

## D3: Other tools that repair HGVS

cdot is not the first tool to repair broken HGVS. VariantValidator [@Freeman2018], built
on biocommons/hgvs with a self-hosted copy of UTA, corrects the mistakes it can interpret;
Mutalyzer [@Lefter2021] returns corrected descriptions; the LOVD HGVS syntax checker
[@LovdHgvsChecker] suggests ranked corrections without needing a reference sequence; and
the ClinGen Allele Registry [@Pawliczek2018] normalises descriptions on registration. These
services validate a description against the reference sequence, so a string that cannot
be parsed is an error to report. Since release 4.0.0 (June 2026) VariantValidator embeds
the LOVD syntax checker [@VariantValidator400] and returns its ranked suggestions alongside
the validation error, although it does not apply them. `clean_hgvs()` is an offline
function that repairs the string before parsing and returns every change as an auditable
`HGVSFix`, so cdot is complementary to these services.

## D4: Limitations

The main limitation is currency: a transcript version published after the most recent
ingested release is not covered until the dataset is regenerated. Automating that
regeneration is a planned improvement. A share of the residue in every corpus is valid
HGVS the biocommons/hgvs grammar does not parse (repeat and allele notation;
Supplementary Tables S6 and S8), a parser limitation cdot does not address. ClinVar is
almost all RefSeq, so Ensembl accuracy rests on a smaller test set (Supplementary
Results).

## D5: Safe by default, heuristics opt-in

cdot separates unambiguous string cleaning, safe to apply automatically, from heuristics
that can be wrong (an adjacent transcript version, a canonical transcript for a gene
symbol), which are opt-in and always reported as an `HGVSFix` the caller can inspect or
reject.
