"""
Typed representations of the cdot JSON data structures (issue #37).

``JSONDataProvider`` decodes cdot JSON into these ``msgspec`` structs rather than
plain dicts: it's ~2.5x faster to parse and ~20% smaller in memory on a full
RefSeq file. The structs are dict-read-compatible (``obj["key"]`` / ``obj.get()`` /
positional exon access), so this is invisible to consumers - the public HGVS
interface returns the same output as before. They also double as typed,
self-documenting access for anyone consuming cdot JSON directly.

``msgspec`` is used (rather than dataclasses/attrs/pydantic) because it provides
fast, zero-boilerplate typed (de)serialisation and - via ``array_like`` structs -
lets us give the positional ``exons`` arrays real field names, which is most of
the documentation value being asked for.

Example::

    from cdot import models

    data = models.load("cdot-0.2.27.refseq.grch38.json.gz")
    tx = data.transcripts["NM_001637.3"]
    print(tx.gene_name, tx.protein)
    for build_name, build in tx.genome_builds.items():
        for exon in build.exons:
            print(exon.alt_start, exon.alt_end, exon.cds_start, exon.gap)
"""
from __future__ import annotations

import contextlib
import gzip
from typing import Any, Dict, List, Optional, Union

import msgspec


class _DictAccessStruct(msgspec.Struct):
    """Base for the object-keyed structs giving them read-only ``dict``-style access.

    cdot's data-provider code (and external subclasses like cdot_rest's Redis
    provider) reads transcript/gene/build data with ``obj["key"]`` / ``obj.get(...)``.
    Supporting that here lets those structs be a drop-in for the plain dicts the
    code used to hold, so the typed storage stays invisible to consumers.
    """
    def __getitem__(self, key):
        try:
            return getattr(self, key)
        except AttributeError:
            raise KeyError(key) from None

    def get(self, key, default=None):
        return getattr(self, key, default)


class Exon(msgspec.Struct, array_like=True, forbid_unknown_fields=False):
    """A single exon alignment.

    Serialised in JSON as a positional array, e.g.::

        [36552548, 36552986, 20, 2001, 2440, "M196 I1 M61 I1 M181"]

    Coordinates: ``alt_start``/``alt_end`` are 0-based genomic coordinates on the
    contig; ``cds_start``/``cds_end`` are 1-based transcript (cDNA) coordinates.
    ``exon_id`` is the ordinal of the exon in stranded (transcript) order.

    The original positional access (``exon[0]``, tuple unpacking) still works, so
    this is a drop-in for the plain list it replaces.
    """
    alt_start: int
    """0-based genomic start of the exon on the contig."""
    alt_end: int
    """0-based genomic end of the exon on the contig (exclusive)."""
    exon_id: int
    """Exon ordinal in stranded (transcript) order, starting at 0."""
    cds_start: int
    """1-based transcript (cDNA) start coordinate of the exon."""
    cds_end: int
    """1-based transcript (cDNA) end coordinate of the exon."""
    gap: Optional[str] = None
    """Alignment gap as a cdot 'gap' string (e.g. ``'M196 I1 M61'``) or ``None`` if the exon aligns cleanly."""

    def __getitem__(self, i):
        return getattr(self, self.__struct_fields__[i])

    def __len__(self):
        return len(self.__struct_fields__)

    def __iter__(self):
        return (getattr(self, f) for f in self.__struct_fields__)


class Translation(_DictAccessStruct, forbid_unknown_fields=False):
    """How to translate a transcript's CDS (``Transcript.translation``). Data schema >= 0.2.35."""
    transl_table: Optional[int] = None
    """NCBI genetic code of the CDS (eg ``2`` for vertebrate mitochondria), when the source names one
    (RefSeq ``transl_table``). Ensembl GTFs don't name one, so cdot sets ``2`` for Ensembl transcripts on
    ``NC_012920.1`` (mitochondria). Absent means the standard code or unknown."""
    transl_except: Optional[Dict[str, List[int]]] = None
    """Codons that code for another amino acid than ``transl_table`` says: amino acid (as in the RefSeq
    ``transl_except`` attribute) -> codon numbers, 1-based within the CDS, ie the amino acid positions in
    the protein. ``'Sec'`` (selenocysteine) comes from RefSeq ``transl_except`` and Ensembl GTF
    ``Selenocysteine`` rows. ``'TERM'`` marks a stop codon, eg one that the poly(A) tail completes, so the
    CDS length is not a multiple of 3. ``'Other'`` is eg stop codon readthrough. Codon 1 is a non-AUG start
    (eg ``'Met'`` or ``'Leu'``). RefSeq corrections of a codon where the genome differs from the transcript
    depend on the build, so are in ``GenomeBuild.genome_mismatch`` instead."""
    ribosomal_slippage: Optional[List[Dict[str, int]]] = None
    """Programmed ribosomal frameshifts in the CDS (RefSeq ``exception=ribosomal slippage``, eg PEG10,
    OAZ1). Each is ``{"cds_position": N, "shift": S}``: N is the 1-based position in the CDS (as in c.
    numbering), S is ``-1`` (base N is read twice) or ``1`` (base N is skipped). Translating the CDS needs
    these applied, so its length is then not a multiple of 3. Does not affect c. to g. mapping."""
    exceptions: Optional[List[str]] = None
    """RefSeq CDS ``exception`` values, verbatim (eg ``'ribosomal slippage'``, ``'alternative start codon'``,
    ``'unclassified translation discrepancy'``), except ``'annotated by transcript or proteomic data'``,
    which is in ``GenomeBuild.genome_mismatch``. Kept so types cdot doesn't interpret are still visible."""


class GenomeMismatch(_DictAccessStruct, forbid_unknown_fields=False):
    """Where the source says the transcript differs from this build's genome
    (``GenomeBuild.genome_mismatch``). RefSeq only, Ensembl transcripts match the genome. For an alignment cdot
    made (``GenomeBuild.aligned_by``) only ``alignment`` is set.
    Data schema >= 0.2.35."""
    transl_except: Optional[Dict[str, List[int]]] = None
    """Codons RefSeq corrects because this genome differs from the transcript: amino acid -> codon numbers
    (1-based within the CDS). Needed to translate a transcript built from genome sequence, eg the GRCh37
    reference has the ACTN3 R577X stop allele, so ``NM_001104.4`` has ``{'Arg': [577]}`` on GRCh37 only."""
    exceptions: Optional[List[str]] = None
    """RefSeq ``exception`` values on the exon/CDS rows, verbatim, eg
    ``'annotated by transcript or proteomic data'``."""
    transcript: Optional[Dict[str, Union[int, float]]] = None
    """How the RefSeq transcript differs from this genome, counted from the RefSeq ``Note`` ('The RefSeq
    transcript has 1 substitution, 1 non-frameshifting indel compared to this genomic sequence'): kind ->
    count, eg ``{'substitutions': 1, 'non_frameshifting_indels': 1}``. Kinds are as RefSeq words them, in
    snake_case plural. ``'pct_coverage'`` is set when the note says the transcript only partly aligns.
    Data schema >= 0.2.36."""
    protein: Optional[Dict[str, Union[int, float]]] = None
    """As ``transcript``, for the protein ('The RefSeq protein has 1 substitution compared to this genomic
    sequence'), ie how the protein differs from a translation of the genome. Data schema >= 0.2.36."""
    alignment: Optional[Dict[str, Union[int, float]]] = None
    """Statistics of the transcript's alignment to this genome (RefSeq ``cDNA_match`` rows, or worked out by cdot
    for its own alignments), only present when it isn't perfect: ``num_mismatch`` (substituted bases),
    ``gap_count`` (indels), ``pct_identity_gap`` and ``pct_coverage``. Data schema >= 0.2.36."""


class AltAlignment(_DictAccessStruct, forbid_unknown_fields=False):
    """Another alignment of the transcript on a genome build (``GenomeBuild.alt_alignments``). Has the
    alignment fields of ``GenomeBuild``, the contig being its key in ``alt_alignments``. Data schema >= 0.2.37."""
    strand: str
    """``'+'`` or ``'-'``."""
    exons: List[Exon]
    cds_start: Optional[int] = None
    """0-based genomic CDS start on the contig (coding transcripts only)."""
    cds_end: Optional[int] = None
    """0-based genomic CDS end on the contig (coding transcripts only)."""
    start: Optional[int] = None
    """0-based genomic start of the alignment on the contig."""
    stop: Optional[int] = None
    """0-based genomic end of the alignment on the contig (exclusive)."""
    aligned_by: Optional[str] = None
    """As ``GenomeBuild.aligned_by``, for this alignment, eg the chrY copy of a PAR transcript cdot aligned.
    Data schema >= 0.2.41."""
    genome_mismatch: Optional[GenomeMismatch] = None
    """As ``GenomeBuild.genome_mismatch``, for this alignment, without ``transl_except``. Data schema >= 0.2.41."""


class GenomeBuild(_DictAccessStruct, forbid_unknown_fields=False):
    """A transcript's coordinates on one genome build (e.g. ``GRCh38``). ``contig``, ``strand``, ``exons`` and
    ``cds_start``/``cds_end`` are the primary alignment, any others are in ``alt_alignments``."""
    contig: str
    """Chromosome/contig accession, e.g. ``'NC_000007.14'``. A chromosome (``NC_``) when the transcript is on one,
    chrX for a pseudoautosomal transcript."""
    strand: str
    """``'+'`` or ``'-'``."""
    exons: List[Exon]
    url: Optional[str] = None
    """Source annotation file the transcript was extracted from."""
    aligned_by: Optional[str] = None
    """Set when cdot made the primary alignment itself, because no source places this transcript version on a
    chromosome of the build: the aligner and its version, e.g. ``'splign 2.1.0'``. ``url`` is then the file of
    these alignments. Data schema >= 0.2.41."""
    cds_start: Optional[int] = None
    """0-based genomic CDS start on the contig (coding transcripts only)."""
    cds_end: Optional[int] = None
    """0-based genomic CDS end on the contig (coding transcripts only)."""
    start: Optional[int] = None
    """0-based genomic start of the transcript on the contig. Data schema >= 0.2.37, ``get_span()`` works it
    out from the exons when absent."""
    stop: Optional[int] = None
    """0-based genomic end of the transcript on the contig (exclusive). Data schema >= 0.2.37, as ``start``."""
    tag: Optional[str] = None
    """Comma-separated tags (e.g. ``'MANE_Select,Ensembl_canonical'``), verbatim from the source
    GTF/GFF. Spelling differs by consortium: RefSeq uses spaces (``'MANE Select'``, ``'RefSeq Select'``)
    while Ensembl uses underscores (``'MANE_Select'``, ``'Ensembl_canonical'``), so a raw-JSON consumer
    must handle both. To rank/compare tags across sources use ``cdot.hgvs.gene_hgvs``, which normalises
    spelling before comparison."""
    note: Optional[str] = None
    other_chroms: Optional[List[str]] = None
    """Deprecated, use ``alt_alignments``. Other contigs this transcript also aligns to (e.g. PAR/alt loci),
    the contigs of ``alt_alignments`` other than ``contig``. Kept for older readers, and will be removed in the
    next breaking schema change."""
    alt_alignments: Optional[Dict[str, List[AltAlignment]]] = None
    """The transcript's other alignments on this build: contig -> alignments on it, in genomic order. These are
    the chrY copy of a pseudoautosomal (PAR) transcript, alignments to alt loci (``NT_``) and fix/novel patches
    (``NW_``), and a second copy on a contig (including ``contig``). Mostly RefSeq. Absent when there are none.
    Alignments on a RefSeqGene (``NG_``) are in the RefSeqGene file (``RefSeqGene.transcripts``), and
    ``JSONDataProvider`` adds them here, on the transcript's first build. Data schema >= 0.2.37."""
    source: Optional[Union[str, List[str]]] = None
    """Annotation source (GTF/GFF column 2, e.g. ``'BestRefSeq'``); data schema >= 0.2.32.
    A single string in early 0.2.32 data, a list (e.g. ``['BestRefSeq']``) from 0.2.33 on."""
    ccds: Optional[str] = None
    """CCDS id, when present; data schema >= 0.2.33."""
    transcript_support_level: Optional[str] = None
    """Ensembl transcript support level (TSL); data schema >= 0.2.33."""
    genome_mismatch: Optional[GenomeMismatch] = None
    """Where the source says the transcript differs from this genome; data schema >= 0.2.35. A transcript
    sequence built from the genome (eg ``FastaSeqFetcher``) won't match the real one."""
    warnings: Optional[Dict[str, Any]] = None
    """Problems cdot hit converting this transcript from the source annotation on this build, keyed by
    warning type. Absent when there were none; data schema >= 0.2.35. Types:
    ``'transl_except_unplaced'``: amino acids (eg ``['Sec']``) the source gives a translation exception
    for, but that cdot couldn't place as a codon of the CDS (eg a CDS that starts out of frame), so
    ``transl_except`` is missing some or all of their codons.
    ``'ribosomal_slippage_unplaced'``: ``True`` when the source says the CDS has a ribosomal frameshift,
    but cdot couldn't find or place it.
    ``'codons_unplaced'``: which of ``['start_codon', 'stop_codon']`` couldn't be placed on the transcript,
    so the transcript has a CDS but is missing them."""


class Transcript(_DictAccessStruct, forbid_unknown_fields=False):
    """A single transcript and its per-build coordinates."""
    id: str
    """Transcript accession, e.g. ``'NM_001637.3'``."""
    genome_builds: Dict[str, GenomeBuild]
    """Build name (``'GRCh37'`` / ``'GRCh38'`` / ``'T2T-CHM13v2.0'``) -> coordinates."""
    gene_name: Optional[str] = None
    gene_version: Optional[str] = None
    biotype: Optional[List[str]] = None
    """Transcript types, as a sorted list. From a GTF/GFF3 this has ``'mRNA'`` (coding) or ``'ncRNA'``
    (non-coding), plus the source's own type for this transcript: the RefSeq GFF3 row type
    (eg ``'mRNA'``, ``'lnc_RNA'``, ``'tRNA'``) or the Ensembl transcript biotype (eg
    ``'protein_coding'``, ``'retained_intron'``, ``'nonsense_mediated_decay'``). Ensembl GFF3
    data has both the row type and the biotype."""
    protein: Optional[str] = None
    """Protein accession (coding transcripts only)."""
    start_codon: Optional[int] = None
    """0-based transcript (cDNA) coordinate of the CDS start (coding only). Together with
    ``stop_codon`` this is a half-open interval, so ``seq[start_codon:stop_codon]`` is the CDS.
    Passed through unchanged as biocommons ``cds_start_i``."""
    stop_codon: Optional[int] = None
    """0-based transcript (cDNA) coordinate of the CDS end, exclusive (coding only).
    Passed through unchanged as biocommons ``cds_end_i``."""
    hgnc: Optional[str] = None
    """HGNC ID of the transcript's gene, without the ``HGNC:`` prefix, eg ``'19316'``. Ensembl transcripts get it
    from GENCODE (Ensembl 97 onwards, GRCh38 only), and in merged files (data schema >= 0.2.39) from the HGNC
    record of their Ensembl gene."""
    description: Optional[str] = None
    """RefSeq transcript description, the GFF ``product`` of the transcript row, eg
    ``'actinin alpha 3, transcript variant 1, coding'``. Absent for Ensembl. Data schema >= 0.2.38."""
    cdot: Optional[str] = None
    """cdot version that generated/last touched this transcript record."""
    source: Optional[List[str]] = None
    """Annotation source(s) this transcript came from (e.g. ``['NCBI']``)."""
    partial: Optional[int] = None
    """Non-zero if the transcript is annotated as partial/incomplete."""
    fake: Optional[bool] = None
    """``True`` for a transcript cdot made up because the annotation has none: the RefSeq mitochondrial
    genes (`fake-rna-ND1`, `fake-rna-TRNF` etc on ``NC_012920.1``), which have no NM_/NR_ accession. It has
    coordinates (and a protein for the 13 coding genes) but there is no transcript sequence record, so don't
    write `c.`/`n.` HGVS against it, use ``NC_012920.1:m.`` instead. The ID has no version. Absent (not
    ``False``) for real transcripts. Data schema >= 0.2.37."""
    translation: Optional[Translation] = None
    """How to translate the CDS where the standard genetic code isn't enough (coding only). The same on
    every genome build. Absent when the source has nothing to add. Data schema >= 0.2.35."""
    lrg: Optional[str] = None
    """LRG transcript this RefSeq transcript version is, eg ``'LRG_1t1'`` on ``NM_000088.3``. From NCBI
    ``LRG_RefSeqGene``. Data schema >= 0.2.38."""
    lrg_protein: Optional[str] = None
    """LRG protein of ``lrg``, eg ``'LRG_1p1'``. Data schema >= 0.2.38."""
    suppressed: Optional[str] = None
    """Set when NCBI has suppressed this RefSeq transcript version, to the reason in the RefSeq release
    catalog's removed-records: ``'permanently suppressed'`` or ``'temporarily suppressed'``. Absent otherwise.
    Merged RefSeq files only. cdot still returns suppressed transcripts from gene and region queries,
    leaving it to clients to filter them out. Data schema >= 0.2.39."""


class GeneExtent(_DictAccessStruct, forbid_unknown_fields=False):
    """Where a gene is on one contig and strand (``Gene.genome_builds``). Data schema >= 0.2.37."""
    contig: str
    strand: str
    """``'+'`` or ``'-'``."""
    start: int
    """0-based genomic start, the lowest start of the gene's transcripts on this contig and strand."""
    stop: int
    """0-based genomic end (exclusive), the highest end of the gene's transcripts on this contig and strand."""


class Gene(_DictAccessStruct, forbid_unknown_fields=False):
    """Gene-level metadata (present when the source provided gene info)."""
    gene_symbol: Optional[str] = None
    aliases: Optional[str] = None
    """Comma separated other symbols for the gene, from NCBI gene (previous symbols and aliases together)."""
    previous_symbols: Optional[List[str]] = None
    """Symbols HGNC previously approved for the gene (HGNC ``prev_symbol``), eg ``['LEPRE1']`` for ``P3H1``. Absent
    when there are none, or for genes without an HGNC ID. In merged files, data schema >= 0.2.39."""
    # gene biotype is a list[str] in current releases but a comma-separated bare str
    # in older data (<= 0.2.19; it became a list in 0.2.20 - see issue #111). The
    # data schema int wasn't bumped, so old and new releases are indistinguishable by
    # version - we accept both forms and normalise to list[str] in __post_init__.
    biotype: Optional[Union[List[str], str]] = None
    description: Optional[str] = None
    hgnc: Optional[str] = None
    """HGNC ID without the ``HGNC:`` prefix, eg ``'19316'``. In merged files (data schema >= 0.2.39)
    ``gene_symbol`` is the current HGNC symbol of this ID."""
    map_location: Optional[str] = None
    summary: Optional[str] = None
    url: Optional[str] = None
    source: Optional[List[str]] = None
    transcripts: Optional[List[str]] = None
    """Transcript accessions belonging to this gene (when provided)."""
    genome_builds: Optional[Dict[str, List[GeneExtent]]] = None
    """Build name -> where the gene is on it: one entry per contig and strand its transcripts are on (eg chrX
    and chrY for a pseudoautosomal gene), sorted by contig. The union of all alignments (including
    ``alt_alignments``) of the gene's transcripts in this file. Data schema >= 0.2.37."""

    def __post_init__(self):
        # Convert the legacy comma-separated str biotype (<= 0.2.19) to a list so
        # consumers always see list[str], regardless of which release produced the data.
        if isinstance(self.biotype, str):
            self.biotype = [b for b in self.biotype.split(",") if b]


class RefSeqGenePlacement(_DictAccessStruct, forbid_unknown_fields=False):
    """Where a RefSeqGene (``NG_``) is on a contig of one genome build (``RefSeqGene.genome_builds``). From the
    NCBI refseqgene alignments. Data schema >= 0.2.38."""
    contig: str
    start: int
    """0-based genomic start on the contig."""
    stop: int
    """0-based genomic end on the contig (exclusive)."""
    strand: str
    """``'+'`` or ``'-'``, the strand of the contig the ``NG_`` is on."""
    gap: Optional[str] = None
    """Alignment gap as a GFF3 Gap string along the contig, eg ``'M455067 I1 M289445'`` (``I`` is ``NG_`` only
    bases, ``D`` contig only), ``None`` if it aligns without gaps."""


class RefSeqGene(_DictAccessStruct, forbid_unknown_fields=False):
    """A RefSeqGene (``NG_``), a genomic reference sequence for a gene (``CdotData.refseqgene``), in the RefSeqGene
    file (eg ``cdot-0.2.39.refseqgene.json.gz``). Data schema >= 0.2.38."""
    lrg: Optional[str] = None
    """The LRG with this sequence, eg ``'LRG_1'`` (LRG genomic coordinates are the same as the ``NG_``'s)."""
    genome_builds: Optional[Dict[str, List[RefSeqGenePlacement]]] = None
    """Build name -> where the ``NG_`` is on it (more than one on alt loci and patches)."""
    transcripts: Optional[Dict[str, List[AltAlignment]]] = None
    """Transcript accession -> its alignments on the ``NG_``. These don't depend on the genome build. Data schema
    >= 0.2.39."""


class CdotData(msgspec.Struct, forbid_unknown_fields=False):
    """The top-level contents of a cdot JSON(.gz) file."""
    cdot_version: str
    genome_builds: List[str]
    transcripts: Dict[str, Transcript] = {}
    genes: Dict[str, Gene] = {}
    refseqgene: Dict[str, RefSeqGene] = {}
    """``NG_`` accession -> RefSeqGene, only in the RefSeqGene file. Data schema >= 0.2.39."""
    metadata: Optional[Dict[str, Any]] = None
    """Release provenance (input_files, method, sys.argv, url_counts, ...); freeform, present in merged release files."""


def loads(data: bytes | str) -> CdotData:
    """Decode cdot JSON (``bytes`` or ``str``) into a typed :class:`CdotData`."""
    return msgspec.json.decode(data, type=CdotData)


def open_json(file_or_filename):
    """Context manager giving a readable binary file object for a cdot JSON file.

    A filename (``.json`` or ``.json.gz``) is opened (gzip or plain) and closed on
    exit. An already-open file object is yielded as-is and left open for its owner.
    """
    if isinstance(file_or_filename, str):
        open_func = gzip.open if file_or_filename.endswith(".gz") else open
        return open_func(file_or_filename, "rb")
    return contextlib.nullcontext(file_or_filename)


def load(file_or_filename) -> CdotData:
    """Load a cdot JSON file into a typed :class:`CdotData`.

    Accepts a filename (``.json`` or ``.json.gz``) or an already-open binary
    file object (see :func:`open_json`). This is how ``JSONDataProvider`` loads its files.
    """
    with open_json(file_or_filename) as f:
        return loads(f.read())


def transcript_from_dict(d: dict) -> Transcript:
    """Build a typed :class:`Transcript` from a plain cdot transcript dict.

    Useful for the on-demand path: keep the existing dict store and construct a
    typed object only when a consumer asks for one.
    """
    return msgspec.convert(d, Transcript)


def gene_from_dict(d: dict) -> Gene:
    """Build a typed :class:`Gene` from a plain cdot gene dict."""
    return msgspec.convert(d, Gene)


def get_alignments(build):
    """(contig, alignment) for the primary alignment of a ``GenomeBuild`` (or its dict), then for each of
    its ``alt_alignments``"""
    yield build["contig"], build
    for contig, alignments in (build.get("alt_alignments") or {}).items():
        for alignment in alignments:
            yield contig, alignment


def get_span(alignment) -> tuple[int, int]:
    """(start, stop) of a ``GenomeBuild`` or ``AltAlignment`` (or its dict), 0-based half-open. Its
    ``start``/``stop``, else the start of its first exon and end of its last (exons are in genomic order)"""
    start = alignment.get("start")
    stop = alignment.get("stop")
    if start is None or stop is None:
        exons = alignment["exons"]
        start, stop = exons[0][0], exons[-1][1]
    return start, stop
