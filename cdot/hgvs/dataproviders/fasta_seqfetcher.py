""" Sequence fetchers backed by a local genome FASTA (needs pysam: ``pip install cdot[fasta]``).

    :class:`FastaSeqFetcher` is the one to use: genomic contigs straight from the FASTA, transcript
    sequences spliced together from their exons on it. See docs/fasta_seqfetcher.md. """
import os
import re
import threading
import warnings
from enum import Enum

import msgspec
from pysam.libcfaidx import FastaFile
from hgvs.exceptions import HGVSDataNotAvailableError
from bioutils.sequences import reverse_complement

from cdot import models
from cdot.hgvs.dataproviders.seqfetcher import AbstractTranscriptSeqFetcher, PrefixSeqFetcher

__all__ = [
    "FastaSeqFetcher",
    "GenomeFastaSeqFetcher",
    "ExonsFromGenomeFastaSeqFetcher",
    "GenomeMismatchPolicy",
    "GenomeMismatchWarning",
    "GenomeMismatchError",
    "get_ensembl_tark_fasta_seqfetchers",
]


class _ThreadLocalFastaFile:
    """ A pysam FastaFile opened once per thread and process. Reads through one shared handle from
        several threads, or from both sides of a fork, corrupt it for every later read """

    def __init__(self, fasta_filename):
        self._local = threading.local()
        fasta_file = self._open(fasta_filename)
        self.filename = fasta_file.filename
        self.references = fasta_file.references

    def _open(self, fasta_filename):
        self._local.fasta_file = FastaFile(fasta_filename)
        self._local.pid = os.getpid()
        return self._local.fasta_file

    def fetch(self, *args, **kwargs):
        if getattr(self._local, "pid", None) == os.getpid():
            fasta_file = self._local.fasta_file
        else:
            fasta_file = self._open(self.filename)
        return fasta_file.fetch(*args, **kwargs)


class GenomeFastaSeqFetcher:
    """ Values of ``contig_fastas`` have ``fetch()`` and ``filename`` like a pysam FastaFile, but are
        safe to share between threads and across a fork """

    def __init__(self, *args):
        self.source = "Local Fasta file reference"
        self.contig_fastas = {}
        for fasta_filename in args:
            fasta_file = _ThreadLocalFastaFile(fasta_filename)
            for contig in fasta_file.references:
                self.contig_fastas[contig] = fasta_file

        if not self.contig_fastas:
            raise ValueError("Need to provide at least one of fasta file as argument")

    def fetch_seq(self, ac, start_i=None, end_i=None):
        if fasta_file := self.contig_fastas.get(ac):  # Contig
            return fasta_file.fetch(ac, start_i, end_i).upper()

        raise HGVSDataNotAvailableError(f"Accession '{ac}' not in fasta contigs")


class GenomeMismatchPolicy(str, Enum):
    """ What to do when building a transcript the data says differs from the genome (#115) """
    OFF = "off"  # Build it anyway, silently
    WARN = "warn"  # Build it, and issue a GenomeMismatchWarning
    RAISE = "raise"  # Refuse, raising GenomeMismatchError


class GenomeMismatchWarning(UserWarning):
    """ A transcript sequence was built from the genome, but the transcript differs from the genome """


class GenomeMismatchError(HGVSDataNotAvailableError):
    """ Refused to build a transcript from the genome, as it differs from the genome. This is a
        HGVSDataNotAvailableError so ChainedSeqFetcher moves on to the next seqfetcher """


def _describe_genome_mismatch(genome_mismatch) -> str:
    if isinstance(genome_mismatch, msgspec.Struct):
        genome_mismatch = msgspec.to_builtins(genome_mismatch)
    return "; ".join(f"{key}: {value}" for key, value in sorted(genome_mismatch.items()) if value)


class ExonsFromGenomeFastaSeqFetcher(AbstractTranscriptSeqFetcher):
    """ This produces artificial transcript sequences by pasting together exons from the genome
        It is possible that this does not exactly match the transcript sequences - USE AT OWN RISK!

        genome_mismatch: what to do for a transcript that the data says differs from the genome
        (its 'genome_mismatch' on that build, RefSeq only): 'warn' (default), 'raise' or 'off'.
        See GenomeMismatchPolicy """
    _CIGAR_PATTERN = re.compile(r"(\d+)([=DIX])")

    def __init__(self, *args, cache=True, genome_mismatch=GenomeMismatchPolicy.WARN):
        super().__init__(*args, cache=cache)
        self.genome_mismatch_policy = GenomeMismatchPolicy(genome_mismatch)
        self.source = "Transcript Exons using Genome Fasta file reference"
        self.genome_fasta_seq_fetcher = GenomeFastaSeqFetcher(*args)

    @property
    def contig_fastas(self):
        return self.genome_fasta_seq_fetcher.contig_fastas

    def get_mapping_options(self, ac):
        return self.hdp.get_tx_mapping_options(ac)

    def _get_transcript_seq(self, ac):
        possible_contigs = set()
        for tx_mo in self.get_mapping_options(ac):
            alt_ac = tx_mo["alt_ac"]
            possible_contigs.add(alt_ac)
            if alt_ac in self.contig_fastas:
                return self._fetch_seq_from_fasta(ac, alt_ac, tx_mo["alt_aln_method"])

        msg = f"Failed to fetch {ac} from {self.source}. "
        if possible_contigs:
            possible_contigs = sorted(possible_contigs)
            raise HGVSDataNotAvailableError(f"{msg} No Fasta provided with contigs: {possible_contigs}")
        raise HGVSDataNotAvailableError(f"{msg} Transcript '{ac}' not found.")

    def _get_genome_mismatch(self, ac, alt_ac):
        """ The genome_mismatch of the transcript's alignment on alt_ac, if the data provider has it """
        if get_transcript := getattr(self.hdp, "_get_transcript", None):
            if transcript := get_transcript(ac):
                for build_data in transcript["genome_builds"].values():
                    for contig, alignment in models.get_alignments(build_data):
                        if contig == alt_ac:  # The first, as get_tx_exons uses
                            return alignment.get("genome_mismatch")
        return None

    def _check_genome_mismatch(self, ac, alt_ac):
        if self.genome_mismatch_policy == GenomeMismatchPolicy.OFF:
            return
        if genome_mismatch := self._get_genome_mismatch(ac, alt_ac):
            msg = (f"{ac} differs from the genome ({alt_ac}), so the sequence built from the genome isn't the "
                   f"real transcript sequence. {_describe_genome_mismatch(genome_mismatch)}")
            if self.genome_mismatch_policy == GenomeMismatchPolicy.RAISE:
                raise GenomeMismatchError(msg)
            warnings.warn(msg, GenomeMismatchWarning)

    def fetch_seq(self, ac, start_i=None, end_i=None):
        """ Unknown bases (N) raise for a slice, as they break normalization, and warn for the whole transcript """
        seq = super().fetch_seq(ac, start_i, end_i)
        if "N" not in seq:
            return seq
        start = start_i or 0
        positions = ", ".join(f"n.{start + s + 1}" if e - s == 1 else f"n.{start + s + 1}_{start + e}"
                              for s, e in (m.span() for m in re.finditer("N+", seq)))
        msg = f"{ac} {positions} unknown (N) in genome sequence, chain SeqRepo to get them"
        if start_i is not None or end_i is not None:
            raise GenomeMismatchError(msg)
        warnings.warn(msg, GenomeMismatchWarning)
        return seq

    def _fetch_seq_from_fasta(self, ac, alt_ac, alt_aln_method):
        self._check_genome_mismatch(ac, alt_ac)
        fasta_file = self.contig_fastas[alt_ac]

        exons = self.hdp.get_tx_exons(ac, alt_ac, alt_aln_method)
        exon_sequences = []
        expected_transcript_length = 0
        sorted_exons = list(sorted(exons, key=lambda ex: ex["ord"]))
        first_exon = sorted_exons[0]
        transcript_start_offset = first_exon["tx_start_i"]  # HGVS/UTA starts w/0
        if transcript_start_offset:
            exon_sequences.append("N" * transcript_start_offset)
            expected_transcript_length += transcript_start_offset

        for exon in sorted_exons:
            exon_seq = fasta_file.fetch(alt_ac, exon["alt_start_i"], exon["alt_end_i"])
            exon_seq = exon_seq.upper()

            exon_seq_list = []
            start = 0
            # HGVS CIGARs are in transcript order: walk them in genomic order along the exon
            cigar_ops = self._CIGAR_PATTERN.findall(exon["cigar"])
            if exon["alt_strand"] == -1:
                cigar_ops.reverse()
            for (length_str, op) in cigar_ops:
                length = int(length_str)
                if op == 'D':    # Deletion in reference vs transcript
                    exon_seq_list.append("N" * length)
                    # Don't increment start (as we didn't move along genomic exon)
                elif op == 'I':  # Insertion in reference vs transcript
                    # Leave out of exon_seq
                    start += length  # We do increment through genomic sequence though
                else:  # match/mismatch
                    exon_seq_list.append(exon_seq[start:start+length])
                    start += length

            exon_seq = "".join(exon_seq_list)
            if exon["alt_strand"] == -1:
                exon_seq = reverse_complement(exon_seq)
            exon_sequences.append(exon_seq)
            expected_transcript_length += exon["tx_end_i"] - exon["tx_start_i"]

        transcript_sequence = "".join(exon_sequences)
        if len(transcript_sequence) != expected_transcript_length:
            raise ValueError(f"Error creating {ac} sequence from genome fasta ({alt_ac}): "
                             f"{expected_transcript_length=} != {len(transcript_sequence)=}")
        return transcript_sequence



def get_ensembl_tark_fasta_seqfetchers(*fasta_files, cache=True):
    """ Build ``(nc_seqfetcher, refseq_seqfetcher)`` for ``EnsemblTarkSeqFetcher`` from genome FASTA
        files. Requires pysam (``pip install cdot[fasta]``).

        Tark has no RefSeq alignments (so no gap info), so RefSeq sequences are built from the genome
        and verified against Tark - if they disagree (eg the transcript aligns with gaps) it fails
        rather than return a wrong sequence.

        Example::

            nc_sf, refseq_sf = get_ensembl_tark_fasta_seqfetchers("GRCh38.fna")
            seqfetcher = EnsemblTarkSeqFetcher(nc_seqfetcher=nc_sf, refseq_seqfetcher=refseq_sf)
            hdp = EnsemblTarkDataProvider(seqfetcher=seqfetcher)
    """
    # Imported lazily to keep the (pysam-free) ensembl_tark module importable without cdot[fasta]
    from cdot.hgvs.dataproviders.ensembl_tark_data_provider import _EnsemblTarkTranscriptSeqFetcher
    from cdot.hgvs.dataproviders.seqfetcher import VerifyMultipleSeqFetcher

    nc_seqfetcher = GenomeFastaSeqFetcher(*fasta_files)

    # Tark doesn't have RefSeq alignments, so can't check whether there are gaps - look up the
    # genome reference, and if it doesn't match Tark, throw an error
    class NoValidationExonsFromGenomeFastaSeqFetcher(ExonsFromGenomeFastaSeqFetcher):
        def get_mapping_options(self, ac):
            # Normal 'get_tx_mapping_options' has a check that causes recursion
            return self.hdp.get_tx_mapping_options_without_validation(ac)

    exons_seqfetcher = NoValidationExonsFromGenomeFastaSeqFetcher(*fasta_files, cache=cache)
    refseq_seqfetcher = VerifyMultipleSeqFetcher(_EnsemblTarkTranscriptSeqFetcher(), exons_seqfetcher)
    return nc_seqfetcher, refseq_seqfetcher


class FastaSeqFetcher(PrefixSeqFetcher):
    """ Genome contigs (NC_) from the FASTA, transcripts built from its exons (ExonsFromGenomeFastaSeqFetcher)

        genome_mismatch: 'warn' (default), 'raise' or 'off', see ExonsFromGenomeFastaSeqFetcher """

    def __init__(self, *args, cache=True, genome_mismatch=GenomeMismatchPolicy.WARN):
        default_seqfetcher = ExonsFromGenomeFastaSeqFetcher(*args, cache=cache, genome_mismatch=genome_mismatch)
        super().__init__(default_seqfetcher=default_seqfetcher)
        self.genome_fasta_seq_fetcher = default_seqfetcher.genome_fasta_seq_fetcher
        # Genomic contigs: chromosomes, and patch/alt scaffolds (some Ensembl transcripts are only on patches)
        self.prefix_seqfetchers.update({
            "NC_": self.genome_fasta_seq_fetcher,
            "NT_": self.genome_fasta_seq_fetcher,
            "NW_": self.genome_fasta_seq_fetcher,
        })

    @property
    def contig_fastas(self):
        """ For backwards compatibility """
        return self.genome_fasta_seq_fetcher.contig_fastas
