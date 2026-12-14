""" Biocommons hgvs data providers that answer from cdot transcript data.

    :class:`JSONDataProvider` loads cdot JSON(.gz) release files into memory, and
    :class:`RESTDataProvider` queries a cdot REST server (cdotlib.org by default). Both implement
    :class:`hgvs.dataproviders.interface.Interface`, so they drop in wherever biocommons hgvs takes
    a data provider (eg :class:`hgvs.assemblymapper.AssemblyMapper`). :class:`LocalDataProvider` is
    the base for providers holding the data themselves (JSON, or the Redis store in cdot_rest).
"""
import abc
import msgspec
import requests
import warnings

from collections import defaultdict, OrderedDict
from lazy import lazy
from hgvs.dataproviders.interface import Interface
from hgvs.dataproviders.seqfetcher import SeqFetcher
from hgvs.exceptions import HGVSDataNotAvailableError
from intervaltree import IntervalTree
from typing import IO, Iterable, Optional, Union

from bioutils.assemblies import make_ac_name_map, make_name_ac_map
from bioutils.digests import seq_md5

from cdot import get_data_schema_int, __version__
from cdot import models
from cdot.hgvs import version_safety

__all__ = [
    "AbstractJSONDataProvider",
    "LocalDataProvider",
    "JSONDataProvider",
    "RESTDataProvider",
    "get_ac_name_map",
    "get_name_ac_map",
]


def _get_patch_assembly_name(assembly_name):
    """ The bioutils assembly cdot uses for a genome build: the patch release, so it has every contig """
    if assembly_name == "GRCh37":
        assembly_name = 'GRCh37.p13'  # Original build didn't have MT
    elif assembly_name == "GRCh38":
        assembly_name = 'GRCh38.p14'  # Has the patch scaffolds (NW_), some Ensembl transcripts are only on them
    return assembly_name

def get_ac_name_map(assembly_name):
    return make_ac_name_map(_get_patch_assembly_name(assembly_name))

def get_name_ac_map(assembly_name):
    return make_name_ac_map(_get_patch_assembly_name(assembly_name))


# The primary alignment is the GenomeBuild itself, the others are its alt_alignments
_Alignment = Union[models.GenomeBuild, models.AltAlignment]
_ContigAlignment = tuple[str, _Alignment]

# The fields of one alignment. GenomeBuild has them for its primary alignment
_ALIGNMENT_FIELDS: tuple[str, ...] = models.AltAlignment.__struct_fields__
# First data with aligned_by and genome_mismatch on alt_alignments
_BEST_ALIGNMENT_DATA_VERSION = (0, 2, 41)


def _alignment_score(alignment: _Alignment) -> tuple[float, float, int, int]:
    """ Sort key, lowest for the alignment closest to the genome: highest coverage, then highest identity, then
        fewest gaps, then fewest mismatches. From genome_mismatch.alignment, which is only there when the
        alignment isn't perfect """
    genome_mismatch = alignment.genome_mismatch
    stats = (genome_mismatch and genome_mismatch.alignment) or {}
    pct_coverage = stats.get("pct_coverage", 100)
    pct_identity_gap = stats.get("pct_identity_gap", 100)
    gap_count = stats.get("gap_count", 0)
    num_mismatch = stats.get("num_mismatch", 0)
    # Percentages are negated so that higher sorts first
    return -pct_coverage, -pct_identity_gap, gap_count, num_mismatch


def _with_primary_alignment(build: models.GenomeBuild, contig: str, primary: _Alignment,
                            alignments: list[_ContigAlignment]) -> models.GenomeBuild:
    """ The build with primary (on contig) as its primary alignment, and every other alignment in alignments in
        alt_alignments. url is kept when the primary alignment comes from the same source """
    alt_alignments: dict[str, list[_Alignment]] = defaultdict(list)
    for alignment_contig, alignment in alignments:
        if alignment is primary:
            continue
        if alignment is build:  # The old primary alignment
            alignment = models.AltAlignment(**{k: getattr(build, k) for k in _ALIGNMENT_FIELDS})
        alt_alignments[alignment_contig].append(alignment)
    for contig_alignments in alt_alignments.values():
        contig_alignments.sort(key=lambda a: models.get_span(a)[0])
    url = build.url if primary.aligned_by == build.aligned_by else None
    return msgspec.structs.replace(build, contig=contig, url=url,
                                   alt_alignments=dict(sorted(alt_alignments.items())) or None,
                                   other_chroms=sorted(set(alt_alignments) - {contig}) or None,
                                   **{k: getattr(primary, k) for k in _ALIGNMENT_FIELDS})


def _choose_alignment(build: models.GenomeBuild, official_alignments_only: bool,
                      best_alignment: bool) -> Optional[models.GenomeBuild]:
    """ The build with the primary alignment chosen as JSONDataProvider's options say, None if it has no
        alignment left. Alignments on a RefSeqGene (NG_) stay in alt_alignments """
    alignments: list[_ContigAlignment] = list(models.get_alignments(build))
    num_alignments = len(alignments)
    if official_alignments_only:
        alignments = [(c, a) for c, a in alignments if not a.aligned_by]
    if not (candidates := [(c, a) for c, a in alignments if not c.startswith("NG_")]):
        return None
    contig, primary = candidates[0]
    if best_alignment:
        contig, primary = min(candidates, key=lambda c_a: _alignment_score(c_a[1]))  # First of equals
    if primary is build and len(alignments) == num_alignments:
        return build
    return _with_primary_alignment(build, contig, primary, alignments)


def _check_best_alignment_data_version(data_version: str) -> None:
    """ Raises ValueError if data_version (eg "0.2.41") is too old for best_alignment """
    if tuple(int(v) for v in data_version.split(".")) < _BEST_ALIGNMENT_DATA_VERSION:
        raise ValueError(f"best_alignment needs cdot data >= {'.'.join(map(str, _BEST_ALIGNMENT_DATA_VERSION))} "
                         f"(alt_alignments with genome_mismatch), this is {data_version}")


def _choose_alignments(transcript: Optional[models.Transcript], official_alignments_only: bool,
                       best_alignment: bool) -> Optional[models.Transcript]:
    """ The transcript with each build's primary alignment chosen (see _choose_alignment). None if it has no
        build left """
    if not transcript:
        return transcript
    genome_builds: dict[str, models.GenomeBuild] = {}
    for genome_build, build in transcript.genome_builds.items():
        if new_build := _choose_alignment(build, official_alignments_only, best_alignment):
            genome_builds[genome_build] = new_build
    if not genome_builds:
        return None
    if all(genome_builds.get(b) is build for b, build in transcript.genome_builds.items()):
        return transcript
    return msgspec.structs.replace(transcript, genome_builds=genome_builds)


class AbstractJSONDataProvider(Interface):
    # All cdot data is 'splign', it's the method used in NCBI/Ensembl GTFs, and we also only pull out 'splign' from UTA
    NCBI_ALN_METHOD = "splign"
    required_version = "1.1"
    # get_tx_exons() converts cdot's stored exon arrays into the list of per-exon dicts
    # (with CIGARs) that biocommons hgvs expects. That conversion is the per-variant hot
    # path, and its input is immutable once loaded/fetched, so each provider instance
    # keeps a small LRU of built results (see get_tx_exons). Size is a per-instance
    # bound on distinct (tx_ac, alt_ac) entries; each entry is just the exon dict list.
    TX_EXONS_CACHE_SIZE = 10_000

    def __init__(self, assemblies: Optional[list[str]] = None, mode=None, cache=None, seqfetcher=None):
        """ assemblies: defaults to ["GRCh37", "GRCh38"]
            seqfetcher defaults to biocommons SeqFetcher()
        """
        if assemblies is None:
            assemblies = ["GRCh37", "GRCh38"]

        super().__init__(mode=mode, cache=cache)
        if seqfetcher:
            try:
                seqfetcher.set_data_provider(self)
            except AttributeError:
                pass
        else:
            seqfetcher = SeqFetcher()
        self.seqfetcher = seqfetcher
        self.assembly_maps = {}
        for assembly_name in assemblies:
            self.assembly_maps[assembly_name] = get_ac_name_map(assembly_name)
        self.assembly_by_contig = {}
        for assembly_name, contig_map in self.assembly_maps.items():
            self.assembly_by_contig.update({contig: assembly_name for contig in contig_map.keys()})
        # Per-instance LRU for get_tx_exons results, keyed (tx_ac, alt_ac). Instance-level
        # (not functools.lru_cache on the method) so the cache dies with the instance and
        # is never shared across providers holding different data.
        self._tx_exons_cache = OrderedDict()


    @abc.abstractmethod
    def _get_transcript(self, tx_ac):
        pass

    def _get_transcripts(self, tx_acs) -> dict:
        """
        Return ``{tx_ac: transcript_data}`` for the given accessions.

        This is the retrieve-many hook: every method that walks a list of transcripts
        (:meth:`get_tx_for_gene`, :meth:`get_tx_ac_tags_for_gene`,
        :meth:`get_tx_for_region`, :meth:`_get_tags_by_tx_ac`) goes through here, so a
        provider that can answer for many accessions at once - a single database query,
        a bulk REST call - only has to override this one method to speed all of them up.

        The default fetches one at a time via :meth:`_get_transcript`, which is what a
        provider holding its transcripts in memory already wants. Duplicate accessions
        collapse (it is keyed by accession) and insertion order follows ``tx_acs``.
        """
        return {tx_ac: self._get_transcript(tx_ac) for tx_ac in tx_acs}

    def get_transcript(self, tx_ac):
        """
        Return cdot's transcript record for a versioned accession (eg ``"NM_000059.4"``),
        or None if the provider doesn't hold it. :class:`JSONDataProvider` and :class:`RESTDataProvider`
        return a :class:`cdot.models.Transcript`. Read fields with ``record["key"]`` or
        ``record.get("key")``, which also work on the plain dict another provider may return.

        The public way for code outside the provider (eg :func:`cdot.hgvs.fix_c_to_p`)
        to read a record's fields, such as ``translation`` and ``genome_builds``.
        """
        return self._get_transcript(tx_ac)

    @abc.abstractmethod
    def _get_gene(self, gene):
        pass

    def get_tx_versions(self, accession: str, genome_build: str = None) -> list[int]:
        """ Return every stored integer version for a versionless transcript accession,
            ascending (eg "NM_000059" -> [3, 4]). Empty list if the accession is unknown.

            If ``genome_build`` is given, restrict to versions that have coordinates in
            that build (an all-builds store can hold versions placeable only in an older
            build). This is the candidate pool the version fallback substitutes among, so
            passing the target build keeps it from substituting a version that can't be
            mapped there - and lets the coordinate-safety check read the absent requested
            version's structure from another build (see
            cdot.hgvs.version_safety.is_version_substitution_safe_by_accession).

            Used by cdot.hgvs.gene_hgvs.resolve_transcript_version() to substitute an
            adjacent version when the requested one isn't available. Subclasses that can
            enumerate their transcripts implement this; the default raises NotImplementedError
            so providers that can't (and callers who don't ask for version fallback) are
            unaffected.
        """
        raise NotImplementedError("This data provider cannot enumerate transcript versions")

    def is_version_substitution_safe(self, accession: str, requested_version: int,
                                     substitute_version: int,
                                     genome_build: str = None,
                                     cited_position: str = None) -> tuple[bool, str]:
        """Deprecated: use :func:`cdot.hgvs.version_safety.is_version_substitution_safe`
        on the two transcript records, or
        :func:`cdot.hgvs.version_safety.is_version_substitution_safe_by_accession` with
        this provider and the two versioned accessions.

        The check only needs the two versions' records, so it lives in
        :mod:`cdot.hgvs.version_safety`. This method delegates there and will be
        removed in a future release.
        """
        warnings.warn(
            "AbstractJSONDataProvider.is_version_substitution_safe() is deprecated; use "
            "cdot.hgvs.version_safety.is_version_substitution_safe(transcript, substitute_transcript, ...) "
            "on the two records, or is_version_substitution_safe_by_accession(provider, "
            "transcript_accession, substitute_transcript_accession, ...)",
            DeprecationWarning, stacklevel=2)
        return version_safety.is_version_substitution_safe_by_accession(
            self, f"{accession}.{requested_version}", f"{accession}.{substitute_version}",
            genome_build=genome_build, cited_position=cited_position)

    def _get_refseqgene_for_lrg(self, lrg):
        """ RefSeqGene (NG_) accession of an LRG (eg 'LRG_1'), None if unknown """
        return None

    def _get_refseqgene_accession(self, alt_ac):
        """ alt_ac if it is a RefSeqGene (NG_), the RefSeqGene of an LRG, otherwise None """
        if alt_ac.startswith("NG_"):
            return alt_ac
        if alt_ac.startswith("LRG_"):
            return self._get_refseqgene_for_lrg(alt_ac)
        return None

    @staticmethod
    def _is_repeated_refseqgene(contig, seen: set) -> bool:
        """ Whether contig is a RefSeqGene (NG_) already in seen, adding it """
        if contig.startswith("NG_"):
            if contig in seen:
                return True
            seen.add(contig)
        return False

    def _get_build_data_for_contig(self, transcript, contig):
        """ The transcript's GenomeBuild for contig: the build of an assembly contig, for a RefSeqGene (NG_,
            the same on every build) the first build that has it. None if neither """
        if assembly := self.assembly_by_contig.get(contig):
            return transcript["genome_builds"].get(assembly)
        for build_data in transcript["genome_builds"].values():
            if contig in (build_data.get("alt_alignments") or {}):
                return build_data
        return None

    def _get_transcript_coordinates_for_contig(self, transcript, alt_ac):
        """ The transcript's alignment on contig ``alt_ac`` (see _get_first_alignment_by_contig), or None
            if the transcript isn't on that contig. ``alt_ac`` can be a RefSeqGene (NG_) or LRG.

            Raises HGVSDataNotAvailableError if ``alt_ac`` is not a contig of any assembly this
            provider was constructed with: the same error biocommons hgvs handles for any other
            missing data (and that get_tx_info raises for a contig the transcript isn't on). """
        contig = alt_ac
        if contig not in self.assembly_by_contig and not (contig := self._get_refseqgene_accession(alt_ac)):
            supported_assemblies = ", ".join(self.assembly_maps.keys())
            raise HGVSDataNotAvailableError(
                f"Contig '{alt_ac}' not supported. Supported assemblies: {supported_assemblies}")

        if build_data := self._get_build_data_for_contig(transcript, contig):
            return self._get_first_alignment_by_contig(build_data).get(contig)
        return None

    @staticmethod
    def _get_first_alignment_by_contig(build_data):
        """ {contig: alignment} with one alignment per contig: the primary one on its contig, otherwise
            the first of ``alt_alignments`` on that contig. This is the alignment get_tx_exons() uses. """
        alignment_by_contig = {}
        for contig, alignment in models.get_alignments(build_data):
            alignment_by_contig.setdefault(contig, alignment)
        return alignment_by_contig

    @staticmethod
    def _get_start_end_strand(alignment):
        strand = 1 if alignment["strand"] == "+" else -1
        start, end = models.get_span(alignment)
        return start, end, strand

    def data_version(self):
        return self.required_version

    def schema_version(self):
        return self.required_version

    def get_assembly_map(self, assembly_name):
        """return a list of accessions for the specified assembly name (e.g., GRCh38.p5) """
        assembly_map = self.assembly_maps.get(assembly_name)
        if assembly_map is None:
            supported_assemblies = ", ".join(self.assembly_maps.keys())
            raise ValueError(f"Assembly '{assembly_name}' not supported. Supported assemblies: {supported_assemblies}")

        return assembly_map

    def sequence_source(self):
        return self.seqfetcher.source

    def get_seq(self, ac, start_i=None, end_i=None):
        """ LRG sequences are fetched as their RefSeq transcript or RefSeqGene """
        if ac.startswith("LRG_"):
            if transcript := self._get_transcript(ac):
                ac = transcript["id"]
            elif refseqgene := self._get_refseqgene_for_lrg(ac):
                ac = refseqgene
        return self.seqfetcher.fetch_seq(ac, start_i, end_i)

    @staticmethod
    def _convert_gap_to_cigar(gap):
        """ Convert a cdot exon gap string to the (transcript-relative) CIGAR biocommons hgvs expects

                gap = 'M196 I1 M61 I1 M181'
                CIGAR = '196=1D61=1D181='
        """

        # This has to/from sequences inverted, so insertion is a deletion
        OP_CONVERSION = {
            "M": "=",
            "I": "D",
            "D": "I",
        }

        cigar_ops = []
        for gap_op in gap.split():
            gap_code = gap_op[0]
            length = int(gap_op[1:])

            cigar_ops.append(str(length) + OP_CONVERSION[gap_code])

        return "".join(cigar_ops)

    def get_tx_exons(self, tx_ac, alt_ac, alt_aln_method):
        """ Exon alignments of ``tx_ac`` on contig ``alt_ac`` in biocommons hgvs form (one dict per
            exon, with a CIGAR). Raises HGVSDataNotAvailableError, as biocommons' UTA provider does,
            if the transcript is unknown or isn't on that contig, for an alt_aln_method other than
            splign, or for a contig outside the provider's assemblies. """
        self._check_alt_aln_method(alt_aln_method)  # raises unless alt_aln_method == splign
        # alt_aln_method is validated above (always splign) so it is not part of the key.
        # Only successful builds are cached: missing data can become available later on
        # providers that fetch lazily (eg RESTDataProvider after prefetch()).
        # Callers get the cached list itself and must not mutate it (biocommons hgvs
        # only reads it; sorted() takes a copy).
        cache_key = (tx_ac, alt_ac)
        if (cached := self._tx_exons_cache.get(cache_key)) is not None:
            self._tx_exons_cache.move_to_end(cache_key)
            return cached

        transcript = self._get_transcript(tx_ac)
        assembly_coordinates = transcript and self._get_transcript_coordinates_for_contig(transcript, alt_ac)
        if not assembly_coordinates:
            raise HGVSDataNotAvailableError(
                f"No tx_exons for (tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})")

        tx_exons = []  # Genomic order
        exons = assembly_coordinates["exons"]
        alt_strand = 1 if assembly_coordinates["strand"] == "+" else -1

        for (alt_start_i, alt_end_i, exon_id, cds_start_i, cds_end_i, gap) in exons:
            # cdot tx_start_i/tx_end_i is 1 based while UTA is 0 based
            tx_start_i = cds_start_i - 1
            tx_end_i = cds_end_i
            if gap is not None:
                cigar = self._convert_gap_to_cigar(gap)
            else:
                length = alt_end_i - alt_start_i  # Will be same for both transcript/genomic
                cigar = str(length) + "="

            exon_data = {
                'tx_ac': tx_ac,
                'alt_ac': alt_ac,
                'alt_strand': alt_strand,
                'alt_aln_method': alt_aln_method,
                'ord': exon_id,
                'tx_start_i': tx_start_i,
                'tx_end_i': tx_end_i,
                'alt_start_i': alt_start_i,
                'alt_end_i': alt_end_i,
                'cigar': cigar,
            }
            tx_exons.append(exon_data)

        # A partial alignment can leave transcript bases unaligned, before the 5' exon or between two
        # exons. biocommons builds transcript coordinates from the exon CIGARs starting at 0 and
        # needs each exon to start where the previous one ends, so give those bases to the 5' exon
        # as a leading transcript-only (D) op, and to the exon before a gap as a trailing one, as
        # UTA does (CIGARs are in transcript order on both strands).
        by_tx = sorted(tx_exons, key=lambda e: e["tx_start_i"])
        first_exon = by_tx[0]
        if unaligned := first_exon["tx_start_i"]:
            first_exon["cigar"] = f"{unaligned}D" + first_exon["cigar"]
            first_exon["tx_start_i"] = 0
        for exon, next_exon in zip(by_tx, by_tx[1:]):
            if unaligned := next_exon["tx_start_i"] - exon["tx_end_i"]:
                exon["cigar"] += f"{unaligned}D"
                exon["tx_end_i"] = next_exon["tx_start_i"]

        self._tx_exons_cache[cache_key] = tx_exons
        if len(self._tx_exons_cache) > self.TX_EXONS_CACHE_SIZE:
            self._tx_exons_cache.popitem(last=False)
        return tx_exons

    def get_tx_identity_info(self, tx_ac):
        """ Raises HGVSDataNotAvailableError for an unknown transcript, as biocommons' UTA provider does """
        # Get any transcript as it's assembly independent
        transcript = self._get_transcript(tx_ac)
        if not transcript:
            raise HGVSDataNotAvailableError(f"No transcript definition for (tx_ac={tx_ac})")

        tx_info = self._get_transcript_info(transcript)

        # Only the exon lengths are used, and those are the same in every build the transcript is
        # on, so take the exons of whichever build comes first (an empty list if it is on none).
        build_coordinates = next(iter(transcript["genome_builds"].values()), None)
        exons = build_coordinates["exons"] if build_coordinates else []

        # The lengths have to add up to the transcript's length, so unaligned transcript bases
        # count towards the same exon get_tx_exons gives them to: each exon runs from the end of
        # the one before it (0 for the first) to the base before the next one starts.
        tx_ordered_exons = sorted(exons, key=lambda e: e[3])
        ends = [ex[3] - 1 for ex in tx_ordered_exons[1:]] + [ex[4] for ex in tx_ordered_exons[-1:]]
        tx_info["lengths"] = [end - start for start, end in zip([0] + ends, ends)]
        tx_info["tx_ac"] = tx_ac
        tx_info["alt_ac"] = tx_ac  # Same again
        tx_info["alt_aln_method"] = "transcript"
        return tx_info

    @staticmethod
    def _get_transcript_info(transcript):
        gene_name = transcript["gene_name"]
        cds_start_i = transcript.get("start_codon")
        cds_end_i = transcript.get("stop_codon")
        return {
            "hgnc": gene_name,
            "cds_start_i": cds_start_i,
            "cds_end_i": cds_end_i,
        }

    def get_tx_info(self, tx_ac, alt_ac, alt_aln_method):
        self._check_alt_aln_method(alt_aln_method)

        if transcript := self._get_transcript(tx_ac):
            if self._get_transcript_coordinates_for_contig(transcript, alt_ac):
                tx_info = self._get_transcript_info(transcript)
                tx_info["tx_ac"] = tx_ac
                tx_info["alt_ac"] = alt_ac
                tx_info["alt_aln_method"] = self.NCBI_ALN_METHOD
                return tx_info

        raise HGVSDataNotAvailableError(
            f"No tx_info for (tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})"
        )

    def get_tx_mapping_options(self, tx_ac):
        mapping_options = []
        if transcript := self._get_transcript(tx_ac):
            refseqgenes = set()  # A RefSeqGene (NG_) is in every build, list it once
            for build_coordinates in transcript["genome_builds"].values():
                for contig in self._get_first_alignment_by_contig(build_coordinates):
                    if self._is_repeated_refseqgene(contig, refseqgenes):
                        continue
                    mo = {
                        "tx_ac": tx_ac,
                        "alt_ac": contig,
                        "alt_aln_method": self.NCBI_ALN_METHOD,
                    }
                    mapping_options.append(mo)
        return mapping_options

    def get_acs_for_protein_seq(self, seq):
        """ For biocommons, do not call this directly. Returns only the MD5-based accession
            (``MD5_<md5 of seq>``), as cdot has no protein sequence index.

            This copies biocommons' UTA provider, which returns any protein accessions with that
            sequence followed by ``"MD5_" + seq_md5(seq)``, so the list is never empty. The only
            caller is biocommons ``RefTranscriptData`` (used by ``c_to_p``), which takes ``[0]``
            when ``get_pro_ac_for_tx_ac`` gives no protein accession, so returning ``[]`` would
            raise ``IndexError``. With UTA this is how an Ensembl transcript (which has no protein
            accession there) gets the RefSeq protein accession with the same sequence, so it is
            unlikely to be removed from biocommons. """
        return ["MD5_" + seq_md5(seq)]

    def get_gene_info(self, gene):
        gene_info = None
        if g := self._get_gene(gene):
            # UTA produces aliases that look like '{DCML,IMD21,MONOMAC,NFE1B}'
            uta_style_aliases = '{' + g["aliases"].replace(" ", "") + '}'
            gene_info = {
                "hgnc": g["gene_symbol"],
                "maploc": g["map_location"],
                "descr": g["description"],
                "summary": g["summary"],
                "aliases": uta_style_aliases,
                "added": None,  # Don't know where this is stored/comes from (hgnc?)
            }
        return gene_info

    def get_pro_ac_for_tx_ac(self, tx_ac):
        """ The LRG protein (eg LRG_1p1) for an LRG transcript (LRG_1t1) """
        pro_ac = None
        if transcript := self._get_transcript(tx_ac):
            if tx_ac.startswith("LRG_"):
                pro_ac = transcript.get("lrg_protein")
            pro_ac = pro_ac or transcript.get("protein")
        return pro_ac

    def get_similar_transcripts(self, tx_ac):
        """ UTA specific functionality that uses tx_similarity_v table
            This is not used by the HGVS library """
        raise NotImplementedError()

    def get_alignments_for_region(self, alt_ac, start_i, end_i, alt_aln_method=None):
        """ Prefer to use get_tx_for_region as this may be removed/deprecated
            This is never called externally, only used to implement get_tx_for_region in UTA data provider. """
        if alt_aln_method is None:
            alt_aln_method = self.NCBI_ALN_METHOD
        return self.get_tx_for_region(alt_ac, alt_aln_method, start_i, end_i)

    def _check_alt_aln_method(self, alt_aln_method):
        if alt_aln_method != self.NCBI_ALN_METHOD:
            raise HGVSDataNotAvailableError(f"cdot only supports alt_aln_method={self.NCBI_ALN_METHOD}")

    @abc.abstractmethod
    def get_tx_for_gene(self, gene):
        pass

    @abc.abstractmethod
    def get_tx_for_region(self, alt_ac, alt_aln_method, start_i, end_i):
        pass

    def _validate_schema_compatibility(self, json_schema_version: str):
        """ Raise an error if versions out of sync """
        cdot_client_data_schema_int = get_data_schema_int(__version__)
        cdot_data_schema_version = get_data_schema_int(json_schema_version)
        if cdot_client_data_schema_int < cdot_data_schema_version:
            raise ValueError(f"This cdot client ({__version__}) cannot read {json_schema_version=} - please upgrade.")

class LocalDataProvider(AbstractJSONDataProvider):
    """ For JSON and Redis providers (implemented in cdot_rest)
        https://github.com/SACGF/cdot_rest - cdot_rest.redis_data_provider.RedisDataProvider """

    @abc.abstractmethod
    def _get_transcript_ids_for_gene(self, gene):
        pass

    @abc.abstractmethod
    def _get_contig_interval_tree(self, alt_ac):
        pass

    def get_tx_for_gene(self, gene):
        """ return transcript info records for supplied gene, in order of decreasing length """

        tx_list = []  # Store in tuples with length, so we can sort before returning
        for transcript_id, transcript_data in self._get_transcripts(self._get_transcript_ids_for_gene(gene)).items():
            cds_start_i = transcript_data.get("start_codon")
            cds_end_i = transcript_data.get("stop_codon")
            # Return the canonical versioned accession from the record (matching
            # get_tx_ac_tags_for_gene), falling back to the id we already have if
            # absent. For versionless-id providers this yields eg "NM_000059.4"
            # rather than "NM_000059"; for already-versioned providers (eg
            # JSONDataProvider) it equals transcript_id, so it's a no-op.
            accession = transcript_data.get("id") or transcript_id
            refseqgenes = set()  # A RefSeqGene (NG_) is in every build, list it once
            for build_data in transcript_data["genome_builds"].values():
                for contig, alignment in self._get_first_alignment_by_contig(build_data).items():
                    if self._is_repeated_refseqgene(contig, refseqgenes):
                        continue
                    tx_start, tx_end, _ = self._get_start_end_strand(alignment)
                    length = tx_end - tx_start
                    tx_data = {
                        "hgnc": gene,
                        "cds_start_i": cds_start_i,
                        "cds_end_i": cds_end_i,
                        "tx_ac": accession,
                        "alt_ac": contig,
                        "alt_aln_method": self.NCBI_ALN_METHOD,
                    }
                    tx_list.append((length, tx_data))

        return [x[1] for x in sorted(tx_list, key=lambda x: x[0], reverse=True)]

    def _get_transcript_tags(self, tx_ac: str, transcript_data: dict, genome_build: str) -> list[str]:
        """
        Return the tag list for a single transcript in the given genome build.

        The default implementation reads the comma-separated ``tag`` field from
        the cdot JSON (e.g. ``"MANE_Select,basic"`` → ``["MANE_Select", "basic"]``).

        Override this method in a subclass to supplement or replace the cdot tag
        data with information from an external source (e.g. a database table that
        stores MANE/canonical status separately from the transcript JSON).  The
        override receives the accession, the full transcript dict, and the build
        name, so it can fall back to the cdot data when the external source has no
        entry. (To batch the transcript retrieval that feeds this, override
        :meth:`_get_transcripts`; to answer the tags themselves for many accessions
        in one query, override :meth:`_get_tags_by_tx_ac`.)

        Example override (Django)::

            def _get_transcript_tags(self, tx_ac, transcript_data, genome_build):
                tags = super()._get_transcript_tags(tx_ac, transcript_data, genome_build)
                if not tags:
                    # supplement from DB MANE table
                    tags = MyMANEModel.tags_for(tx_ac, genome_build)
                return tags
        """
        build_data = transcript_data["genome_builds"].get(genome_build, {})
        tag_str = build_data.get("tag", "")
        return [t.strip() for t in tag_str.split(",") if t.strip()] if tag_str else []

    def _get_tags_by_tx_ac(self, tx_acs: list[str], genome_build: str) -> dict[str, list[str]]:
        """
        Return {tx_ac: tags} for the given accessions in the given genome build.

        The default retrieves the transcripts in one go with :meth:`_get_transcripts`
        and reads each one's tags with :meth:`_get_transcript_tags`, so a provider
        that overrides :meth:`_get_transcripts` already answers this in a single
        query - there is no need to override this method just to avoid the N+1.

        Override this one when the tags live somewhere other than the transcript
        JSON and can be answered for all accessions at once (e.g. a Django provider
        with a MANE table), which saves retrieving the transcripts at all.
        """
        return {tx_ac: self._get_transcript_tags(tx_ac, transcript_data, genome_build)
                for tx_ac, transcript_data in self._get_transcripts(tx_acs).items()}

    def get_tx_ac_tags_for_gene(self, gene: str, genome_build: str) -> list[tuple[str, list[str]]]:
        """
        Return [(tx_ac, tags), ...] for all transcripts of the given gene in the
        given genome build, sorted by decreasing transcript length.

        tags is a list of tag strings (e.g. ['MANE_Select', 'basic']).
        Empty list if the transcript has no tags for that build.

        Tag data comes from :meth:`_get_tags_by_tx_ac` (which by default defers to
        the per-transcript :meth:`_get_transcript_tags`); either can be overridden
        in subclasses to supplement the cdot JSON with an external source.

        The accession ranked, looked up and returned is the canonical versioned
        accession from the record (``transcript_data["id"]``, e.g.
        ``"NM_000059.4"``), not the id yielded by
        :meth:`_get_transcript_ids_for_gene` (which may be versionless, e.g.
        ``"NM_000059"``). When a record has no ``"id"`` we fall back to the id in
        hand. Providers whose ids are already versioned (e.g. JSONDataProvider)
        are unaffected, as ``transcript_data["id"]`` equals that id.
        """
        lengths = []
        for transcript_id, transcript_data in self._get_transcripts(self._get_transcript_ids_for_gene(gene)).items():
            build_data = transcript_data["genome_builds"].get(genome_build)
            if build_data is None:
                continue
            # Rank/look-up/return the canonical versioned accession from the
            # record, falling back to the id we already have if absent.
            accession = transcript_data.get("id") or transcript_id
            # Spliced (exonic) transcript length - the sum of exon lengths, NOT
            # the genomic span (which would include introns). Exons are
            # [alt_start, alt_end, ...] so each exon's length is alt_end - alt_start.
            length = sum(exon[1] - exon[0] for exon in build_data["exons"])
            lengths.append((length, accession))

        tags_by_ac = self._get_tags_by_tx_ac([tx_ac for _, tx_ac in lengths], genome_build)
        lengths.sort(key=lambda x: x[0], reverse=True)
        return [(tx_ac, tags_by_ac.get(tx_ac, [])) for _, tx_ac in lengths]

    def get_tx_for_region(self, alt_ac, alt_aln_method, start_i, end_i):
        """ return transcripts that overlap given region

            ``tx_ac`` is the canonical versioned accession from the record
            (``transcript_data["id"]``, eg ``"NM_000059.4"``), as in :meth:`get_tx_for_gene` and
            :meth:`get_tx_ac_tags_for_gene`, falling back to the id from the interval tree (which
            may be versionless on some providers) when a record has no ``"id"``. """

        if alt_aln_method != self.NCBI_ALN_METHOD:
            return []  # no alignments by that method, as UTA returns

        tx_list = []
        contig = self._get_refseqgene_accession(alt_ac) or alt_ac
        contig_iv_tree = self._get_contig_interval_tree(contig)
        transcript_ids = [interval.data for interval in contig_iv_tree[start_i:end_i+1]]
        for transcript_id, transcript_data in self._get_transcripts(transcript_ids).items():
            if not (build_data := self._get_build_data_for_contig(transcript_data, contig)):
                continue
            # Each alignment on the contig that overlaps the region (a transcript can be on a contig twice)
            for alignment_contig, alignment in models.get_alignments(build_data):
                if alignment_contig != contig:
                    continue
                tx_start, tx_end, strand = self._get_start_end_strand(alignment)
                if tx_start > end_i or tx_end <= start_i:
                    continue
                tx_list.append({
                    "alt_ac": alt_ac,
                    "alt_aln_method": self.NCBI_ALN_METHOD,
                    "alt_strand": strand,
                    "start_i": tx_start,
                    "end_i": tx_end,
                    "tx_ac": transcript_data.get("id") or transcript_id,
                })
        return tx_list

    @staticmethod
    def _get_tx_by_gene_and_intervals(transcript_iter_items):
        # The region query works on exons, but storing all of these makes the interval tree huge
        # So we just store the start/end of each transcript ID, then look up the exons at retrieval time

        tx_by_gene = defaultdict(set)
        tx_intervals = defaultdict(IntervalTree)
        for transcript_id, transcript_data in transcript_iter_items:
            if gene_name := transcript_data['gene_name']:
                tx_by_gene[gene_name].add(transcript_id)

            for build_data in transcript_data["genome_builds"].values():
                for contig, alignment in models.get_alignments(build_data):
                    tx_start, tx_end = models.get_span(alignment)
                    tx_intervals[contig][tx_start:tx_end] = transcript_id
        return tx_by_gene, tx_intervals

    @staticmethod
    def _get_tx_versions_by_accession(transcript_iter_items):
        """ {versionless accession: [(version, transcript), ...]} sorted by version, for
            get_tx_versions(). Transcript IDs without an integer version after the last
            dot are left out. """
        tx_versions = defaultdict(list)
        for transcript_id, transcript_data in transcript_iter_items:
            base, _dot, version = transcript_id.rpartition(".")
            if version.isdigit():
                tx_versions[base].append((int(version), transcript_data))
        for versions in tx_versions.values():
            versions.sort(key=lambda version_transcript: version_transcript[0])
        return dict(tx_versions)


class JSONDataProvider(LocalDataProvider):
    """ Biocommons hgvs data provider that loads cdot JSON(.gz) files into memory.

        Loads every file in ``file_or_filename_list`` up front and answers all queries from memory
        (gene and region lookups build an interval tree lazily on first use), so it is fast and
        offline but holds the whole data set in memory. Files for several builds, or RefSeq and
        Ensembl together, can be loaded at once; a later file's transcripts replace an earlier
        file's on the same accession. Add the RefSeqGene file (eg ``cdot-0.2.39.refseqgene.json.gz``,
        in any position in the list) to use RefSeqGene (``NG_``) and LRG contigs.

        Example::

            from hgvs.assemblymapper import AssemblyMapper
            from cdot.hgvs.dataproviders import JSONDataProvider

            hdp = JSONDataProvider(["cdot-0.2.39.refseq.GRCh38.json.gz"])
            am = AssemblyMapper(hdp, assembly_name="GRCh38", alt_aln_method="splign")

        :param file_or_filename_list: cdot JSON files to load, each a filename (``.json`` or
            ``.json.gz``) or an open binary file object (see :func:`cdot.models.load`)
        :param mode: biocommons :class:`hgvs.dataproviders.interface.Interface` cache mode, passed
            straight through. ``None`` (default) memoises each query method in an in-memory LRU
            cache for the life of the provider. The other modes use a persistent cache file named
            by ``cache``: ``"learn"`` serves hits from the file and writes every miss to it,
            ``"run"`` serves only from the file and raises on a miss, ``"verify"`` runs every
            query and raises if the result differs from the file. Of little use with a local JSON
            provider, which is already fast and offline; they exist for recording fixtures
        :param cache: filename of the persistent cache for the ``"learn"``, ``"run"`` and
            ``"verify"`` modes (a :class:`hgvs.utils.PersistentDict.PersistentDict`). Ignored
            when ``mode`` is ``None``
        :param seqfetcher: where transcript and genomic sequences come from, anything with a
            ``fetch_seq(ac, start_i, end_i)`` method such as biocommons
            :class:`hgvs.dataproviders.seqfetcher.SeqFetcher` (the default: SeqRepo if
            ``HGVS_SEQREPO_DIR`` is set, otherwise NCBI over the network), cdot's
            :class:`FastaSeqFetcher` (a local genome FASTA) or :class:`ChainedSeqFetcher`. If it
            has ``set_data_provider`` that is called with this provider, which cdot's
            transcript-building fetchers need
        :param official_alignments_only: use only alignments from official releases (RefSeq, Ensembl, UTA), not
            those cdot made itself (``aligned_by``, see :class:`cdot.models.GenomeBuild`). A build cdot aligned
            uses its first ``alt_alignments`` (eg a patch scaffold) instead, or is left out if it has none
        :param best_alignment: on each build, make the alignment closest to the genome (fewest differences in
            its ``genome_mismatch.alignment``) the primary one, even if it is on a patch or alt locus scaffold.
            Of equally close alignments the first is used. By default the primary alignment is the data's,
            which is on a chromosome whenever the transcript has an alignment on one. Needs data >= 0.2.41
    """
    def __init__(self, file_or_filename_list: Iterable[Union[str, IO[bytes]]], mode: Optional[str] = None,
                 cache: Optional[str] = None, seqfetcher=None, official_alignments_only: bool = False,
                 best_alignment: bool = False):
        assemblies = set()
        self.transcripts = {}
        self.genes = {}
        self.refseqgene = {}
        for file_or_filename in file_or_filename_list:
            # msgspec decodes ~2.5x faster than json.load and into more compact typed
            # structs (see cdot/models.py). The structs are dict-read-compatible, so the
            # rest of the provider is unchanged and consumers see identical output.
            data = models.load(file_or_filename)
            if data.transcripts:  # The RefSeqGene file has none, its builds are only of the NG_ placements
                assemblies.update(data.genome_builds)
            self.transcripts.update(data.transcripts)
            if genes := data.genes:
                for g in genes.values():
                    if gene_symbol := g.gene_symbol:
                        self.genes[gene_symbol] = g
            self.refseqgene.update(data.refseqgene)
            cdot_data_version_str = data.cdot_version
            self._validate_schema_compatibility(cdot_data_version_str)
            self.cdot_data_version = tuple(int(v) for v in cdot_data_version_str.split("."))
            if best_alignment and data.transcripts:
                _check_best_alignment_data_version(cdot_data_version_str)
        if official_alignments_only or best_alignment:
            self.transcripts = {tx_ac: t for tx_ac, transcript in self.transcripts.items()
                                if (t := _choose_alignments(transcript, official_alignments_only, best_alignment))}
        self._add_refseqgene_alignments()

        super().__init__(assemblies=assemblies, mode=mode, cache=cache, seqfetcher=seqfetcher)

    def _add_refseqgene_alignments(self):
        """ Puts the RefSeqGene file's transcript alignments on each NG_ in the transcript's alt_alignments, on its
            first build, which is where the NG_/LRG lookups look for them """
        for accession, refseqgene in self.refseqgene.items():
            for transcript_accession, alignments in (refseqgene.transcripts or {}).items():
                if transcript := self.transcripts.get(transcript_accession):
                    build_data = next(iter(transcript.genome_builds.values()))
                    if build_data.alt_alignments is None:
                        build_data.alt_alignments = {}
                    build_data.alt_alignments[accession] = alignments

    def _get_transcript(self, tx_ac):
        transcript = self.transcripts.get(tx_ac)
        if transcript is None and tx_ac.startswith("LRG_"):
            if transcript_accession := self._transcript_accession_by_lrg.get(tx_ac):
                transcript = self.transcripts[transcript_accession]
        return transcript

    def _get_refseqgene_for_lrg(self, lrg):
        return self._refseqgene_by_lrg.get(lrg)

    @lazy
    def _transcript_accession_by_lrg(self):
        return {transcript.lrg: transcript_accession for transcript_accession, transcript in self.transcripts.items()
                if transcript.lrg}

    @lazy
    def _refseqgene_by_lrg(self):
        return {refseqgene.lrg: accession for accession, refseqgene in self.refseqgene.items() if refseqgene.lrg}

    def get_tx_versions(self, accession: str, genome_build: str = None) -> list[int]:
        versions = []
        for version, transcript in self._tx_versions_by_accession.get(accession, ()):
            if genome_build is not None and genome_build not in transcript["genome_builds"]:
                continue
            versions.append(version)
        return versions

    def _get_gene(self, gene):
        return self.genes.get(gene)

    def _get_transcript_ids_for_gene(self, gene):
        tx_by_gene, _ = self._tx_by_gene_and_intervals
        return tx_by_gene[gene]

    def _get_contig_interval_tree(self, alt_ac):
        _, tx_intervals = self._tx_by_gene_and_intervals
        return tx_intervals[alt_ac]

    def get_pro_ac_for_tx_ac(self, tx_ac):
        if self.cdot_data_version < (0, 2, 8):
            cdot_version = '.'.join(str(v) for v in self.cdot_data_version)
            msg = f"ProteinID not in your JSON data version '{cdot_version}'. " \
                  "Please use data generated from cdot >= 0.2.8"
            raise NotImplementedError(msg)
        return super().get_pro_ac_for_tx_ac(tx_ac)

    @lazy
    def _tx_by_gene_and_intervals(self):
        return self._get_tx_by_gene_and_intervals(self.transcripts.items())

    @lazy
    def _tx_versions_by_accession(self):
        return self._get_tx_versions_by_accession(self.transcripts.items())

    def get_gene_info(self, gene):
        if self.cdot_data_version < (0, 2, 10):
            cdot_version = '.'.join(str(v) for v in self.cdot_data_version)
            msg = f"Gene Info not in your JSON data version '{cdot_version}'. " \
                  "Please use data generated from cdot >= 0.2.10"
            raise NotImplementedError(msg)
        return super().get_gene_info(gene)


class RESTDataProvider(AbstractJSONDataProvider):
    """ Biocommons hgvs data provider that queries a cdot REST server (https://cdotlib.org by default).

        Nothing to download: each transcript or gene is fetched from the server the first time it is
        needed (one ``/transcript/<ac>`` request, then every query about that transcript is answered
        from the record kept in memory) so the first variant on a transcript costs a round trip and
        later ones don't. For bulk work, :meth:`prefetch` or :meth:`prefetch_from_hgvs` warm the
        cache for a whole list of accessions in a few batch requests. A 404 is remembered as
        "not held"; any other HTTP error raises :class:`requests.HTTPError` and is not cached. The
        REST API is documented at https://cdotlib.org/static/api-docs.html

        Example::

            from hgvs.assemblymapper import AssemblyMapper
            from cdot.hgvs.dataproviders import RESTDataProvider

            hdp = RESTDataProvider()
            am = AssemblyMapper(hdp, assembly_name="GRCh38", alt_aln_method="splign")

        :param url: base URL of the cdot REST server, no trailing slash. Default cdotlib.org
        :param secure: when ``url`` is not given, use ``https://`` (default) or ``http://`` for
            cdotlib.org
        :param mode: biocommons :class:`hgvs.dataproviders.interface.Interface` cache mode, passed
            straight through. ``None`` (default) memoises each query method in an in-memory LRU
            cache for the life of the provider. The other modes use a persistent cache file named
            by ``cache``: ``"learn"`` serves hits from the file and writes every miss to it,
            ``"run"`` serves only from the file and raises on a miss, ``"verify"`` runs every
            query and raises if the result differs from the file. ``"learn"`` then ``"run"`` lets
            a fixed set of variants be re-processed without the server
        :param cache: filename of the persistent cache for the ``"learn"``, ``"run"`` and
            ``"verify"`` modes (a :class:`hgvs.utils.PersistentDict.PersistentDict`). Ignored
            when ``mode`` is ``None``
        :param seqfetcher: where transcript and genomic sequences come from, anything with a
            ``fetch_seq(ac, start_i, end_i)`` method such as biocommons
            :class:`hgvs.dataproviders.seqfetcher.SeqFetcher` (the default: SeqRepo if
            ``HGVS_SEQREPO_DIR`` is set, otherwise NCBI over the network), cdot's
            :class:`FastaSeqFetcher` (a local genome FASTA) or :class:`ChainedSeqFetcher`. If it
            has ``set_data_provider`` that is called with this provider, which cdot's
            transcript-building fetchers need
        :param assemblies: genome builds whose contigs are recognised, default
            :attr:`DEFAULT_ASSEMBLIES` (the builds cdotlib.org serves)
        :param timeout: seconds to wait on the server (connect and read) before raising
            :class:`requests.Timeout`; ``None`` waits forever. Default :attr:`DEFAULT_TIMEOUT`
        :param session: :class:`requests.Session` to use (eg to set headers, proxies or retries);
            default creates one
        :param official_alignments_only: as for :class:`JSONDataProvider`, applied to the transcripts the
            server returns. :meth:`get_tx_for_gene` and :meth:`get_tx_for_region` are answered by the server
            and still include the alignments cdot made
        :param best_alignment: as for :class:`JSONDataProvider`, applied to the transcripts the server returns
    """
    # Genome builds served by cdotlib.org
    DEFAULT_ASSEMBLIES = ["GRCh37", "GRCh38", "T2T-CHM13v2.0"]
    # Seconds - passed to requests as both the connect and read timeout
    DEFAULT_TIMEOUT = 30
    # First data release with LRGs and RefSeqGenes (NG_)
    LRG_DATA_VERSION = (0, 2, 38)

    def __init__(self, url: Optional[str] = None, secure: bool = True, mode: Optional[str] = None,
                 cache: Optional[str] = None, seqfetcher=None, assemblies: Optional[list[str]] = None,
                 timeout: Optional[float] = DEFAULT_TIMEOUT, session: Optional[requests.Session] = None,
                 official_alignments_only: bool = False, best_alignment: bool = False):
        if assemblies is None:
            assemblies = self.DEFAULT_ASSEMBLIES
        super().__init__(assemblies=assemblies, mode=mode, cache=cache, seqfetcher=seqfetcher)
        if url is None:
            if secure:
                url = "https://cdotlib.org"
            else:
                url = "http://cdotlib.org"
        self.url = url
        self.timeout = timeout
        if session is None:
            session = requests.Session()
        self.session = session
        self.official_alignments_only = official_alignments_only
        self.best_alignment = best_alignment
        self.transcripts = {}
        self.genes = {}
        self.refseqgene_by_lrg = {}

    def _get_from_url(self, url):
        """ Returns the parsed JSON response, or None if the server says it doesn't exist (404).

            Any other non-ok status raises requests.HTTPError, so callers never mistake a
            transient failure (eg 429/503) for a missing record and cache it.
        """
        response = self.session.get(url, timeout=self.timeout)
        if response.status_code == 404:
            return None
        if not response.ok:
            response.raise_for_status()
        if 'application/json' in response.headers.get('Content-Type', ''):
            return response.json()
        raise ValueError("Non-json response received for '%s' - are you behind a firewall?" % url)

    def _post_to_url(self, url, json_body):
        """ POST helper mirroring _get_from_url.

            Returns the parsed JSON response, or None if the endpoint is absent (404/405) so
            the caller can fall back to an older code path. Any other non-ok status raises.
        """
        response = self.session.post(url, json=json_body, timeout=self.timeout)
        if response.status_code in (404, 405):
            return None  # Server predates this endpoint - caller falls back
        if not response.ok:
            response.raise_for_status()
        if 'application/json' in response.headers.get('Content-Type', ''):
            return response.json()
        raise ValueError("Non-json response received for '%s' - are you behind a firewall?" % url)

    @lazy
    def capabilities(self) -> dict:
        """ What the server supports, from its ``/capabilities`` endpoint: ``features`` (eg "lrg") and the
            ``data_version`` it has loaded (None while loading). {} for a server without the endpoint """
        return self._get_from_url(self.url + "/capabilities") or {}

    def _check_lrg_supported(self):
        """ Raise HGVSDataNotAvailableError if the server can't serve LRGs, rather than LRGs looking
            like they don't exist """
        data_version = self.capabilities.get("data_version")
        if "lrg" not in self.capabilities.get("features", []) or \
                (data_version and tuple(int(v) for v in data_version.split(".")) < self.LRG_DATA_VERSION):
            raise HGVSDataNotAvailableError(
                f"cdot REST server '{self.url}' does not support LRGs (needs the 'lrg' feature and data "
                f">= {'.'.join(map(str, self.LRG_DATA_VERSION))}, server has {self.capabilities})")

    def _cache_transcript(self, tx_ac: str, transcript_dict: Optional[dict]) -> Optional[models.Transcript]:
        """ Stores (and returns) a transcript from the server as a models.Transcript, like JSONDataProvider
            holds, None for a 404 """
        transcript = transcript_dict and models.transcript_from_dict(transcript_dict)
        if self.official_alignments_only or self.best_alignment:
            if self.best_alignment and (data_version := self.capabilities.get("data_version")):
                _check_best_alignment_data_version(data_version)
            transcript = _choose_alignments(transcript, self.official_alignments_only, self.best_alignment)
        self.transcripts[tx_ac] = transcript
        return transcript

    def _get_transcript(self, tx_ac):
        # We store None for 404 on REST (_get_from_url raises for other errors, so they aren't cached)
        if tx_ac in self.transcripts:
            return self.transcripts[tx_ac]

        if tx_ac.startswith("LRG_"):
            self._check_lrg_supported()
        return self._cache_transcript(tx_ac, self._get_from_url(self.url + "/transcript/" + tx_ac))

    def _get_refseqgene_for_lrg(self, lrg):
        # We store None for 404, like _get_transcript
        if lrg not in self.refseqgene_by_lrg:
            self._check_lrg_supported()
            refseqgene = self._get_from_url(self.url + "/refseqgene/" + lrg)
            self.refseqgene_by_lrg[lrg] = refseqgene and refseqgene["accession"]
        return self.refseqgene_by_lrg[lrg]

    def get_tx_versions(self, accession: str, genome_build: str = None) -> list[int]:
        """ For a versionless accession (eg "NM_000059") the /transcript/<ac> endpoint returns
            an object containing every stored version, keyed by full accession. We parse the
            versions out and warm the cache with each versioned transcript as a bonus (so a
            following _get_transcript() for the chosen version is a hit).

            If genome_build is given, only versions with coordinates in that build are
            returned (the cache is still warmed with all of them, so the cross-build
            structural safety check can read an absent version's structure).
            See https://cdotlib.org/static/api-docs.html
        """
        versions = []
        if data := self._get_from_url(self.url + "/transcript/" + accession):
            for full_ac, transcript in data.items():
                transcript = self._cache_transcript(full_ac, transcript)  # warm cache
                _base, _dot, version = full_ac.rpartition(".")
                if not version.isdigit():
                    continue
                if transcript is None or (genome_build is not None and genome_build not in transcript["genome_builds"]):
                    continue
                versions.append(int(version))
        return sorted(versions)

    # Default ids-per-request for the batch endpoint. The server caps how many
    # accessions one POST /transcripts may carry (too many -> 413/414 or a server
    # error), so we chunk rather than sending the whole list at once. Conservative
    # enough for the public cdotlib.org server; tune via prefetch(batch_size=...).
    PREFETCH_BATCH_SIZE = 1000

    def prefetch(self, tx_acs, batch=True, batch_size=None, max_workers=10):
        """ Read-ahead cache warming: populate self.transcripts up front.

            The biocommons HGVS Interface is one-transcript-at-a-time, and each c_to_g makes a
            single /transcript/<ac> call that's then reused for get_tx_info/get_tx_exons/etc.
            When you know the transcripts up front (eg bulk HGVS processing) calling this first
            means every later _get_transcript() is a cache hit - no Interface change required.

            By default this POSTs the accession list to the batch /transcripts endpoint in
            chunks of ``batch_size`` (default :attr:`PREFETCH_BATCH_SIZE`), because the server
            limits how many ids one request may carry - sending all of them at once fails on
            large inputs (eg whole-ClinVar warming). If a chunk is still rejected as too large
            (HTTP 413/414) the chunk size is automatically halved and retried, so callers don't
            have to know the server's exact limit. Accessions may be versionless (eg
            "NM_000059"), in which case the server expands them to every available version -
            useful for warming the version-bump path. Servers without the batch endpoint fall
            back to a concurrent thread-pool of single /transcript/<ac> requests (set
            batch=False to force this).

            Already-cached accessions are skipped. Missing/404 transcripts are stored as None,
            matching _get_transcript. In the concurrent fallback, an accession whose request fails
            for any other reason is left uncached, so a later _get_transcript retries it.
            Returns the number of transcripts added to the cache.
        """
        to_fetch = sorted(ac for ac in tx_acs if ac not in self.transcripts)
        if not to_fetch:
            return 0
        if not batch:
            return self._prefetch_concurrent(set(to_fetch), max_workers=max_workers)

        size = batch_size or self.PREFETCH_BATCH_SIZE
        added = 0
        i = 0
        while i < len(to_fetch):
            chunk = to_fetch[i:i + size]
            try:
                data = self._post_to_url(self.url + "/transcripts", {"ids": chunk})
            except requests.HTTPError as e:
                status = e.response.status_code if e.response is not None else None
                if status in (413, 414) and size > 1:
                    size = max(1, size // 2)  # request too large - shrink and retry this chunk
                    continue
                raise
            if data is None:
                # No batch endpoint on this server - fall back to concurrent singles for the rest.
                return added + self._prefetch_concurrent(set(to_fetch[i:]), max_workers=max_workers)
            # Keyed by full accession: versionless ids expand to all their versions,
            # versioned misses come back as null. Drop straight into the cache.
            for tx_ac, transcript in data.items():
                self._cache_transcript(tx_ac, transcript)
            added += len(data)
            i += len(chunk)
        return added

    def _prefetch_concurrent(self, to_fetch, max_workers=10):
        """ Fallback pre-warm: fire one /transcript/<ac> per accession concurrently. Turns N
            sequential round-trips into ceil(N/max_workers) waves. Used when the server has no
            batch endpoint. Versionless accessions aren't expanded here - pass exact versions.
        """
        from concurrent.futures import ThreadPoolExecutor

        _failed = object()

        def _fetch(tx_ac):
            try:
                # None here means 404, which is cached like _get_transcript does
                return tx_ac, self._get_from_url(self.url + "/transcript/" + tx_ac)
            except Exception:
                # A failed prefetch must not be fatal. Leave it out of the cache, so a
                # later _get_transcript retries (and raises if it still fails).
                return tx_ac, _failed

        added = 0
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            for tx_ac, transcript in executor.map(_fetch, to_fetch):
                if transcript is _failed:
                    continue
                self._cache_transcript(tx_ac, transcript)
                added += 1
        return added

    def prefetch_from_hgvs(self, hgvs_strings, clean=True, **kwargs):
        """ Convenience wrapper: extract transcript accessions from HGVS strings and prefetch.

            Runs clean_hgvs() first (pure string, no provider) so messy input still yields a
            usable accession, then warms the cache for every distinct transcript accession.
            Non-transcript references (gene-only HGVS, genomic NC_ contigs) are skipped.

            Versions are kept as-is, so "NM_000059:c.1A>G" (no version) prefetches every
            available version in one round-trip - the input the version-bump path needs.

            Extra kwargs (batch, max_workers) are passed through to prefetch().
            Returns the number of transcripts added to the cache.
        """
        from cdot.hgvs.clean import clean_hgvs

        accessions = set()
        for hgvs_string in hgvs_strings:
            if clean:
                hgvs_string, _fixes = clean_hgvs(hgvs_string)
            if accession := self._accession_from_hgvs(hgvs_string):
                accessions.add(accession)
        return self.prefetch(accessions, **kwargs)

    @staticmethod
    def _accession_from_hgvs(hgvs_string):
        """ Pull the transcript accession (before the ':') from an HGVS string, or None.

            Strips a gene-in-parens suffix ("NM_000059.4(BRCA2)" -> "NM_000059.4") and returns
            None for anything that isn't a transcript (gene symbols, genomic NC_ refs).
        """
        from cdot.hgvs.clean import _looks_like_transcript

        accession, sep, _allele = hgvs_string.partition(":")
        if not sep:
            return None
        accession = accession.strip().split("(", 1)[0]  # drop "(GENE)" suffix if present
        if _looks_like_transcript(accession):
            return accession
        return None

    def _get_gene(self, gene_name):
        # We store None for 404 on REST (_get_from_url raises for other errors, so they aren't cached)
        if gene_name in self.genes:
            return self.genes[gene_name]

        gene_dict = self._get_from_url(self.url + "/gene/" + gene_name)
        gene = gene_dict and models.gene_from_dict(gene_dict)
        self.genes[gene_name] = gene
        return gene

    def get_tx_for_gene(self, gene_name):
        tx_list = []
        if data := self._get_from_url(f"{self.url}/transcripts/gene/{gene_name}"):
            tx_list = data["results"]
        return tx_list

    def get_tx_ac_tags_for_gene(self, gene: str, genome_build: str) -> list[tuple[str, list[str]]]:
        """ Return [(tx_ac, tags), ...] for a gene/build, sorted longest-first.

            Used by cdot.hgvs.gene_hgvs.resolve_gene_hgvs() to pick the best
            (MANE/canonical) transcript. The server returns the same data as
            LocalDataProvider.get_tx_ac_tags_for_gene(); ranking stays client-side.
        """
        tx_list = []
        url = f"{self.url}/transcripts/gene/{gene}/tags/{genome_build}"
        if data := self._get_from_url(url):
            tx_list = [(tx_ac, tags) for tx_ac, tags in data["results"]]
        return tx_list

    def get_tx_for_region(self, alt_ac, alt_aln_method, start_i, end_i):
        if alt_aln_method != self.NCBI_ALN_METHOD:
            return []  # no alignments by that method, as UTA returns

        tx_list = []
        url = f"{self.url}/transcripts/region/{alt_ac}/{alt_aln_method}/{start_i}/{end_i}"
        if data := self._get_from_url(url):
            tx_list = data["results"]
        return tx_list
