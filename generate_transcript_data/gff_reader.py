""" Reads the rows of a GTF / GFF3 file. Most of the time converting an annotation file goes on parsing
    the attribute column, so this only parses it for the rows that are used, and remembers the attributes
    it has already parsed (the rows of a transcript repeat most of them) """
import re

from generate_transcript_data.file_utils import open_text

_ATTRIBUTE = re.compile(r"\s*([^\s=]+)[\s=]+(.*)")
_ATTRIBUTE_CACHE_MAX_SIZE = 200_000


class Interval:
    """ Genomic coordinates are 0-based half-open """
    __slots__ = ("chrom", "start", "end", "strand")

    def __init__(self, chrom, start, end, strand):
        self.chrom = chrom
        self.start = start
        self.end = end
        self.strand = strand


class Feature:
    """ A GTF/GFF3 row. attr is the attribute column as a dict (the last value of a repeated key),
        attr_tuples has every (key, value) in file order (eg GTFs repeat 'tag') """
    __slots__ = ("type", "source", "iv", "attr", "attr_tuples", "line")

    def __init__(self, feature_type, source, iv, attr, attr_tuples, line):
        self.type = feature_type
        self.source = source
        self.iv = iv
        self.attr = attr
        self.attr_tuples = attr_tuples
        self.line = line

    def get_gff_line(self):
        return self.line.rstrip("\n")


def _split_outside_quotes(attributes: str) -> list[str]:
    """ Splits on ';' except within double quotes """
    tokens = []
    quoted = None  # Start of a token that so far has an unclosed quote
    for token in attributes.split(";"):
        if quoted is not None:
            token = quoted + ";" + token
            quoted = None
        if token.count('"') % 2:
            quoted = token
        else:
            tokens.append(token)
    if quoted is not None:
        raise ValueError("The attribute string seems to contain mismatched quotes.")
    return tokens


class GFFReader:
    """ Iterate over to get a Feature for each row.

        gtf: attributes are written 'key "value"; ' (the quotes are removed) rather than GFF3 'key=value;'
        feature_types: only read rows of these types (all if empty)
        ignore_feature_types: don't read rows of these types """

    def __init__(self, filename, gtf: bool, feature_types=None, ignore_feature_types=None):
        self.filename = filename
        self.gtf = gtf
        self.feature_types = frozenset(feature_types or ())
        self.ignore_feature_types = frozenset(ignore_feature_types or ())
        self._attribute_cache = {}  # 'key "value"' or 'key=value' -> (key, value)

    def _parse_attribute(self, token: str):
        """ Returns (key, value) or None if the token is blank """
        if not token or token.isspace():
            return None
        m = _ATTRIBUTE.match(token)
        if not m:
            raise ValueError("Failure parsing GFF attribute line")
        key, value = m.groups()
        if self.gtf:
            num_quotes = token.count('"')
            if num_quotes not in (0, 2):
                raise ValueError("The attribute string seems to contain mismatched quotes.")
            if num_quotes and len(value) > 1 and value[0] == '"' and value[-1] == '"':
                value = value[1:-1]
        return key, value

    def _parse_attributes(self, attributes: str, quote_safe=False) -> list[tuple[str, str]]:
        cache = self._attribute_cache
        if len(cache) > _ATTRIBUTE_CACHE_MAX_SIZE:
            cache.clear()

        tokens = _split_outside_quotes(attributes) if quote_safe else attributes.split(";")
        attr_tuples = []
        for token in tokens:
            try:
                key_value = cache[token]
            except KeyError:
                if self.gtf and not quote_safe and token.count('"') % 2:
                    # Split a quoted value that has a ';' in it (rare, so only checked for new tokens)
                    return self._parse_attributes(attributes, quote_safe=True)
                key_value = cache[token] = self._parse_attribute(token)
            if key_value is not None:
                attr_tuples.append(key_value)
        return attr_tuples

    def __iter__(self):
        feature_types = self.feature_types
        ignore_feature_types = self.ignore_feature_types
        with open_text(self.filename) as f:
            for line in f:
                if line.startswith("#") or line == "\n":
                    continue
                try:
                    (chrom, source, feature_type, start, end, _score,
                     strand, _frame, attributes) = line.split("\t", 8)
                    if feature_types and feature_type not in feature_types:
                        continue
                    if feature_type in ignore_feature_types:
                        continue
                    attr_tuples = self._parse_attributes(attributes.rstrip("\n"))
                    iv = Interval(chrom, int(start) - 1, int(end), strand)
                except Exception:
                    print("Could not parse '%s'" % line.rstrip("\n"))
                    raise
                yield Feature(feature_type, source, iv, dict(attr_tuples), attr_tuples, line)
