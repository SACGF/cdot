"""The paper's facts convention: which type each field name implies.

Every script writes its facts with ``FACTS.write(path, facts)``, which writes a vertical
(``field,value,type``) CSV, so vibepaper checks each value against its type when it loads
it, and ``pct`` knows a percent from a fraction. The type comes from the field name:

    *_pct                       percent (already multiplied by 100)
    *_ratio, *_fold             ratio
    *_safety                    fraction (0-1)
    n_*, *_n, *_count, *_pairs  count
    build, *_version, *_date    text

Any other field holding a non-negative integer is a count too (``indel_mismatch``,
``refseq_grch38_releases``), unless its name marks a rate or a duration (``*_tps*``,
``*_s``, ``*_min``, ``*_max``, ``*_days``, ``*_pp``). Everything else is written untyped.
A None or NaN value is an error. Read another script's facts with
``vibepaper.facts.read_facts``.

A resolution pass (``resolve_clinvar_pass.py``) records the versions it ran with in a
provenance sidecar beside its per-variant table. A script that turns that table into facts
whose versions the paper cites passes them on with ``write_pass_provenance``.
"""

import numbers
from pathlib import Path

from vibepaper.facts import Count, FactsWriter, Fraction, Percent, Ratio, Text, read_facts
from vibepaper.provenance import read_provenance, write_provenance

# Name parts that mark a measurement rather than a count, so an integer value stays untyped.
NOT_COUNT_SUFFIXES = ("_s", "_min", "_max", "_days", "_pp")


class PaperFactsWriter(FactsWriter):
    def type_for(self, field, value=None):
        cls = super().type_for(field, value)
        if cls is None and is_count_value(field, value):
            return Count
        return cls


def is_count_value(field, value):
    """Whether ``value`` is a non-negative integer that counts something."""
    if isinstance(value, bool) or not isinstance(value, numbers.Integral) or value < 0:
        return False
    return "_tps" not in field and not field.endswith(NOT_COUNT_SUFFIXES)


FACTS = PaperFactsWriter({
    "*_pct": Percent,
    "*_ratio": Ratio, "*_fold": Ratio,
    "*_safety": Fraction,
    "n_*": Count, "*_n": Count, "*_count": Count, "*_pairs": Count,
    "build": Text, "*_version": Text, "*_date": Text,
})


def carry_over(facts, csv_path, fields):
    """Add ``fields``, which this run did not measure, to ``facts`` from an existing facts CSV."""
    kept = read_facts(csv_path)
    facts.update({field: kept[field] for field in fields})


def write_pass_provenance(facts_csv, *pass_csvs, **tools):
    """Write the provenance sidecar of ``facts_csv`` from the sidecars of the pass tables it
    was computed from, plus any other ``tools`` (eg ``clinvar="2026-10"``)."""
    tools = {name: version for name, version in tools.items() if version is not None}
    date = None
    for pass_csv in pass_csvs:
        prov = read_provenance(Path(pass_csv))
        if prov is None:
            raise SystemExit(f"{pass_csv} has no provenance sidecar, so the versions behind "
                             f"{facts_csv} are unknown")
        tools = {**prov["tools"], **tools}
        date = max(date or prov["date"], prov["date"])
    write_provenance(facts_csv, tools=tools, date=date)
