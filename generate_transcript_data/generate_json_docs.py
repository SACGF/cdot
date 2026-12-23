#!/usr/bin/env python3
"""
Generate documentation for the cdot JSON data format from the typed models in
``cdot/models.py`` (issue #37).

Produces two artifacts in ``docs/``:

* ``cdot-json-schema.json`` - a JSON Schema (language-agnostic, for validation /
  codegen in any language), enriched with per-field descriptions.
* ``json_data_format.md`` - a human-readable reference table per structure.

Both are derived from the single source of truth (the structs), so they stay in
sync with the format automatically. Regenerate with::

    python generate_transcript_data/generate_json_docs.py
"""
import ast
import inspect
import json
import os

import msgspec
import msgspec.inspect as mi

from cdot import models, __version__

# Document the structures top-down
STRUCTS = [models.CdotData, models.Transcript, models.Translation, models.GenomeBuild,
           models.AltAlignment, models.GenomeMismatch, models.Exon, models.Gene, models.GeneExtent,
           models.RefSeqGene, models.RefSeqGenePlacement]

# Curated notes for "strangeness" that can't be read off the struct types (issue #77):
# how the object maps are keyed, and source-specific quirks.
FIELD_NOTES = {
    ("CdotData", "transcripts"): "Keyed by transcript accession (e.g. `NM_001637.3`).",
    ("CdotData", "genes"): "Keyed by **gene ID** (e.g. RefSeq `80167`), *not* the symbol - the "
                           "symbol is in each gene's `gene_symbol` field. For UTA-sourced data the "
                           "gene ID is unknown, so a placeholder symbol is used as the key instead.",
}

QUIRKS = """\
## Source-specific notes

* **Gene map keys.** The top-level `genes` map is keyed by gene ID (e.g. RefSeq `80167`),
  not by gene symbol. The human-readable symbol is stored in each record's `gene_symbol` field.
* **UTA-derived data.** When data is built from UTA (a `url` like
  `postgresql://uta.biocommons.org/uta_20210129`), the gene ID is not available - only the symbol.
  In that case a placeholder symbol is used as the `genes` map key.
* **Coordinate systems.** Genomic coordinates (`alt_start`/`alt_end`, build `cds_start`/`cds_end`,
  `start`/`stop`) are 0-based. Transcript (cDNA) coordinates inside each exon
  (`cds_start`/`cds_end`) are 1-based inclusive. The transcript-level `start_codon`/`stop_codon`
  are 0-based half-open (the UTA/biocommons `cds_start_i`/`cds_end_i` convention), so
  `seq[start_codon:stop_codon]` is the CDS.
* **Transcript coordinates can have holes.** A few RefSeq alignments leave a run of transcript
  bases unaligned, so the next exon's `cds_start` is not `cds_end + 1` of the previous exon. All
  transcript coordinates, exon and codon alike, are positions along the whole transcript, so they
  stay comparable across such a hole. See
  [Coordinates & exon alignments](coordinates_and_exons.md#holes-in-the-transcript-coordinates).
* **Tags are verbatim.** The build `tag` field is passed through unchanged from the source
  GTF/GFF, so MANE/canonical spelling differs by consortium: RefSeq uses spaces (`MANE Select`,
  `RefSeq Select`) while Ensembl uses underscores (`MANE_Select`, `Ensembl_canonical`). A consumer
  reading the raw JSON must handle both spellings. To rank or compare tags across sources, use
  `cdot.hgvs.gene_hgvs`, which normalises spelling (spaces to underscores) before comparison.
"""
MODELS_PY = os.path.join(os.path.dirname(models.__file__), "models.py")
DOCS_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "docs")
EXAMPLE_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "example_transcript.json")
SCHEMA_FILENAME = "cdot-json-schema.json"
MARKDOWN_FILENAME = "json_data_format.md"


def extract_field_docs():
    """{ClassName: {field_name: description}} from the ``\"\"\"...\"\"\"`` after each field."""
    with open(MODELS_PY) as f:
        tree = ast.parse(f.read())
    out = {}
    for node in tree.body:
        if not isinstance(node, ast.ClassDef):
            continue
        field_docs = {}
        body = node.body
        for i, stmt in enumerate(body):
            if isinstance(stmt, ast.AnnAssign) and isinstance(stmt.target, ast.Name):
                nxt = body[i + 1] if i + 1 < len(body) else None
                if (isinstance(nxt, ast.Expr) and isinstance(nxt.value, ast.Constant)
                        and isinstance(nxt.value.value, str)):
                    desc = " ".join(nxt.value.value.split()).replace("``", "`")
                    field_docs[stmt.target.id] = desc
        out[node.name] = field_docs
    return out


def type_str(t, *, link=True):
    """Render a msgspec.inspect type as a readable string (with Markdown links to structs)."""
    if isinstance(t, mi.Metadata):
        t = t.type
    if isinstance(t, mi.StrType):
        return "string"
    if isinstance(t, mi.IntType):
        return "integer"
    if isinstance(t, mi.FloatType):
        return "number"
    if isinstance(t, mi.BoolType):
        return "boolean"
    if isinstance(t, mi.NoneType):
        return "null"
    if isinstance(t, mi.AnyType):
        return "any"
    if isinstance(t, mi.ListType):
        return f"array of {type_str(t.item_type, link=link)}"
    if isinstance(t, mi.DictType):
        return f"object ({type_str(t.value_type, link=link)} values)"
    if isinstance(t, mi.StructType):
        name = t.cls.__name__
        return f"[{name}](#{name.lower()})" if link else name
    if isinstance(t, mi.UnionType):
        return " or ".join(type_str(x, link=link) for x in t.types)
    return getattr(t, "cls", type(t)).__name__


def field_description(cls_name, field, docs):
    """Field docstring + any curated FIELD_NOTES, combined."""
    parts = [p for p in (docs.get(field, ""), FIELD_NOTES.get((cls_name, field), "")) if p]
    return " ".join(parts)


def first_paragraph(doc):
    doc = (doc or "").strip()
    para = doc.split("\n\n", 1)[0]
    return " ".join(para.split())


def clean_doc(doc):
    """Light RST -> Markdown cleanup for class docstrings."""
    # cleandoc strips the leading indentation that continuation lines of a class
    # docstring carry, so embedded example blocks aren't over-indented in Markdown.
    doc = inspect.cleandoc(doc or "").replace("::", ":").replace("``", "`")
    return doc


def _null_last(node):
    """Put ``{"type": "null"}`` last in every ``anyOf`` of an Optional field, in place.

    msgspec versions differ on whether the null alternative of an Optional struct field
    comes first or last, so the order is fixed here to keep the output stable.
    """
    if isinstance(node, dict):
        if isinstance(any_of := node.get("anyOf"), list):
            any_of.sort(key=lambda alt: alt == {"type": "null"})
        for value in node.values():
            _null_last(value)
    elif isinstance(node, list):
        for value in node:
            _null_last(value)


def build_schema(field_docs):
    schema = msgspec.json.schema(models.CdotData)
    _null_last(schema)
    defs = schema.get("$defs", {})
    for cls in STRUCTS:
        name = cls.__name__
        docs = field_docs.get(name, {})
        d = defs.get(name, {})
        if "description" in d:
            # The struct's docstring. Python 3.13+ strips the indentation of its
            # continuation lines at compile time, older versions keep it
            d["description"] = inspect.cleandoc(d["description"])
        props = d.get("properties", {})
        for field in props:
            if desc := field_description(name, field, docs):
                props[field]["description"] = desc
        # Exon is a positional array (prefixItems) - annotate each position by name
        if "prefixItems" in d:
            for idx, field in enumerate(cls.__struct_fields__):
                if idx < len(d["prefixItems"]):
                    item = d["prefixItems"][idx]
                    item["title"] = field
                    if field in docs:
                        item["description"] = docs[field]
    return schema


def render_markdown(field_docs):
    with open(EXAMPLE_JSON) as f:
        example = f.read().rstrip()
    lines = [
        "# cdot JSON data format",
        "",
        "> Auto-generated from the typed models in [`cdot/models.py`](../cdot/models.py) "
        "by `generate_transcript_data/generate_json_docs.py`. Do not edit by hand.",
        "",
        f"Generated from cdot **{__version__}**. "
        "A machine-readable [JSON Schema](cdot-json-schema.json) is generated alongside this file.",
        "",
        "See [Coordinates & exon alignments](coordinates_and_exons.md) for a conceptual walk-through "
        "of exon coordinates, exon ordering and the alignment gap strings.",
        "",
        "```python",
        "from cdot import models",
        "",
        'data = models.load("cdot-0.2.39.refseq.GRCh38.json.gz")',
        'tx = data.transcripts["NM_001637.3"]',
        "print(tx.gene_name, tx.protein)",
        "for build_name, build in tx.genome_builds.items():",
        "    for exon in build.exons:",
        "        print(exon.alt_start, exon.alt_end, exon.cds_start, exon.gap)",
        "```",
        "",
        "## Example",
        "",
        "One entry of `transcripts`, RUNX1 `NM_001001890.3` "
        "([live version](https://cdotlib.org/transcript/NM_001001890.3)). `alt_alignments` is left out. "
        "Each exon is `[alt_start, alt_end, exon_id, cds_start, cds_end, gap]`, see [Exon](#exon).",
        "",
        "```json",
        example,
        "```",
        "",
    ]

    for cls in STRUCTS:
        name = cls.__name__
        info = mi.type_info(cls)
        docs = field_docs.get(name, {})
        lines.append(f"## {name}")
        lines.append("")
        lines.append(clean_doc(cls.__doc__))
        lines.append("")

        if isinstance(info, mi.StructType) and getattr(info, "array_like", False):
            # Positional array (e.g. Exon)
            lines.append("Encoded as a JSON array (positional):")
            lines.append("")
            lines.append("| # | Field | Type | Description |")
            lines.append("|---|-------|------|-------------|")
            for idx, f in enumerate(info.fields):
                lines.append(f"| {idx} | `{f.name}` | {type_str(f.type)} | {docs.get(f.name, '')} |")
        else:
            lines.append("| Field | Type | Required | Description |")
            lines.append("|-------|------|----------|-------------|")
            for f in info.fields:
                req = "yes" if f.required else "no"
                desc = field_description(name, f.name, docs)
                lines.append(f"| `{f.name}` | {type_str(f.type)} | {req} | {desc} |")
        lines.append("")
    lines.append(QUIRKS)
    return "\n".join(lines)


def generate_docs(output_dir):
    """Write ``cdot-json-schema.json`` and ``json_data_format.md`` into ``output_dir``.

    Returns the paths written. ``tests/test_docs_in_sync.py`` calls this with a
    temporary directory to check the committed ``docs/`` files are up to date.
    """
    os.makedirs(output_dir, exist_ok=True)
    field_docs = extract_field_docs()

    schema = build_schema(field_docs)
    schema_path = os.path.join(output_dir, SCHEMA_FILENAME)
    with open(schema_path, "w") as f:
        json.dump(schema, f, indent=2)
        f.write("\n")

    md = render_markdown(field_docs)
    md_path = os.path.join(output_dir, MARKDOWN_FILENAME)
    with open(md_path, "w") as f:
        f.write(md)
    return [schema_path, md_path]


def main():
    for path in generate_docs(DOCS_DIR):
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
