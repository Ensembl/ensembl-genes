#!/usr/bin/env python3
"""Create a canonical metadata TSV and an auditable value report.

The input TSV may use the names supplied by the workbook export, while the
output uses the small canonical vocabulary consumed by the handover builder.
The source file is never modified.  Each changed value is recorded with its
raw value, standardised value, and occurrence count in the report TSV.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from pathlib import Path
from typing import Sequence


CANONICAL_FIELDS = (
    "run_accession",
    "sequencing_platform",
    "tissue",
    "sex",
    "biosample",
    "study",
    "strain",
    "cell_line",
    "library_selection",
)

FIELD_ALIASES: dict[str, tuple[str, ...]] = {
    "run_accession": ("run_accession", "run", "entity_id"),
    "sequencing_platform": ("sequencing_platform", "instrument_platform"),
    "tissue": ("tissue", "sample_tissue"),
    "sex": ("sex",),
    "biosample": ("biosample", "sample_accession", "biosample_accession"),
    "study": ("study", "study_accession", "bioproject_accession"),
    "strain": ("strain",),
    "cell_line": ("cell_line",),
    "library_selection": ("library_selection",),
}

MISSING_VALUES = frozenset(
    {
        "",
        "na",
        "n/a",
        "none",
        "null",
        "missing",
        "not available",
        "not collected",
        "not applicable",
        "unknown",
        "not specified",
        "not defined",
    }
)

EXPLICIT_VALUES: dict[str, dict[str, str]] = {
    "sequencing_platform": {"illumina": "ILLUMINA"},
    "sex": {
        "female": "Female",
        "male": "Male",
        "hermaphrodite": "Hermaphrodite",
        "pooled male and female": "Mixed",
    },
    "cell_line": {
        "pk15": "PK-15",
        "pk15 cells": "PK-15",
        "pk-15": "PK-15",
        "ipecj2": "IPEC-J2",
        "ipec-j2": "IPEC-J2",
    },
    "tissue": {
        "articular cartilage": "Articular cartilage",
        "temporomandibular joint": "Temporomandibular joint",
        "whole animal": "Whole animal",
        "whole blood": "Whole blood",
    },
    "library_selection": {
        "cdna": "cDNA",
        "polya": "PolyA",
        "oligo-dt": "Oligo-dT",
        "random": "RANDOM",
        "random pcr": "RANDOM PCR",
        "rt-pcr": "RT-PCR",
        "pcr": "PCR",
        "mda": "MDA",
        "inverse rrna": "Inverse rRNA",
        "inverse rrna selection": "Inverse rRNA selection",
        "size fractionation": "Size fractionation",
        "cdna_randompriming": "cDNA random priming",
        "other": "Other",
    },
}

PRESERVE_CASE = frozenset(
    {
        "ILLUMINA",
        "MGC",
        "PBMC",
        "PFFs",
        "iPSC",
        "RNA-Seq",
        "PK-15",
        "IPEC-J2",
        "PolyA",
        "Oligo-dT",
        "RANDOM",
        "RANDOM PCR",
        "RT-PCR",
        "cDNA",
    }
)


def normalise_header(value: str) -> str:
    """Return a comparison form for a TSV header."""

    return re.sub(r"[^a-z0-9]+", "_", value.strip().casefold()).strip("_")


def clean_value(value: str) -> str:
    """Trim whitespace and convert known missing markers to an empty value."""

    cleaned = re.sub(r"\s+", " ", value.strip())
    return "" if cleaned.casefold() in MISSING_VALUES else cleaned


def sentence_case(value: str) -> str:
    """Capitalise the first character while preserving the rest of a value."""

    if value in PRESERVE_CASE:
        return value
    return value[:1].upper() + value[1:]


def standardise_value(field: str, raw_value: str) -> str:
    """Return the canonical display value for one metadata field."""

    cleaned = clean_value(raw_value)
    if not cleaned:
        return ""
    lookup = cleaned.casefold()
    explicit = EXPLICIT_VALUES.get(field, {}).get(lookup)
    if explicit:
        return explicit
    if field in {"biosample", "study", "run_accession"}:
        return cleaned
    if field == "sequencing_platform":
        return cleaned.upper() if cleaned.casefold() == "illumina" else cleaned
    if field in {"tissue", "strain", "cell_line", "library_selection", "sex"}:
        return sentence_case(cleaned)
    return cleaned


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV file into dictionaries while preserving string values."""

    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"TSV has no header: {path}")
        return [dict(row) for row in reader]


def find_source_field(headers: Sequence[str], field: str) -> str | None:
    """Find the first input column that supplies a canonical field."""

    by_normalised = {normalise_header(header): header for header in headers}
    for alias in FIELD_ALIASES[field]:
        source = by_normalised.get(normalise_header(alias))
        if source:
            return source
    return None


def standardise_rows(
    rows: list[dict[str, str]],
    fields: Sequence[str] = CANONICAL_FIELDS,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Standardise rows and return canonical rows plus an audit report."""

    if not rows:
        raise ValueError("metadata TSV contains no rows")
    headers = tuple(rows[0])
    sources = {field: find_source_field(headers, field) for field in fields}
    if sources.get("run_accession") is None:
        raise ValueError("metadata TSV must contain run_accession or run")

    output_rows: list[dict[str, str]] = []
    report_values: Counter[tuple[str, str, str]] = Counter()
    for row in rows:
        output: dict[str, str] = {}
        for field in fields:
            source = sources[field]
            raw = row.get(source, "") if source else ""
            standardised = standardise_value(field, raw)
            output[field] = standardised
            if clean_value(raw):
                report_values[(field, clean_value(raw), standardised)] += 1
        output_rows.append(output)

    report_rows = [
        {
            "field": field,
            "raw_value": raw,
            "standardised_value": standardised,
            "count": str(count),
        }
        for (field, raw, standardised), count in sorted(report_values.items())
    ]
    return output_rows, report_rows


def write_tsv(
    path: Path, fieldnames: Sequence[str], rows: Sequence[dict[str, str]]
) -> None:
    """Write a TSV file, creating its parent directory when necessary."""

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fieldnames), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse the metadata standardisation command-line arguments."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Standardise one metadata TSV and write its raw-value report."""

    args = parse_args(argv)
    rows = read_tsv(args.input)
    standardised, report = standardise_rows(rows)
    write_tsv(args.output, CANONICAL_FIELDS, standardised)
    write_tsv(
        args.report, ("field", "raw_value", "standardised_value", "count"), report
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
