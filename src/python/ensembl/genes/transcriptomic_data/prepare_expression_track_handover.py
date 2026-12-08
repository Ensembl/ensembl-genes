#!/usr/bin/env python3
"""Build a compact expression-track handover from two TSVs and a registry.

The track manifest is authoritative for track identity, file paths, product
types, checksums, source run IDs, and the target GCA.  The metadata TSV is a
canonical, already-standardised table keyed by ``run_accession``.  Assembly
identity and live status are resolved from the Ensembl metadata database URI;
the script never derives an assembly UUID from a genome UUID.

The resulting JSON keeps the existing outer handover shape while reducing the
user-facing metadata map to the configured core and extra filters.  Missing
metadata fields are omitted.  A separate report records coverage, conflicts,
and assembly validation details.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sqlite3
import sys
from pathlib import Path
from typing import Any, Mapping, Sequence, cast
from urllib.parse import unquote, urlparse

from sqlalchemy import create_engine, text as sql_text


DEFAULT_CORE_FIELDS = (
    "track_type",
    "track_level",
    "sequencing_platform",
    "tissue",
    "sex",
)
DEFAULT_EXTRA_FIELDS = (
    "biosample",
    "study",
    "library_selection",
    "run",
)
ALLOWED_FIELDS = frozenset(DEFAULT_CORE_FIELDS + DEFAULT_EXTRA_FIELDS)
PRODUCTS: dict[str, tuple[str, str, str]] = {
    "coverage_forward": ("bigwig", "summary", "rnaseq_coverage"),
    "coverage_reverse": ("bigwig", "summary", "rnaseq_coverage"),
    "gene_model": ("bigbed", "details", "gene_models"),
    "gene_models": ("bigbed", "details", "gene_models"),
    "splice_junction": ("bigbed", "details", "splice_junctions"),
    "splice_junctions": ("bigbed", "details", "splice_junctions"),
}
TRACK_TYPE_LABELS = {
    "coverage_forward": "Coverage forward",
    "coverage_reverse": "Coverage reverse",
    "gene_model": "Gene model",
    "gene_models": "Gene models",
    "splice_junction": "Splice junction",
    "splice_junctions": "Splice junctions",
}
FIELD_LABELS = {
    "track_type": "Track type",
    "track_level": "Track level",
    "sequencing_platform": "Sequencing platform",
    "tissue": "Tissue",
    "sex": "Sex",
    "biosample": "Biosample",
    "study": "Study",
    "strain": "Strain",
    "cell_line": "Cell line",
    "library_selection": "Library selection",
    "run": "Run",
}
REQUIRED_TRACK_COLUMNS = frozenset(
    {"gca_accession", "entity_id", "entity_type", "track_type", "track_path", "status"}
)
REQUIRED_METADATA_COLUMNS = frozenset({"run_accession"})
MISSING_VALUES = frozenset({"", "na", "n/a", "none", "null", "missing"})


def clean(value: Any) -> str:
    """Return a whitespace-normalised string representation of a value."""

    if value is None:
        return ""
    return re.sub(r"\s+", " ", str(value).strip())


def is_missing(value: str) -> bool:
    """Return whether a cleaned string represents missing metadata."""

    return clean(value).casefold() in MISSING_VALUES


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a tab-separated file and return its rows as string dictionaries."""

    try:
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not reader.fieldnames:
                raise ValueError(f"TSV has no header: {path}")
            return [dict(row) for row in reader]
    except OSError as exc:
        raise ValueError(f"cannot read TSV {path}: {exc}") from exc


def require_columns(
    rows: list[dict[str, str]],
    required: set[str] | frozenset[str],
    path: Path,
) -> None:
    """Raise a clear error when an input TSV lacks required columns."""

    if not rows:
        raise ValueError(f"TSV contains no data rows: {path}")
    missing = sorted(required - set(rows[0]))
    if missing:
        raise ValueError(f"{path} is missing required columns: {', '.join(missing)}")


def parse_field_list(raw: str) -> tuple[str, ...]:
    """Parse and validate a comma-separated metadata field list."""

    fields = tuple(item.strip() for item in raw.split(",") if item.strip())
    unknown = sorted(set(fields) - ALLOWED_FIELDS)
    if unknown:
        raise ValueError(f"unknown metadata fields: {', '.join(unknown)}")
    if len(fields) != len(set(fields)):
        raise ValueError("metadata field lists must not contain duplicates")
    return fields


def index_metadata(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    """Index canonical metadata rows by run accession."""

    require_columns(rows, REQUIRED_METADATA_COLUMNS, Path("metadata TSV"))
    index: dict[str, dict[str, str]] = {}
    for row in rows:
        run_accession = clean(row.get("run_accession"))
        if not run_accession:
            continue
        if run_accession in index:
            raise ValueError(f"duplicate metadata row for run {run_accession}")
        index[run_accession] = row
    return index


def source_run_accessions(track: dict[str, str]) -> list[str]:
    """Extract source run accessions from a run or aggregate track row."""

    raw = clean(track.get("source_entity_ids"))
    if raw:
        if raw.startswith("["):
            try:
                values = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise ValueError(f"invalid source_entity_ids JSON: {raw}") from exc
            return [clean(value) for value in values if clean(value)]
        return [value for value in (clean(item) for item in raw.split(",")) if value]
    run = clean(track.get("run_accession"))
    if run:
        return [run]
    entity = clean(track.get("entity_id"))
    return [entity] if entity else []


def distinct_values(values: Sequence[str]) -> list[str]:
    """Return non-missing values in first-seen order without duplicates."""

    distinct: list[str] = []
    for value in values:
        cleaned = clean(value)
        if not cleaned or is_missing(cleaned) or cleaned in distinct:
            continue
        distinct.append(cleaned)
    return distinct


def metadata_value(values: Sequence[str]) -> str | list[str] | None:
    """Return one value, a unique list, or ``None`` for missing metadata."""

    unique = distinct_values(values)
    if not unique:
        return None
    return unique[0] if len(unique) == 1 else unique


def aggregate_grouping_field(track: dict[str, str]) -> str:
    """Return the metadata field used to define an aggregate track."""

    raw_metadata = clean(track.get("metadata_json"))
    grouping_field = ""
    if raw_metadata:
        try:
            parsed = json.loads(raw_metadata)
        except json.JSONDecodeError as exc:
            raise ValueError(
                f"invalid metadata_json for aggregate {track.get('entity_id', '')}"
            ) from exc
        if isinstance(parsed, dict):
            grouping_field = clean(parsed.get("grouping_field"))
    grouping_field = grouping_field or clean(track.get("aggregate_type"))
    if not grouping_field and clean(track.get("entity_type")) != "run":
        grouping_field = "tissue"
    aliases = {"anatomy": "tissue", "organism_part": "tissue"}
    grouping_field = aliases.get(grouping_field, grouping_field)
    if grouping_field != "tissue":
        raise ValueError(
            f"aggregate grouping field must be 'tissue', got {grouping_field!r} for "
            f"{track.get('entity_id', '')}"
        )
    return "tissue"


def aggregate_grouping_value(track: dict[str, str]) -> str:
    """Return a display value for the aggregate's grouping label."""

    raw = clean(track.get("aggregate_label")) or clean(track.get("entity_id"))
    display = re.sub(r"[_-]+", " ", raw)
    return display[:1].upper() + display[1:]


def canonical_aggregate_tissue_value(
    track: dict[str, str], source_rows: Sequence[dict[str, str]]
) -> str:
    """Return the curated tissue spelling for an aggregate record."""

    aggregate_value = re.sub(r"[_-]+", " ", aggregate_grouping_value(track)).casefold()
    source_values = distinct_values([row.get("tissue", "") for row in source_rows])
    mismatched_runs = [
        clean(row.get("run_accession"))
        for row in source_rows
        if clean(row.get("tissue"))
        and re.sub(r"[_-]+", " ", clean(row.get("tissue"))).casefold()
        != aggregate_value
    ]
    if mismatched_runs:
        raise ValueError(
            f"aggregate tissue does not match run metadata for "
            f"{track.get('entity_id', '')}: {mismatched_runs[:5]}"
        )
    if len(source_values) > 1:
        raise ValueError(
            f"aggregate tissue has multiple metadata values for "
            f"{track.get('entity_id', '')}: {source_values}"
        )
    return source_values[0] if source_values else aggregate_grouping_value(track)


def open_sqlite_uri(metadata_uri: str) -> sqlite3.Connection | None:
    """Open a SQLite metadata URI used by local tests and dry runs."""

    if not metadata_uri.startswith("sqlite:///"):
        return None
    path = unquote(urlparse(metadata_uri).path)
    return sqlite3.connect(path)


def query_assembly_rows(metadata_uri: str, gca_accession: str) -> list[dict[str, Any]]:
    """Query one real assembly UUID from the metadata database URI.

    The local SQLite fixture predates the production metadata schema and keeps
    ``is_current`` on ``assembly``.  Production keeps currentness on
    ``genome_dataset`` and does not expose ``assembly.is_current``.  Use the
    fixture query only for SQLite tests; production resolution is keyed by the
    assembly accession and excludes suppressed genomes.
    """

    sqlite_query = """
        SELECT DISTINCT
            assembly.assembly_uuid AS assembly_uuid,
            assembly.is_current AS is_current,
            dataset.status AS dataset_status,
            genome.genome_uuid AS genome_uuid
        FROM assembly
        JOIN genome ON genome.assembly_id = assembly.assembly_id
        JOIN genome_dataset ON genome.genome_id = genome_dataset.genome_id
        JOIN dataset ON dataset.dataset_id = genome_dataset.dataset_id
        WHERE assembly.accession = :gca_accession
          AND assembly.is_current = 1
          AND dataset.name = 'assembly'
          AND dataset.status = 'Released'
    """
    production_query = """
        SELECT DISTINCT
            assembly.assembly_uuid AS assembly_uuid,
            genome.genome_uuid AS genome_uuid
        FROM assembly
        JOIN genome ON genome.assembly_id = assembly.assembly_id
        WHERE assembly.accession = :gca_accession
          AND genome.suppressed = 0
    """
    sqlite_connection = open_sqlite_uri(metadata_uri)
    if sqlite_connection is not None:
        sqlite_connection.row_factory = sqlite3.Row
        try:
            result = sqlite_connection.execute(
                sqlite_query, {"gca_accession": gca_accession}
            )
            return [dict(row) for row in result]
        finally:
            sqlite_connection.close()

    engine = create_engine(metadata_uri)
    with engine.connect() as connection:
        sql_result = connection.execute(
            sql_text(production_query), {"gca_accession": gca_accession}
        )
        return [dict(row) for row in sql_result.mappings().all()]


def resolve_live_assembly_uuid(metadata_uri: str, gca_accession: str) -> str:
    """Resolve one current released assembly UUID and reject genome UUIDs."""

    rows = query_assembly_rows(metadata_uri, gca_accession)
    uuids = sorted(
        {
            clean(row.get("assembly_uuid"))
            for row in rows
            if clean(row.get("assembly_uuid"))
        }
    )
    if len(uuids) != 1:
        raise ValueError(
            f"expected one current released assembly UUID for {gca_accession}; "
            f"found {len(uuids)}"
        )
    assembly_uuid = uuids[0]
    for row in rows:
        if assembly_uuid == clean(row.get("genome_uuid")):
            raise ValueError(
                f"metadata registry returned genome UUID {assembly_uuid} as assembly UUID"
            )
    return assembly_uuid


def metadata_for_track(
    track: dict[str, str],
    metadata: dict[str, dict[str, str]],
    core_fields: Sequence[str],
    extra_fields: Sequence[str],
) -> tuple[dict[str, dict[str, object]], list[str]]:
    """Build the user-facing metadata map and return missing source runs."""

    source_runs = source_run_accessions(track)
    source_rows = [metadata[run] for run in source_runs if run in metadata]
    missing_runs = [run for run in source_runs if run not in metadata]
    fields: dict[str, dict[str, object]] = {}
    aggregate_field = (
        aggregate_grouping_field(track)
        if clean(track.get("entity_type")) != "run"
        else ""
    )
    all_fields = tuple(
        dict.fromkeys(
            ("track_type", "track_level")
            + tuple(core_fields)
            + tuple(extra_fields)
            + ((aggregate_field,) if aggregate_field else ())
        )
    )
    for field in all_fields:
        if field == "track_type":
            values = [clean(track.get("track_type"))]
            filter_type = "core"
        elif field == "track_level":
            level = "Run" if clean(track.get("entity_type")) == "run" else "Aggregate"
            values = [level]
            filter_type = "core"
        elif field == "run" and clean(track.get("entity_type")) == "run":
            values = source_runs
            filter_type = "extra"
        elif clean(track.get("entity_type")) != "run":
            if field != aggregate_field:
                continue
            values = [canonical_aggregate_tissue_value(track, source_rows)]
            filter_type = "core"
        else:
            values = [clean(row.get(field)) for row in source_rows]
            filter_type = "core" if field in core_fields else "extra"
        value = metadata_value(values)
        if value is not None:
            fields[FIELD_LABELS[field]] = {
                "value": (
                    TRACK_TYPE_LABELS.get(str(value), value)
                    if field == "track_type"
                    else value
                ),
                "filter_type": filter_type,
            }
    return fields, missing_runs


def track_display_label(track: dict[str, str], base_label: str | None = None) -> str:
    """Return the user-facing label combining entity and product type."""

    base = (
        clean(base_label)
        or clean(track.get("aggregate_label"))
        or clean(track.get("entity_id"))
    ).replace("_", " ")
    track_type = clean(track.get("track_type"))
    fallback_type_label = track_type.replace("_", " ")
    type_label = TRACK_TYPE_LABELS.get(
        track_type,
        fallback_type_label[:1].upper() + fallback_type_label[1:],
    )
    return f"{base[:1].upper() + base[1:]} - {type_label}"


def option_string(options: Mapping[str, object], name: str) -> str:
    """Read a required string option from the build configuration."""

    return str(options[name])


def option_fields(options: Mapping[str, object], name: str) -> tuple[str, ...]:
    """Read an immutable metadata-field tuple from the build configuration."""

    return cast(tuple[str, ...], options[name])


def build_options(
    species: str,
    core_fields: Sequence[str],
    extra_fields: Sequence[str],
    team: str,
    user: str,
) -> dict[str, object]:
    """Group rendering options so record functions stay small and explicit."""

    return {
        "species": species,
        "core_fields": tuple(core_fields),
        "extra_fields": tuple(extra_fields),
        "team": team,
        "user": user,
    }


def make_payload(
    track: dict[str, str],
    assembly_uuid: str,
    context: Mapping[str, object],
    options: Mapping[str, object],
) -> dict[str, object]:
    """Build the nested project payload for one physical track."""

    gca = clean(track.get("gca_accession"))
    entity_id = clean(track.get("entity_id"))
    selection_id = option_string(context, "selection_id")
    selection_level = option_string(context, "selection_level")
    fields = cast(dict[str, dict[str, object]], context["fields"])
    runs = cast(list[str], context["runs"])
    provenance: dict[str, object] = {"run_accessions": runs}
    if selection_level == "tissue":
        provenance["aggregate_id"] = entity_id or None
    selection_hierarchy = (
        ["Tissue"] if selection_level == "tissue" else ["Tissue", "Biosample", "Run"]
    )
    missing_hierarchy_fields = [
        field for field in selection_hierarchy if field not in fields
    ]
    if missing_hierarchy_fields:
        raise ValueError(
            f"{selection_level} record {selection_id} is missing selection "
            f"hierarchy metadata: {missing_hierarchy_fields}"
        )
    tissue_metadata = fields.get("Tissue", {}) if selection_level == "tissue" else {}
    tissue_value = (
        str(tissue_metadata.get("value", ""))
        if isinstance(tissue_metadata, dict)
        else ""
    )
    return {
        "schema_version": "transcriptomic-selection-0.4.0",
        "selection_id": selection_id,
        "selection_level": selection_level,
        "data_type": "rnaseq",
        "display_label": track_display_label(track, tissue_value),
        "target_genome": {
            "species": option_string(options, "species"),
            "assembly": gca,
            "assembly_uuid": assembly_uuid,
        },
        "metadata": fields,
        "provenance": provenance,
        "selection_hierarchy": selection_hierarchy,
    }


def render_outer_record(
    track: dict[str, str],
    assembly_uuid: str,
    context: Mapping[str, object],
) -> dict[str, object]:
    """Render the outer handover contract for one product."""

    selection_id = option_string(context, "selection_id")
    payload = cast(dict[str, object], context["payload"])
    product = cast(tuple[str, str, str], context["product"])
    options = cast(Mapping[str, object], context["options"])
    kind, role, _ = product
    path = clean(track.get("track_path"))
    entity_id = clean(track.get("entity_id"))
    species = option_string(options, "species")
    metadata = payload.get("metadata", {})
    tissue_metadata = metadata.get("Tissue", {}) if isinstance(metadata, dict) else {}
    label = clean(track.get("aggregate_label")) or entity_id
    if payload.get("selection_level") == "tissue" and isinstance(tissue_metadata, dict):
        label = clean(tissue_metadata.get("value")) or label
    return {
        "team_responsible": option_string(options, "team"),
        "user": option_string(options, "user"),
        "name": selection_id,
        "description": f"{species} expression track {entity_id}",
        "label": label,
        "dataset_type": "expression_tracks",
        "dataset_source": {"name": path, "type": kind},
        "assembly_uuid": assembly_uuid,
        "track_files": {role: path},
        "track_metadata_payload": payload,
    }


def track_context(
    track: dict[str, str],
    options: Mapping[str, object],
) -> dict[str, object]:
    """Validate a track row and derive its stable rendering identifiers."""

    track_type = clean(track.get("track_type"))
    product = PRODUCTS.get(track_type)
    if product is None:
        raise ValueError(f"unsupported track_type: {track_type}")
    path = clean(track.get("track_path"))
    if not path:
        raise ValueError(
            f"track {track.get('entity_id', '<unknown>')} has no track_path"
        )
    gca = clean(track.get("gca_accession"))
    entity_id = clean(track.get("entity_id"))
    species = option_string(options, "species")
    selection_id = (
        f"{species.replace(' ', '_')}_{gca.replace('.', '_')}_{entity_id}_{track_type}"
    )
    return {
        "product": product,
        "selection_id": selection_id,
        "selection_level": (
            "run" if clean(track.get("entity_type")) == "run" else "tissue"
        ),
    }


def make_record(
    track: dict[str, str],
    metadata: dict[str, dict[str, str]],
    assembly_uuid: str,
    options: Mapping[str, object],
) -> tuple[dict[str, object], list[str]]:
    """Render one outer handover record from one track row."""

    context = track_context(track, options)
    selection_id = option_string(context, "selection_id")
    selection_level = option_string(context, "selection_level")
    fields, missing_runs = metadata_for_track(
        track,
        metadata,
        option_fields(options, "core_fields"),
        option_fields(options, "extra_fields"),
    )
    runs = source_run_accessions(track)
    payload = make_payload(
        track,
        assembly_uuid,
        {
            "selection_id": selection_id,
            "selection_level": selection_level,
            "fields": fields,
            "runs": runs,
        },
        options,
    )
    return (
        render_outer_record(
            track,
            assembly_uuid,
            {
                "selection_id": selection_id,
                "payload": payload,
                "product": context["product"],
                "options": options,
            },
        ),
        missing_runs,
    )


def validate_track_rows(
    track_rows: list[dict[str, str]],
    gca_accession: str,
) -> None:
    """Validate the manifest columns, GCA, and product completion status."""

    require_columns(track_rows, REQUIRED_TRACK_COLUMNS, Path("track manifest"))
    manifest_gcas = distinct_values(
        [row.get("gca_accession", "") for row in track_rows]
    )
    if manifest_gcas != [gca_accession]:
        raise ValueError(
            f"track manifest GCAs {manifest_gcas} do not match {gca_accession}"
        )
    if any(clean(row.get("status")).casefold() != "complete" for row in track_rows):
        raise ValueError("track manifest contains a non-complete track")


def render_records(
    track_rows: list[dict[str, str]],
    metadata_index: dict[str, dict[str, str]],
    assembly_uuid: str,
    options: Mapping[str, object],
) -> tuple[list[dict[str, object]], list[str], dict[str, int]]:
    """Render records and collect missing source and metadata diagnostics."""

    fields = option_fields(options, "core_fields") + option_fields(
        options, "extra_fields"
    )
    records: list[dict[str, object]] = []
    missing_runs: list[str] = []
    missing_fields: dict[str, int] = {field: 0 for field in fields}
    for track in track_rows:
        record, missing = make_record(track, metadata_index, assembly_uuid, options)
        records.append(record)
        missing_runs.extend(missing)
        metadata_fields = cast(
            dict[str, dict[str, object]],
            cast(dict[str, object], record["track_metadata_payload"])["metadata"],
        )
        for field in missing_fields:
            if FIELD_LABELS[field] not in metadata_fields:
                missing_fields[field] += 1
    return records, missing_runs, missing_fields


def build_records(
    track_rows: list[dict[str, str]],
    metadata_rows: list[dict[str, str]],
    metadata_uri: str,
    gca_accession: str,
    options: Mapping[str, object],
) -> tuple[list[dict[str, object]], dict[str, object]]:
    """Validate inputs, resolve the assembly, and render all records."""

    require_columns(metadata_rows, REQUIRED_METADATA_COLUMNS, Path("metadata TSV"))
    validate_track_rows(track_rows, gca_accession)
    assembly_uuid = resolve_live_assembly_uuid(metadata_uri, gca_accession)
    metadata_index = index_metadata(metadata_rows)
    records, missing_runs, missing_fields = render_records(
        track_rows, metadata_index, assembly_uuid, options
    )
    report = {
        "assembly_uuid": assembly_uuid,
        "gca_accession": gca_accession,
        "track_records": len(records),
        "metadata_rows": len(metadata_rows),
        "missing_source_runs": sorted(set(missing_runs)),
        "missing_metadata_fields": missing_fields,
        "core_fields": list(option_fields(options, "core_fields")),
        "extra_fields": list(option_fields(options, "extra_fields")),
    }
    return records, report


def write_json(path: Path, payload: object) -> None:
    """Write formatted JSON and create the output directory if needed."""

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments for the handover builder."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--track-manifest", type=Path, required=True)
    parser.add_argument("--metadata-tsv", type=Path, required=True)
    parser.add_argument(
        "--metadata-uri", default=os.getenv("METADATA_URI"), required=False
    )
    parser.add_argument("--gca-accession", required=True)
    parser.add_argument("--species", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report-out", type=Path, required=True)
    parser.add_argument("--team", default="genebuild")
    parser.add_argument("--user", default="jackt")
    parser.add_argument("--core-fields", default=",".join(DEFAULT_CORE_FIELDS))
    parser.add_argument("--extra-fields", default=",".join(DEFAULT_EXTRA_FIELDS))
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Build one handover JSON and its validation report."""

    args = parse_args(argv)
    if not args.metadata_uri:
        print("--metadata-uri or METADATA_URI is required", file=sys.stderr)
        return 2
    try:
        core_fields = parse_field_list(args.core_fields)
        extra_fields = parse_field_list(args.extra_fields)
        overlap = sorted(set(core_fields) & set(extra_fields))
        if overlap:
            raise ValueError(
                f"fields cannot be both core and extra: {', '.join(overlap)}"
            )
        tracks = read_tsv(args.track_manifest)
        metadata = read_tsv(args.metadata_tsv)
        options = build_options(
            args.species, core_fields, extra_fields, args.team, args.user
        )
        records, report = build_records(
            tracks, metadata, args.metadata_uri, args.gca_accession, options
        )
        write_json(args.out, records)
        write_json(args.report_out, report)
        print(json.dumps({"output": str(args.out), "records": len(records)}, indent=2))
        return 0
    except (OSError, RuntimeError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
