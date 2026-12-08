"""Tests for the small function-based handover preparation tools."""

from __future__ import annotations

import csv
import importlib.util
import json
import sqlite3
from pathlib import Path

import pytest


ROOT = Path(__file__).parents[4]


def load_module(name: str, path: Path):
    """Load one script as a test module without requiring package setup."""

    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


standardise = load_module(
    "standardise_metadata_tsv",
    ROOT
    / "src"
    / "python"
    / "ensembl"
    / "genes"
    / "transcriptomic_data"
    / "standardise_metadata_tsv.py",
)
handover = load_module(
    "prepare_expression_track_handover",
    ROOT
    / "src"
    / "python"
    / "ensembl"
    / "genes"
    / "transcriptomic_data"
    / "prepare_expression_track_handover.py",
)


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    """Write a small test TSV."""

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def make_registry(
    path: Path, assembly_uuid: str, genome_uuid: str, status: str = "Released"
) -> str:
    """Create a SQLite metadata registry fixture and return its URI."""

    connection = sqlite3.connect(path)
    connection.executescript(
        """
        CREATE TABLE assembly (
            assembly_id INTEGER PRIMARY KEY,
            accession TEXT,
            assembly_uuid TEXT,
            is_current INTEGER
        );
        CREATE TABLE genome (
            genome_id INTEGER PRIMARY KEY,
            assembly_id INTEGER,
            genome_uuid TEXT
        );
        CREATE TABLE dataset (
            dataset_id INTEGER PRIMARY KEY,
            name TEXT,
            status TEXT
        );
        CREATE TABLE genome_dataset (
            genome_id INTEGER,
            dataset_id INTEGER
        );
        """
    )
    connection.execute(
        "INSERT INTO assembly VALUES (1, ?, ?, 1)",
        ("GCA_000003025.6", assembly_uuid),
    )
    connection.execute("INSERT INTO genome VALUES (1, 1, ?)", (genome_uuid,))
    connection.execute("INSERT INTO dataset VALUES (1, 'assembly', ?)", (status,))
    connection.execute("INSERT INTO genome_dataset VALUES (1, 1)")
    connection.commit()
    connection.close()
    return f"sqlite:///{path}"


def test_standardise_rows_reports_raw_values() -> None:
    """Standardisation should produce canonical values and an audit report."""

    rows, report = standardise.standardise_rows(
        [
            {
                "run_accession": "RUN1",
                "instrument_platform": "illumina",
                "sex": "female",
                "sample_accession": "SAMN1",
                "study_accession": "PRJ1",
                "cell_line": "PK15 cells",
                "tissue": "longissimus muscle",
                "strain": "German Landrace",
            }
        ]
    )
    assert rows[0]["sequencing_platform"] == "ILLUMINA"
    assert rows[0]["sex"] == "Female"
    assert rows[0]["cell_line"] == "PK-15"
    assert rows[0]["tissue"] == "Longissimus muscle"
    assert rows[0]["strain"] == "German Landrace"
    assert {item["raw_value"] for item in report} >= {
        "illumina",
        "female",
        "PK15 cells",
    }


def test_builder_uses_assembly_uuid_and_omits_missing_metadata(tmp_path: Path) -> None:
    """The builder must use assembly UUID and allow missing core values."""

    registry_uri = make_registry(
        tmp_path / "registry.sqlite",
        assembly_uuid="assembly-uuid",
        genome_uuid="genome-uuid",
    )
    track_path = tmp_path / "tracks.tsv"
    metadata_path = tmp_path / "metadata.tsv"
    write_tsv(
        track_path,
        [
            "gca_accession",
            "entity_id",
            "entity_type",
            "track_type",
            "track_path",
            "status",
        ],
        [
            {
                "gca_accession": "GCA_000003025.6",
                "entity_id": "RUN1",
                "entity_type": "run",
                "track_type": "coverage_forward",
                "track_path": "/tracks/RUN1.bw",
                "status": "complete",
            }
        ],
    )
    write_tsv(
        metadata_path,
        [
            "run_accession",
            "sequencing_platform",
            "tissue",
            "sex",
            "biosample",
            "study",
            "library_selection",
            "strain",
        ],
        [
            {
                "run_accession": "RUN1",
                "sequencing_platform": "ILLUMINA",
                "tissue": "Ovary",
                "sex": "",
                "biosample": "SAMEA1",
                "study": "PRJ1",
                "library_selection": "PolyA",
                "strain": "Large White",
            }
        ],
    )
    output = tmp_path / "handover.json"
    report = tmp_path / "report.json"
    assert (
        handover.main(
            [
                "--track-manifest",
                str(track_path),
                "--metadata-tsv",
                str(metadata_path),
                "--metadata-uri",
                registry_uri,
                "--gca-accession",
                "GCA_000003025.6",
                "--species",
                "Sus scrofa",
                "--out",
                str(output),
                "--report-out",
                str(report),
            ]
        )
        == 0
    )
    record = json.loads(output.read_text())[0]
    assert record["assembly_uuid"] == "assembly-uuid"
    assert record["user"] == "jackt"
    assert (
        record["track_metadata_payload"]["target_genome"]["assembly_uuid"]
        == "assembly-uuid"
    )
    assert record["track_metadata_payload"]["selection_hierarchy"] == [
        "Tissue",
        "Biosample",
        "Run",
    ]
    metadata = record["track_metadata_payload"]["metadata"]
    assert metadata["Track type"] == {
        "value": "Coverage forward",
        "filter_type": "core",
    }
    assert metadata["Track level"] == {"value": "Run", "filter_type": "core"}
    assert metadata["Tissue"]["value"] == "Ovary"
    assert "Sex" not in metadata
    assert "Strain" not in metadata
    assert metadata["Run"] == {"value": "RUN1", "filter_type": "extra"}
    assert record["track_metadata_payload"]["selection_hierarchy"] == [
        "Tissue",
        "Biosample",
        "Run",
    ]
    assert record["track_metadata_payload"]["provenance"] == {
        "run_accessions": ["RUN1"],
    }
    assert (
        record["track_metadata_payload"]["display_label"] == "RUN1 - Coverage forward"
    )


def test_aggregate_display_label_and_track_level() -> None:
    """Aggregate tracks should expose an aggregate level and product label."""

    options = handover.build_options(
        "Sus scrofa",
        handover.DEFAULT_CORE_FIELDS,
        handover.DEFAULT_EXTRA_FIELDS,
        "genebuild",
        "tester",
    )
    record, missing = handover.make_record(
        {
            "gca_accession": "GCA_000003025.6",
            "entity_id": "tissue_blood_immune",
            "entity_type": "tissue",
            "track_type": "coverage_forward",
            "track_path": "/tracks/blood-immune.bw",
            "status": "complete",
            "aggregate_label": "Blood Immune",
            "source_entity_ids": "RUN1",
        },
        {"RUN1": {"run_accession": "RUN1"}},
        "assembly-uuid",
        options,
    )
    assert missing == []
    payload = record["track_metadata_payload"]
    assert payload["display_label"] == "Blood Immune - Coverage forward"
    assert payload["selection_hierarchy"] == ["Tissue"]
    assert payload["metadata"]["Track level"] == {
        "value": "Aggregate",
        "filter_type": "core",
    }
    assert payload["metadata"] == {
        "Track type": {"value": "Coverage forward", "filter_type": "core"},
        "Track level": {"value": "Aggregate", "filter_type": "core"},
        "Tissue": {"value": "Blood Immune", "filter_type": "core"},
    }
    assert payload["provenance"] == {
        "run_accessions": ["RUN1"],
        "aggregate_id": "tissue_blood_immune",
    }


def test_aggregate_user_labels_use_canonical_run_tissue() -> None:
    """Aggregate labels should use the curated run-metadata spelling."""

    options = handover.build_options(
        "Sus scrofa",
        handover.DEFAULT_CORE_FIELDS,
        handover.DEFAULT_EXTRA_FIELDS,
        "expression-tracks",
        "jackt",
    )
    record, missing = handover.make_record(
        {
            "gca_accession": "GCA_000003025.6",
            "entity_id": "tissue_strict_Articular_Cartilage",
            "entity_type": "tissue",
            "track_type": "coverage_forward",
            "track_path": "/tracks/articular.bw",
            "status": "complete",
            "aggregate_label": "Articular Cartilage",
            "source_entity_ids": "RUN1",
            "metadata_json": '{"grouping_field":"tissue"}',
        },
        {
            "RUN1": {
                "run_accession": "RUN1",
                "sequencing_platform": "ILLUMINA",
                "tissue": "Articular cartilage",
                "sex": "",
                "biosample": "SAMEA1",
                "study": "PRJ1",
                "library_selection": "PolyA",
            }
        },
        "assembly-uuid",
        options,
    )
    assert missing == []
    assert record["label"] == "Articular cartilage"
    assert (
        record["track_metadata_payload"]["metadata"]["Tissue"]["value"]
        == "Articular cartilage"
    )
    assert (
        record["track_metadata_payload"]["display_label"]
        == "Articular cartilage - Coverage forward"
    )


def test_builder_rejects_non_tissue_aggregate_grouping() -> None:
    """The handover contract permits tissue aggregates only."""

    options = handover.build_options(
        "Cygnus atratus",
        handover.DEFAULT_CORE_FIELDS,
        handover.DEFAULT_EXTRA_FIELDS,
        "genebuild",
        "tester",
    )
    with pytest.raises(ValueError, match="must be 'tissue'"):
        handover.make_record(
            {
                "gca_accession": "GCA_000000001.1",
                "entity_id": "cell_type_endothelial",
                "entity_type": "global",
                "track_type": "coverage_forward",
                "track_path": "/tracks/endothelial.bw",
                "status": "complete",
                "aggregate_label": "Endothelial phenotype",
                "metadata_json": json.dumps({"grouping_field": "cell_type"}),
                "source_entity_ids": "RUN1,RUN2",
            },
            {"RUN1": {"run_accession": "RUN1"}},
            "assembly-uuid",
            options,
        )


def test_builder_rejects_mismatched_run_tissue() -> None:
    """An aggregate must not hide a conflicting non-empty run tissue."""

    options = handover.build_options(
        "Sus scrofa",
        handover.DEFAULT_CORE_FIELDS,
        handover.DEFAULT_EXTRA_FIELDS,
        "genebuild",
        "tester",
    )
    with pytest.raises(ValueError, match="does not match run metadata"):
        handover.make_record(
            {
                "gca_accession": "GCA_000003025.6",
                "entity_id": "tissue_blood_immune",
                "entity_type": "tissue",
                "track_type": "coverage_forward",
                "track_path": "/tracks/blood-immune.bw",
                "status": "complete",
                "aggregate_label": "Blood Immune",
                "source_entity_ids": "RUN1",
            },
            {"RUN1": {"run_accession": "RUN1", "tissue": "Colon"}},
            "assembly-uuid",
            options,
        )


def test_builder_rejects_non_live_assembly(tmp_path: Path) -> None:
    """A non-released assembly must prevent JSON generation."""

    registry_uri = make_registry(
        tmp_path / "registry.sqlite",
        assembly_uuid="assembly-uuid",
        genome_uuid="genome-uuid",
        status="Withdrawn",
    )
    tracks = tmp_path / "tracks.tsv"
    metadata = tmp_path / "metadata.tsv"
    write_tsv(
        tracks,
        [
            "gca_accession",
            "entity_id",
            "entity_type",
            "track_type",
            "track_path",
            "status",
        ],
        [
            {
                "gca_accession": "GCA_000003025.6",
                "entity_id": "RUN1",
                "entity_type": "run",
                "track_type": "gene_model",
                "track_path": "/x.bb",
                "status": "complete",
            }
        ],
    )
    write_tsv(metadata, ["run_accession"], [{"run_accession": "RUN1"}])
    assert (
        handover.main(
            [
                "--track-manifest",
                str(tracks),
                "--metadata-tsv",
                str(metadata),
                "--metadata-uri",
                registry_uri,
                "--gca-accession",
                "GCA_000003025.6",
                "--species",
                "Sus scrofa",
                "--out",
                str(tmp_path / "out.json"),
                "--report-out",
                str(tmp_path / "report.json"),
            ]
        )
        == 1
    )
