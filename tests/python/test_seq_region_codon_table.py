"""Regression tests for organellar genetic-code attributes in RefSeq cores."""

from pathlib import Path
from typing import Any, cast

import pytest

from ensembl.genes.ensembl_loading import gff_core_database


class RecordingCursor:
    """Minimal cursor capturing sequence regions and their SQL attributes."""

    def __init__(self) -> None:
        self.lastrowid = 0
        self.region_names: dict[int, str] = {}
        self.attributes: list[tuple[int, int, str]] = []

    def execute(self, sql: str, params: tuple[Any, ...]) -> None:
        """Record writes used by load_seq_regions_from_fna."""
        statement = " ".join(sql.lower().split())
        if statement.startswith("select seq_region_id from seq_region"):
            return
        if statement.startswith("insert into seq_region ("):
            self.lastrowid += 1
            self.region_names[self.lastrowid] = str(params[0])
        elif "into seq_region_attrib" in statement:
            if len(params) == 2:
                assert "values (%s, %s, '')" in statement
                value = ""
            else:
                assert len(params) == 3
                value = str(params[2])

            self.attributes.append((int(params[0]), int(params[1]), value))
        elif statement.startswith("insert into dna ("):
            return
        else:
            raise AssertionError(f"Unexpected SQL: {sql}")

    def fetchone(self) -> None:
        """Indicate that each sequence region is new."""
        return None


def _load_regions(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    attributes: dict[str, list[tuple[str, str]]],
    mitochondrial_codon_table: str | None,
) -> set[tuple[str, str, str]]:
    """Import a small FASTA through the real loader using a recording cursor."""
    fasta = tmp_path / "organelle.fna"
    fasta.write_text(">Pltd\nATGAAATGA\n>MT\nATGAAATGA\n>chr1\nATGAAATGA\n")
    cursor = RecordingCursor()
    attrib_ids = {"toplevel": 1, "sequence_location": 2, "codon_table": 3}
    monkeypatch.setattr(
        gff_core_database,
        "get_or_create_attrib_type",
        lambda _cursor, code: attrib_ids[code],
    )

    result = gff_core_database.load_seq_regions_from_fna(
        fasta,
        cast(Any, cursor),
        coord_system_id=1,
        seq_region_attributes=attributes,
        mitochondrial_codon_table=mitochondrial_codon_table,
    )
    assert set(result) == {"Pltd", "MT", "chr1"}
    code_by_id = {value: key for key, value in attrib_ids.items()}
    return {
        (cursor.region_names[region_id], code_by_id[type_id], value)
        for region_id, type_id, value in cursor.attributes
    }


def test_plastid_codon_table_is_saved_without_changing_mitochondria(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Persist GFF-provided codon_table for Pltd and preserve MT defaults."""
    saved = _load_regions(
        tmp_path,
        monkeypatch,
        attributes={"Pltd": [("codon_table", "4")]},
        mitochondrial_codon_table="2",
    )
    assert ("Pltd", "codon_table", "4") in saved
    assert ("MT", "codon_table", "2") in saved
    assert ("MT", "sequence_location", "mitochondrial_chromosome") in saved
    assert not any(name == "chr1" and code == "codon_table" for name, code, _ in saved)


def test_explicit_mitochondrial_table_takes_precedence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Do not append a mitochondrial default when the GFF supplies a table."""
    saved = _load_regions(
        tmp_path,
        monkeypatch,
        attributes={"MT": [("codon_table", "4")]},
        mitochondrial_codon_table="2",
    )
    assert ("MT", "codon_table", "4") in saved
    assert ("MT", "codon_table", "2") not in saved
