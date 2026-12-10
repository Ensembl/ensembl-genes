"""Every runtime data file of annotation_qc is declared as package data (pyproject.toml).

A file read at run time but missing from [tool.setuptools.package-data] works in a source
checkout and in an editable install, but is absent from a wheel or a non-editable install:
`annotation-qc assess` then fails (the report templates were missing until the handover).
Documentation (*.md), notebooks and VCS files are not runtime data.
"""

import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / "src/python/ensembl/genes/annotation_qc"
NOT_DATA = {".py", ".pyc", ".md", ".ipynb"}

pytestmark = pytest.mark.skipif(not (ROOT / "pyproject.toml").is_file(), reason="needs the source checkout")


def _declared() -> set[Path]:
    config = tomllib.loads((ROOT / "pyproject.toml").read_text())
    declared = set()
    for package, patterns in config["tool"]["setuptools"]["package-data"].items():
        base = ROOT / "src/python" / package.replace(".", "/")
        for pattern in patterns:
            declared |= {p.resolve() for p in base.glob(pattern) if p.is_file()}
    return declared


def _runtime_files() -> set[Path]:
    return {
        p.resolve()
        for p in PACKAGE.rglob("*")
        if p.is_file()
        and p.suffix not in NOT_DATA
        and p.name not in {".gitignore", ".DS_Store"}
        and "__pycache__" not in p.parts
        and not any(part in {"results", "workspace"} or part.startswith("workspace") for part in p.relative_to(PACKAGE).parts)
    }


def test_runtime_data_files_are_package_data():
    missing = sorted(str(p.relative_to(PACKAGE)) for p in _runtime_files() - _declared())
    assert missing == []


def test_report_templates_are_package_data():
    declared = _declared()
    for name in ("report.html", "report.css", "report.js"):
        assert (PACKAGE / "report/templates" / name).resolve() in declared
