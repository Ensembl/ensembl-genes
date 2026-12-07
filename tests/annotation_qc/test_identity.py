"""Implementation identity: scheme-3 component fingerprints, lazy CLI imports, registry."""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from ensembl.genes.annotation_qc import identity
from ensembl.genes.annotation_qc.benchmark import registry

PACKAGE = Path(identity.__file__).resolve().parent
RUNNER_FILES = {
    "__init__.py",
    "metrics/__init__.py",
    "metrics/pairwise/__init__.py",
    "metrics/pairwise/classify.py",
    "metrics/pairwise/contract.py",
    "metrics/pairwise/evaluation_audit.py",
    "metrics/pairwise/matching.py",
    "metrics/pairwise/selection.py",
    "metrics/pairwise/splice.py",
    "metrics/pairwise/stop_codons.py",
    "metrics/pairwise/summary.py",
    "parsers/__init__.py",
    "parsers/annotation.py",
    "parsers/annotation_normalise.py",
    "parsers/regions.py",
    "parsers/seqnames.py",
    "parsers/sequence.py",
    "parsers/tool_output.py",
    "reports/__init__.py",
    "reports/pairwise_compare.py",
    "reports/pairwise_contract.py",
    "runners/__init__.py",
    "runners/pairwise_compare.py",
}

_LOADED = """
import contextlib
import sys
from pathlib import Path
from ensembl.genes.annotation_qc import cli
with contextlib.redirect_stdout(sys.stderr):
    try:
        cli.main({argv!r})
    except SystemExit:
        pass
pkg = Path(cli.__file__).resolve().parent
print("\\n".join(sorted(
    str(Path(m.__file__).resolve().relative_to(pkg))
    for m in list(sys.modules.values())
    if getattr(m, "__file__", None) and Path(m.__file__).resolve().is_relative_to(pkg)
)))
"""


def _loaded_by_cli(argv: list[str]) -> set[str]:
    out = subprocess.run(
        [sys.executable, "-c", _LOADED.format(argv=argv)],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    return set(out.split())


def test_cli_pairwise_compare_loads_only_the_comparator():
    # Lazy dispatch: the scheme-2 fingerprint of a CLI run covers the 23 files of
    # the registered runner-path builds plus the dispatcher, nothing presentational.
    assert _loaded_by_cli(["pairwise-compare", "--help"]) == RUNNER_FILES | {"cli.py"}


def test_cli_help_imports_no_command():
    assert _loaded_by_cli(["--help"]) == {"__init__.py", "cli.py"}


def test_comparator_closure_has_no_presentation_code():
    files, third_party = identity.source_closure(("runners/pairwise_compare.py",))
    assert not [f for f in files if f.startswith(("dashboard/", "benchmark/"))]
    assert "pandas" in third_party and "pyranges1" in third_party


def _copy_package(tmp_path: Path) -> Path:
    target = tmp_path / "annotation_qc"
    shutil.copytree(
        PACKAGE, target, ignore=shutil.ignore_patterns("__pycache__", "*.pyc")
    )
    return target


def test_fingerprint_follows_analytical_code_not_presentation(tmp_path):
    pkg = _copy_package(tmp_path)
    entry = ("runners/pairwise_compare.py",)
    before = identity.component_identity("comparator", entry, package_dir=pkg)

    # Presentation-only edit: the dashboard is outside the closure.
    (pkg / "dashboard" / "queries.py").write_text("# changed presentation\n")
    assert identity.component_identity("comparator", entry, package_dir=pkg)[
        "fingerprint"
    ] == before["fingerprint"]

    # Analytical edit inside the closure changes the fingerprint.
    path = pkg / "metrics" / "pairwise" / "classify.py"
    path.write_text(path.read_text() + "\n# analytical change\n")
    after = identity.component_identity("comparator", entry, package_dir=pkg)
    assert after["fingerprint"] != before["fingerprint"]
    assert after["source_files"]["metrics/pairwise/classify.py"] != before[
        "source_files"
    ]["metrics/pairwise/classify.py"]


def test_lazy_imports_inside_functions_are_in_the_closure():
    # reports/pairwise_plots.py is imported only inside a function of the runner.
    files, _ = identity.source_closure(("runners/pairwise_compare.py",))
    assert "reports/pairwise_plots.py" in files


def test_data_files_are_part_of_the_identity(tmp_path):
    pkg = _copy_package(tmp_path)
    data = "config/value_map.json"
    first = identity.component_identity(
        "x", ("parsers/sequence.py",), (data,), package_dir=pkg
    )
    (pkg / data).write_text("{}")
    second = identity.component_identity(
        "x", ("parsers/sequence.py",), (data,), package_dir=pkg
    )
    assert first["fingerprint"] != second["fingerprint"]


def test_scheme3_identity_recomputes_with_the_registry_formula():
    ident = identity.component_identity("x", ("parsers/sequence.py",))
    assert ident["scheme"] == registry.SCHEME_STATIC_CLOSURE
    assert (
        registry.recompute_fingerprint(ident["source_files"], ident["versions"])
        == ident["fingerprint"]
    )


def test_unregistered_scheme3_identity_is_not_verified():
    ident = identity.component_identity("x", ("parsers/sequence.py",))
    status = registry.identify({"implementation": ident}, registry.Registry.load())
    assert status["status"] == registry.CURRENT_CHECKOUT  # never VERIFIED unasked
    tampered = dict(ident, source_files=dict(ident["source_files"]))
    tampered["source_files"]["parsers/sequence.py"] = "0" * 64
    tampered["fingerprint"] = registry.recompute_fingerprint(
        tampered["source_files"], tampered["versions"]
    )
    assert (
        registry.identify({"implementation": tampered}, registry.Registry.load())[
            "status"
        ]
        == registry.UNVERIFIED
    )


def test_registration_requires_evidence():
    ident = identity.component_identity("x", ("parsers/sequence.py",))
    with pytest.raises(registry.RegistryError, match="evidence"):
        registry.entry_from_identity(ident, PACKAGE, "HEAD", "x")


def test_packaged_registry_holds_the_fungi_runner_build():
    reg = registry.Registry.load()
    entry = reg.lookup(
        registry.SCHEME_BY_PATH,
        "2efb949659b7b8b45e3c82b9512f0a71eb69d076e678e9652a9aa785cf6e1d6a",
    )
    assert entry is not None and entry["versions"]["python"] == "3.13.13"
    assert set(entry["source_files"]) == RUNNER_FILES


def test_historical_scheme1_manifest_still_identified():
    data = json.loads(registry.PACKAGED_REGISTRY.read_text())
    old = next(b for b in data["builds"] if b["scheme"] == registry.SCHEME_BY_NAME)
    manifest = {
        "implementation": {
            k: old[k] for k in ("fingerprint", "source_files", "versions")
        }  # scheme 1 manifests record no scheme key
    }
    status = registry.identify(manifest, registry.Registry.load())
    assert status["status"] == registry.VERIFIED and status["build_id"] == "d445054"
