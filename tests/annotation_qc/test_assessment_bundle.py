"""assess end to end on D0: bundle contract, comparator integration, reproducibility, failure isolation."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from ensembl.genes.annotation_qc import identity
from ensembl.genes.annotation_qc.assessment import components, contract, definitions, runner
from ensembl.genes.annotation_qc.cli import main as cli_main

from .synthetic_d0 import write_d0

SRC = Path(runner.__file__).resolve().parents[4]
PACKAGE = Path(components.__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def d0(tmp_path_factory):
    return write_d0(tmp_path_factory.mktemp("d0"))


def _assess(d0, outdir, *extra, annotation=None):
    cli_main([
        "assess", "--genome", str(d0.fasta), "--annotation", str(annotation or d0.gff3),
        "--outdir", str(outdir), "--genetic-code-override", "chrM=2", *extra,
    ])
    return outdir


@pytest.fixture(scope="module")
def bundle(d0, tmp_path_factory):
    out = tmp_path_factory.mktemp("bundle") / "with_reference"
    return _assess(d0, out, "--reference", str(d0.gff3), "--analysis-scope", "core=chr1,chr2",
                   "--comparator-arg=--genome-mismatch=warn")


@pytest.fixture(scope="module")
def no_reference(d0, tmp_path_factory):
    return _assess(d0, tmp_path_factory.mktemp("bundle") / "no_reference")


def _metrics(path):
    return contract.read_tsv(path / "metrics.tsv")


def test_bundle_layout_and_contract(bundle):
    for name in ("manifest.json", "run_info.json", "metrics.tsv", "metric_definitions.json", "validation.json",
                 "report.html", "comparisons/pairwise/metrics.tsv"):
        assert (bundle / name).exists(), name
    metrics = _metrics(bundle)
    assert list(metrics.columns) == contract.METRIC_COLUMNS
    assert set(metrics["status"]) <= set(contract.STATUSES)
    assert metrics["definition_version"].notna().all() and metrics["implementation"].notna().all()
    # missing is never zero: rows without status ok have no value
    assert metrics.loc[metrics["status"] != contract.OK, "value"].isna().all()
    assert set(metrics["scope"]) == {"all", "core"}
    # every specified metric has rows; nothing left unimplemented on D0
    spec_ids = {m["metric_id"] for m in definitions.spec()["metrics"] if m["module"] != "reference"}
    assert spec_ids <= set(metrics.loc[metrics["scope"] == "all", "metric_id"])
    assert not (metrics["status"] == contract.NOT_IMPLEMENTED).any()


def test_manifest_checksums_and_identities(bundle):
    manifest = json.loads((bundle / "manifest.json").read_text())
    for rel, rec in manifest["outputs"].items():
        assert hashlib.sha256((bundle / rel).read_bytes()).hexdigest() == rec["sha256"], rel
    assert "report.html" not in manifest["outputs"] and "run_info.json" not in manifest["outputs"]
    assert manifest["inputs"]["genome"]["name"] == "genome.fa"
    assert "/" not in json.dumps(manifest["inputs"]).replace("\\/", "")  # no paths, names only
    for module in components.MODULES:
        rec = manifest["modules"][module]
        assert rec["status"] == contract.OK
        assert rec["implementation"]["fingerprint"] == components.component(module)["fingerprint"]
        assert rec["registry"]["status"] in ("current_checkout", "verified")
    comparator = manifest["modules"]["reference"]["summary"]["comparator"]
    assert comparator["definition_version"] == "2026-10.1"
    assert comparator["implementation"]["status"] in ("verified", "current_checkout")


def test_reference_rows_are_the_comparator_rows(bundle):
    """cmp.* rows carry the comparator's own rows unchanged (values compared as the comparator reads them)."""
    from ensembl.genes.annotation_qc.benchmark import contract_reader

    metrics = _metrics(bundle)
    ours = metrics[metrics["module"] == "reference"].set_index(["metric_id", "scope", "stratum"])
    theirs = list(contract_reader.metrics(bundle / "comparisons" / "pairwise"))
    assert len(ours) == len(theirs) == 66 * 2
    for row in theirs:
        key = (f"cmp.{row['metric_id']}", row["scope_id"], f"side={row['side']}" if row["side"] else "all")
        mine = ours.loc[key]
        assert mine["status"] == row["status"], key
        if row["value"] is None:
            assert pd.isna(mine["value"]), key
        else:
            assert float(mine["value"]) == pytest.approx(row["value"], rel=1e-12, abs=0), key
        for part in ("numerator", "denominator"):
            assert (pd.isna(mine[part]) and row[part] is None) or float(mine[part]) == row[part], (key, part)


def test_without_reference_metrics_are_not_available(no_reference):
    metrics = _metrics(no_reference)
    ref = metrics[metrics["module"] == "reference"]
    assert len(ref) == 66
    assert set(ref["status"]) == {contract.NOT_AVAILABLE}
    assert set(ref["reason"]) == {"missing_input:reference"}
    assert ref["value"].isna().all()
    manifest = json.loads((no_reference / "manifest.json").read_text())
    assert manifest["modules"]["reference"]["status"] == contract.NOT_AVAILABLE
    assert not (no_reference / "comparisons").exists()


def test_reproducible_outputs(d0, no_reference, tmp_path):
    again = _assess(d0, tmp_path / "again")
    manifest = json.loads((no_reference / "manifest.json").read_text())
    assert (again / "manifest.json").read_bytes() == (no_reference / "manifest.json").read_bytes()
    for rel in manifest["outputs"]:
        assert (again / rel).read_bytes() == (no_reference / rel).read_bytes(), rel


def test_never_overwrites(d0, no_reference):
    with pytest.raises(SystemExit, match="never overwritten"):
        _assess(d0, no_reference)


def test_a_failing_module_does_not_stop_the_others(d0, tmp_path, monkeypatch):
    from ensembl.genes.annotation_qc.assessment import composition

    def broken(model):
        raise RuntimeError("synthetic failure")

    monkeypatch.setattr(composition, "assess", broken)
    out = runner.run(runner.Options(genome=str(d0.fasta), annotation=str(d0.gff3), outdir=str(tmp_path / "b")))
    metrics = _metrics(out)
    comp = metrics[metrics["module"] == "composition"]
    assert set(comp["status"]) == {contract.FAILED}
    assert comp["reason"].str.contains("synthetic failure").all()
    assert set(metrics.loc[metrics["module"] == "cds_integrity", "status"]) <= {contract.OK, contract.NOT_APPLICABLE}
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["modules"]["composition"]["status"] == contract.FAILED
    assert "synthetic failure" in json.loads((out / "run_info.json").read_text())["module_errors"]["composition"]


def test_cds_only_bundle(d0, tmp_path):
    out = _assess(d0, tmp_path / "cds_only", "--no-report", annotation=d0.cds_only_gtf)
    metrics = _metrics(out).set_index(["metric_id", "scope", "stratum", "statistic"])
    assert metrics.loc[("utr.presence", "all", "all", "value"), "status"] == contract.NOT_APPLICABLE
    assert metrics.loc[("gap.category", "all", "category=unresolved_cds_gap", "fraction"), "numerator"] == "2"
    validation = json.loads((out / "validation.json").read_text())
    assert [l["code"] for l in validation["limitations"]] == ["cds_only_representation"]
    assert validation["stop_codon_convention"]["value"] == "excluded"


# -- identity -------------------------------------------------------------------


def test_loaded_modules_are_inside_declared_closures(d0, tmp_path):
    """Every package file a real assessment run imports is in some declared component closure."""
    code = f"""
import json, sys
sys.argv = ["annotation-qc"]
from ensembl.genes.annotation_qc.assessment import runner
runner.run(runner.Options(genome={str(d0.fasta)!r}, annotation={str(d0.gff3)!r}, outdir={str(tmp_path / 'x')!r}))
import ensembl.genes.annotation_qc as pkg
from pathlib import Path
root = Path(pkg.__file__).parent
files = sorted(str(Path(m.__file__).resolve().relative_to(root)) for m in list(sys.modules.values())
               if getattr(m, "__file__", None) and str(Path(m.__file__).resolve()).startswith(str(root)))
print(json.dumps(files))
"""
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True,
                          env={"PYTHONPATH": str(SRC), "PATH": "/usr/bin:/bin"})
    loaded = set(json.loads(proc.stdout.strip().splitlines()[-1]))
    declared = set()
    for module in components.COMPONENTS:
        declared |= set(components.component(module)["source_files"])
    # docstring-only package __init__ files are left out of closures by design (identity._has_code)
    undeclared = {f for f in loaded - declared if identity._has_code(f, PACKAGE)}
    assert not undeclared, undeclared


def test_missing_reference_is_reported_in_every_scope(d0, tmp_path):
    out = _assess(d0, tmp_path / "scoped", "--no-report", "--analysis-scope", "core=chr1,chr2")
    ref = _metrics(out)
    ref = ref[ref["module"] == "reference"]
    assert ref.groupby("scope").size().to_dict() == {"all": 66, "core": 66}
    assert set(ref["status"]) == {contract.NOT_AVAILABLE} and ref["value"].isna().all()


def test_every_emitted_metric_has_a_spec_definition(d0, bundle, tmp_path):
    """No metric row without a definition (cmp.* rows are defined by the comparator contract)."""
    cds_only = tmp_path / "cds_only"
    _assess(d0, cds_only, annotation=d0.cds_only_gtf)
    defined = {m["metric_id"] for m in definitions.spec()["metrics"]}
    for path in (bundle, cds_only):
        emitted = set(_metrics(path)["metric_id"])
        assert {m for m in emitted if not m.startswith("cmp.")} <= defined
        written = json.loads((path / "metric_definitions.json").read_text())
        assert written["definition_version"] == definitions.definition_version()
