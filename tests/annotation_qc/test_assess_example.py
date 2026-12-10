"""The synthetic assessment example (examples/assess_mini) gives the values in its expected/ folder.

Runs the steps of run_example.sh in-process (the comparator still runs in its subprocess):
evidence manifest check, assessment without and with a reference, with STAR evidence, and
report regeneration; then check_outputs.py against expected/.
"""

import hashlib
import json
import re
import runpy
import shutil
import sys
from pathlib import Path

import pytest

import ensembl.genes.annotation_qc as aqc
from ensembl.genes.annotation_qc import cli
from ensembl.genes.annotation_qc.assessment.evidence import cli as evidence_cli

EXAMPLE = Path(aqc.__file__).parent / "examples" / "assess_mini"


@pytest.fixture(scope="module")
def results(tmp_path_factory, monkeypatch_module):
    work = tmp_path_factory.mktemp("assess_mini") / "assess_mini"
    shutil.copytree(EXAMPLE, work, ignore=shutil.ignore_patterns("results", "__pycache__"))
    monkeypatch_module.chdir(work)
    monkeypatch_module.setenv("PYTHONSAFEPATH", "1")
    out = work / "results"
    out.mkdir()
    evidence_cli.main(["check", "--evidence", "inputs/evidence.json", "--genome", "inputs/genome.fa",
                       "--outdir", "results/evidence_check"])  # exits only on failure
    cli.main(["assess", "--genome", "inputs/genome.fa", "--annotation", "inputs/annotation.gff3",
              "--outdir", "results/annotation_only"])
    cli.main(["assess", "--genome", "inputs/genome.fa", "--annotation", "inputs/annotation.gff3",
              "--reference", "inputs/reference.gff3", "--outdir", "results/with_reference",
              "--comparator-arg=--evaluation-mode=protein_coding",
              "--comparator-arg=--reference-transcript-biotypes=protein_coding"])
    cli.main(["assess", "--genome", str(work / "inputs/genome.fa"), "--annotation", str(work / "inputs/annotation.gff3"),
              "--evidence", str(work / "inputs/evidence.json"), "--outdir", "results/with_star"])
    cli.main(["report", "--results", "results/with_star", "--output", "results/with_star_report.html"])
    return work


@pytest.fixture(scope="module")
def monkeypatch_module():
    with pytest.MonkeyPatch.context() as mp:
        yield mp


def test_example_matches_expected(results, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["check_outputs.py", str(results / "results")])
    with pytest.raises(SystemExit) as done:
        runpy.run_path(str(results / "check_outputs.py"), run_name="__main__")
    assert done.value.code == 0


def test_example_reports_written(results):
    for path in ("annotation_only/report.html", "with_star/report.html", "with_star_report.html"):
        html = (results / "results" / path).read_text()
        assert "<html" in html.lower()
        assert not re.search(r"""<(script|link|img)[^>]+(src|href)=["']?(https?:)?//""", html)  # nothing loaded remotely


def test_example_comparator_ran_this_code(results):
    manifest = json.loads((results / "results/with_reference/comparisons/pairwise/comparison_manifest.json").read_text())
    loaded = manifest["implementation"]["source_files"]
    package = Path(aqc.__file__).parent
    for rel, sha in loaded.items():  # the comparator loaded exactly the files of this package
        assert hashlib.sha256((package / rel).read_bytes()).hexdigest() == sha
