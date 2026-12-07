"""report: offline, values equal to the bundle, regenerable without recomputation, escaped, outside analytical identity."""

import json
import re

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.assessment import components, runner
from ensembl.genes.annotation_qc.cli import main as cli_main
from ensembl.genes.annotation_qc.report import render

from .test_assessment_bundle import _metrics, bundle, d0  # noqa: F401  (fixtures)


def _embedded(page: str) -> dict:
    match = re.search(r'<script type="application/json" id="report-data">(.*?)</script>', page, re.S)
    return json.loads(match.group(1))


def test_report_is_offline_and_self_contained(bundle):
    page = (bundle / "report.html").read_text()
    assert not re.search(r"<script[^>]+src=|<link[^>]+href=|@import|url\(\s*['\"]?http|fetch\(|XMLHttpRequest", page)
    urls = set(re.findall(r"https?://[^\s\"'<>)]+", page))
    assert urls <= {"http://www.w3.org/2000/svg"}


def test_report_values_match_the_bundle(bundle):
    data = _embedded((bundle / "report.html").read_text())
    embedded = pd.DataFrame(data["metrics"]["rows"], columns=data["metrics"]["columns"])
    written = _metrics(bundle)
    pd.testing.assert_frame_equal(embedded.astype(object).where(embedded.notna(), None),
                                  written.astype(object).where(written.notna(), None))
    assert data["manifest"] == json.loads((bundle / "manifest.json").read_text())
    missing = embedded[embedded["status"] != "ok"]
    assert missing["value"].isna().all()


def test_report_regenerates_without_recomputation(bundle, tmp_path, monkeypatch):
    from ensembl.genes.annotation_qc.assessment import genome

    monkeypatch.setattr(genome, "scan", lambda *a, **k: pytest.fail("report must not recompute"))
    first = render.render(bundle)
    cli_main(["report", "--results", str(bundle), "--output", str(tmp_path / "r.html")])
    assert (tmp_path / "r.html").read_text() == first


def test_report_escapes_untrusted_identifiers(tmp_path):
    # no '=' or ';': those are GFF3 delimiters, and the parser does not percent-decode biotypes
    evil = "<svg/onload&alert(1)>"
    fasta = tmp_path / "g.fa"
    fasta.write_text(">s1\n" + "ATGGCTGCTGCTTAA" + "A" * 100 + "\n")
    gff = tmp_path / "evil.gff3"
    gff.write_text(
        "##gff-version 3\n"
        f"s1\tt\tgene\t1\t15\t.\t+\t.\tID=g1;biotype={evil}\n"
        f"s1\tt\tmRNA\t1\t15\t.\t+\t.\tID=</script><script>alert(1)</script>;Parent=g1\n"
        f"s1\tt\texon\t1\t15\t.\t+\t.\tParent=</script><script>alert(1)</script>\n"
        f"s1\tt\tCDS\t1\t15\t.\t+\t0\tParent=</script><script>alert(1)</script>\n"
    )
    out = runner.run(runner.Options(genome=str(fasta), annotation=str(gff), outdir=str(tmp_path / "b")))
    page = render.render(out)
    assert evil not in page and "<script>alert" not in page
    assert page.count("</script>") == 2  # the data block and the code block only
    data = _embedded(page)
    biotypes = [row for row in data["metrics"]["rows"] if row[1] == "ann.gene_biotype"]
    assert any(evil in row[3] for row in biotypes)



def test_report_and_cli_are_outside_analytical_identities():
    for module in components.MODULES + ("bundle",):
        files = components.component(module)["source_files"]
        assert not any(f.startswith("report/") for f in files), module
        assert "cli.py" not in files and "assessment/cli.py" not in files, module
    report = components.report_identity()["source_files"]
    assert "report/templates/report.js" in report


def test_truncated_tables_state_embedded_and_total(bundle, monkeypatch):
    """Diagnostics are embedded most severe first, with per-code totals; examples say how they were chosen."""
    full = render.load(bundle)
    module, d = max(full["diagnostics"].items(), key=lambda kv: kv[1]["total"])
    assert d["total"] > 2 and not any(v["embedded"] < v["total"] for v in d["by_code"].values())
    monkeypatch.setattr(render, "DIAGNOSTIC_CAP", 2)
    monkeypatch.setattr(render, "EXAMPLE_CAP", 1)
    cut = render.load(bundle)["diagnostics"][module]
    assert cut["total"] == d["total"] and len(cut["rows"]) == 2
    assert sum(v["total"] for v in cut["by_code"].values()) == d["total"]
    assert sum(v["embedded"] for v in cut["by_code"].values()) == 2
    rank = {"error": 0, "warning": 1, "info": 2}
    assert [rank[r["severity"]] for r in cut["rows"]] == sorted(rank[r["severity"]] for r in d["rows"])[:2]
    assert "most severe first" in cut["selection"]
    examples = render.load(bundle)["examples"]
    assert "transcript_id order" in examples["cds"]["selection"]
    assert "of each category" in examples["gaps"]["selection"]
    assert "truncationNotice" in (bundle / "report.html").read_text()
