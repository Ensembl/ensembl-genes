"""Clade grouping, raw backbone -> pipeline pairing, outcome transitions and input labels (SYNTHETIC fixtures)."""

import json
import threading
import urllib.request

import pytest

from ensembl.genes.annotation_qc.benchmark import runs as runs_mod
from ensembl.genes.annotation_qc.benchmark.config import ConfigError, load_experiment
from ensembl.genes.annotation_qc.benchmark.examples.synthetic import (
    write_synthetic_demo,
)
from ensembl.genes.annotation_qc.benchmark.preparation import prepare_reference
from ensembl.genes.annotation_qc.benchmark.store import build_dashboard
from ensembl.genes.annotation_qc.benchmark.validation import (
    _sequence_check,
    validate_experiment,
)
from ensembl.genes.annotation_qc.benchmark.workspace import Workspace
from ensembl.genes.annotation_qc.dashboard import queries

QUIET = lambda *a, **k: None  # noqa: E731
RAW, PIPE = "SYNTH_toolX_m1", "SYNTH_toolX_m2"


def _presentation_config(path):
    config = json.loads(path.read_text())
    config["experiment"].update(
        clade="SYNTH_clade",
        clade_notes=["SYNTHETIC note"],
        protein_qc={"note": "SYNTHETIC: not configured"},
    )
    for run in config["runs"]:
        if run["run_id"] == RAW:
            run["method_class"] = "raw_predictor"
        if run["run_id"] == PIPE:
            run.update(
                method_class="pipeline", backbone_run=RAW, model_attributes=["Parent"]
            )
    path.write_text(json.dumps(config, indent=2))
    return config


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    root = tmp_path_factory.mktemp("synthetic_presentation")
    path = write_synthetic_demo(root)
    _presentation_config(path)
    experiment = load_experiment(path)
    ws = Workspace(experiment)
    prepared = {r.id: prepare_reference(ws, r) for r in experiment.references.values()}
    validate_experiment(experiment, ws, prepared)
    runs_mod.run_missing(experiment, ws, log=QUIET)
    build_dashboard(experiment, ws, log=QUIET)
    return {"path": path, "experiment": experiment, "ws": ws}


@pytest.fixture()
def con(demo):
    connection = queries.connect(demo["ws"].dashboard_db())
    yield connection
    connection.close()


def test_presentation_fields_are_validated(demo, tmp_path):
    exp = demo["experiment"]
    assert exp.clade == "SYNTH_clade" and exp.clade_notes == ["SYNTHETIC note"]
    assert exp.runs[PIPE].backbone_run == RAW and exp.runs[PIPE].model_attributes == ["Parent"]
    config = json.loads(demo["path"].read_text())
    for run in config["runs"]:
        if run["run_id"] == PIPE:
            run["backbone_run"] = "SYNTH_toolX_m1_B"  # another reference
            run["method_class"] = "nonsense"
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(config))
    with pytest.raises(ConfigError) as error:
        load_experiment(bad)
    assert any("backbone_run must name another run" in p for p in error.value.problems)
    assert any("method_class must be one of" in p for p in error.value.problems)


def test_presentation_fields_do_not_change_cache_keys(demo):
    plain = load_experiment(write_synthetic_demo(demo["path"].parent / "plain"))
    keys = lambda e: {  # noqa: E731
        (t.run.run_id, t.policy.id): t.key
        for t in runs_mod.plan(e, Workspace(e), prepare=True)
    }
    assert keys(plain) == keys(demo["experiment"])


def test_transition_counts_join_stored_rows(con):
    p = {"reference": "SYNTH_A", "policy": "A", "a": RAW, "b": PIPE}
    t = queries.transition(con, p)
    total = sum(c["genes"] for c in t["cells"])
    metric = lambda run, mid: con.execute(  # noqa: E731
        "SELECT numerator FROM metrics WHERE reference_id='SYNTH_A' AND policy_id='A' "
        "AND scope_id='all' AND run_id=? AND metric_id=?",
        (run, mid),
    ).fetchone()[0]
    assert total == metric(RAW, "reference_genes") == metric(PIPE, "reference_genes")
    for run, side in ((RAW, "a_exact"), (PIPE, "b_exact")):
        exact = sum(c["genes"] for c in t["cells"] if c[side] == 1)
        assert exact == metric(run, "cds_coordinate_exact_reference")
    genes = lambda **kw: queries.genes(  # noqa: E731
        con, {"reference": "SYNTH_A", "policy": "A", "focus_run": RAW, "compare_run": PIPE, **kw}
    )["total"]
    cell = lambda a, b: sum(  # noqa: E731
        c["genes"] for c in t["cells"] if c["a_exact"] == a and c["b_exact"] == b
    )
    assert genes(contrast="exact_in_focus") == cell(1, 0)
    assert genes(contrast="missing_in_focus") == cell(0, 1)
    assert genes(contrast="exact_in_both") == cell(1, 1)
    assert genes(contrast="exact_in_neither") == cell(0, 0)
    for c in t["cells"]:
        assert genes(status=c["a_outcome"], compare_status=c["b_outcome"]) == sum(
            x["genes"]
            for x in t["cells"]
            if (x["a_outcome"], x["b_outcome"]) == (c["a_outcome"], c["b_outcome"])
        )
    with pytest.raises(queries.QueryError):
        queries.transition(con, {"reference": "SYNTH_A", "policy": "A", "a": RAW})


def test_model_attributes_are_labels_of_the_checked_input(con):
    rows = con.execute(
        "SELECT source, key, COUNT(*) FROM tx_attributes GROUP BY source, key"
    ).fetchall()
    assert [(r[0], r[1]) for r in rows] == [(f"run:{PIPE}", "Parent")]
    t = queries.transition(
        con, {"reference": "SYNTH_A", "policy": "A", "a": RAW, "b": PIPE, "attribute": "Parent"}
    )
    assert sum(x["genes"] for x in t["by_attribute"]) == sum(c["genes"] for c in t["cells"])
    tx, gene = con.execute(
        "SELECT transcript_id, gene_id FROM transcripts WHERE source=? LIMIT 1", (f"run:{PIPE}",)
    ).fetchone()
    value = con.execute(
        "SELECT value FROM tx_attributes WHERE source=? AND transcript_id=?", (f"run:{PIPE}", tx)
    ).fetchone()[0]
    assert value.split(":")[-1] in (gene, gene.split(":")[-1])  # GFF3 Parent of the mRNA


def test_clade_api(demo):
    from http.server import ThreadingHTTPServer

    from ensembl.genes.annotation_qc.dashboard.server import Datasets, make_handler

    httpd = ThreadingHTTPServer(
        ("127.0.0.1", 0), make_handler(Datasets({"SYNTH": demo["ws"].dashboard_db()}))
    )
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"
    get = lambda path: json.loads(urllib.request.urlopen(base + path).read())  # noqa: E731
    try:
        exps = get("/api/experiments")
        assert exps[0]["clade"] == "SYNTH_clade" and exps[0]["species"]
        clade = get("/api/clade?clade=SYNTH_clade&metrics=reference_genes,locus_recovery_cds_overlap")
        (exp,) = clade["experiments"]
        assert exp["experiment"]["clade_notes"] == ["SYNTHETIC note"]
        assert {r["run_id"]: r["backbone_run"] for r in exp["runs"]}[PIPE] == RAW
        metrics = [m for ref in exp["references"] for m in ref["metrics"]]
        assert metrics and {m["metric_id"] for m in metrics} == {
            "reference_genes",
            "locus_recovery_cds_overlap",
        }
        assert {m["scope_id"] for m in metrics} == {"all"}
        assert get("/api/clade?clade=other")["experiments"] == []
        t = get(f"/api/transition?reference=SYNTH_A&policy=B&a={RAW}&b={PIPE}")
        assert t["policy"] == "B" and t["cells"]
    finally:
        httpd.shutdown()


def test_sequence_check_follows_genome_mismatch():
    scan = {"sequences": {"chr1": {"max_end": 10}, "chrX": {"max_end": 5}}}
    for mode, level in (("error", "error"), ("exclude", "warning"), ("warn", "warning")):
        issues = []
        out = _sequence_check(scan, {"chr1": 100}, "ref", issues, None, mode)
        assert out["missing_from_fasta"] == ["chrX"]
        assert [i["level"] for i in issues] == [level]
        assert (mode in issues[0]["message"]) == (mode != "error")
