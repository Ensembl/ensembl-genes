"""
How the dashboard presents CDS and exon results (tiny SYNTHETIC annotations).

A CDS-only prediction with an exact CDS can be exon class Partial_Match when the reference
has UTRs. These tests build a real dataset (comparator -> import -> build) and check the
labels, filters and TSV export. Page functions run under Node when it is available.
Presentation only: no stored comparator value may change.
"""

import csv
import io
import json
import re
import shutil
import sqlite3
import subprocess
import sys
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

import ensembl.genes.annotation_qc as aqc
from ensembl.genes.annotation_qc.benchmark.config import load_experiment
from ensembl.genes.annotation_qc.benchmark.importer import import_benchmark
from ensembl.genes.annotation_qc.benchmark.store import build_dashboard
from ensembl.genes.annotation_qc.benchmark.workspace import Workspace
from ensembl.genes.annotation_qc.dashboard import queries
from ensembl.genes.annotation_qc.dashboard.server import Datasets, make_handler

CLI = [sys.executable, "-m", "ensembl.genes.annotation_qc.cli"]
STATIC = Path(aqc.__file__).parent / "dashboard" / "static"
DICTIONARY = Path(aqc.__file__).parent / "benchmark" / "metric_dictionary.json"
QUIET = lambda *a, **k: None  # noqa: E731
CDS_LABEL = "CDS structural class"
EXON_LABEL = "Exon class (UTR-inclusive)"
NODE = shutil.which("node")

# gene, strand, CDS, exons with UTRs
REFERENCE = [
    ("g_exact", "+", [(1001, 1300), (1601, 1900)], [(501, 1300), (1601, 2600)]),
    ("g_utr", "+", [(5001, 5300), (5601, 5900)], [(5001, 5300), (5601, 5900), (7001, 7600)]),
    ("g_boundary", "+", [(10001, 10300), (10601, 10900)], [(9901, 10300), (10601, 11000)]),
]
PREDICTIONS = [
    ("p_exact", "+", [(1001, 1300), (1601, 1900)]),  # exact CDS; UTR-containing exons differ
    ("p_utr", "+", [(7101, 7400)]),  # inside a UTR exon of g_utr: no shared CDS
    ("p_boundary", "+", [(10031, 10300), (10601, 10900)]),  # same intron, different start
    ("p_novel", "+", [(20001, 20300)]),
]


def _gff(kind, start, end, strand, attrs):
    return "\t".join(("1", "synthetic", kind, str(start), str(end), ".", strand, ".", attrs))


def _write_inputs(root):
    (root / "genome.fa").write_text(">1\n" + "ACGT" * 7500 + "\n")
    lines = ["##gff-version 3"]
    for gene, strand, cds, exons in REFERENCE:
        lines.append(_gff("gene", exons[0][0], exons[-1][1], strand, f"ID=gene:{gene};biotype=protein_coding"))
        lines.append(_gff("mRNA", exons[0][0], exons[-1][1], strand,
                          f"ID=transcript:{gene}.t1;Parent=gene:{gene};biotype=protein_coding"))  # fmt: skip
        lines += [_gff("exon", s, e, strand, f"Parent=transcript:{gene}.t1") for s, e in exons]
        lines += [_gff("CDS", s, e, strand, f"ID=CDS:{gene};Parent=transcript:{gene}.t1") for s, e in cds]
    (root / "reference.gff3").write_text("\n".join(lines) + "\n")
    lines = ["##gff-version 3"]
    for gene, strand, cds in PREDICTIONS:
        lines.append(_gff("gene", cds[0][0], cds[-1][1], strand, f"ID={gene}"))
        lines.append(_gff("mRNA", cds[0][0], cds[-1][1], strand, f"ID={gene}.t1;Parent={gene}"))
        lines += [_gff("CDS", s, e, strand, f"ID=cds_{gene};Parent={gene}.t1") for s, e in cds]
    (root / "query.gff3").write_text("\n".join(lines) + "\n")


@pytest.fixture(scope="module")
def dataset(tmp_path_factory):
    root = tmp_path_factory.mktemp("labels")
    _write_inputs(root)
    argv = CLI + [
        "pairwise-compare", "--reference", "reference.gff3", "--query", "query.gff3",
        "--genome", "genome.fa", "--genome-mismatch", "error",
        "--evaluation-mode", "protein_coding", "--reference-transcript-biotypes", "protein_coding",
        "--reference-transcript-selection", "longest_cds", "--query-transcript-selection", "longest_cds",
        "--export-evaluated-models", "ids", "--outdir", "results/run/original/B",
    ]  # fmt: skip
    done = subprocess.run(argv, cwd=root, capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr[-3000:]
    config = {
        "config_version": 2,
        "experiment": {"id": "labels", "title": "labels", "synthetic": True},
        "output_dir": "workspace",
        "evaluation": {
            "evaluation_mode": "protein_coding",
            "reference_gene_biotypes": [],
            "reference_transcript_biotypes": ["protein_coding"],
            "genome_mismatch": "error",
        },
        "policies": {
            "B": {"label": "Longest CDS", "reference_transcript_selection": "longest_cds",
                  "query_transcript_selection": "longest_cds"},  # fmt: skip
        },
        "references": [{
            "id": "ref", "species": "synthetic", "assembly": "S1", "annotation": "reference.gff3",
            "genome": "genome.fa", "scope": {"type": "all", "label": "Whole assembly"},
        }],  # fmt: skip
        "runs": [{"run_id": "run", "reference": "ref", "tool": "Predictor", "annotation": "query.gff3"}],
        "import": {"results_dirs": ["results/run/original"]},
    }
    path = root / "config.json"
    path.write_text(json.dumps(config))
    experiment = load_experiment(path)
    workspace = Workspace(experiment)
    import_benchmark(experiment, workspace, None, log=QUIET)
    return build_dashboard(experiment, workspace, log=QUIET)


def _predictions(db, **params):
    con = queries.connect(db)
    try:
        return queries.query_genes(con, {"reference": "ref", "policy": "B", "run": "run", **params})["rows"]
    finally:
        con.close()


def _definition(source, name):
    for pattern, flags in (
        (rf"^const {name}\b.*$", re.M),
        (rf"^function {name}\(.*\}}$", re.M),
        (rf"^function {name}\([^\n]*\{{\n.*?^\}}$", re.M | re.S),
    ):
        found = re.search(pattern, source, flags)
        if found:
            return found.group(0)
    raise AssertionError(f"{name} not found in app.js")


@pytest.fixture(scope="module")
def page():
    """Run functions of app.js (no browser): page(expression) -> its JSON value."""
    if not NODE:
        pytest.skip("Node is not available")
    source = (STATIC / "app.js").read_text()
    names = ("esc", "fmtInt", "CDS_CLASS_LABEL", "cdsClassText", "classLines", "predRow", "cdsDifferences")
    defs = "\n".join(_definition(source, name) for name in names)

    def run(expression):
        code = f"{defs}\nprocess.stdout.write(JSON.stringify({expression}));"
        done = subprocess.run([NODE, "-e", code], capture_output=True, text=True, check=False)
        assert done.returncode == 0, done.stderr[-2000:]
        return json.loads(done.stdout)

    return run


def _rows_by_id(db):
    return {row["gene_id"]: row for row in _predictions(db)}


def test_stored_classes_are_the_comparators(dataset):
    rows = _rows_by_id(dataset)
    assert (rows["p_exact"]["classification_cds"], rows["p_exact"]["classification"]) == ("Exact_Match", "Partial_Match")
    assert rows["p_exact"]["cds_exact"] == 1
    assert (rows["p_utr"]["classification_cds"], rows["p_utr"]["cds_shared_bases"]) == ("Partial_Match", 0)
    assert rows["p_novel"]["classification_cds"] == "Novel"


def test_exact_cds_is_not_presented_as_partial(dataset, page):
    row = _rows_by_id(dataset)["p_exact"]
    html = page(f"predRow({json.dumps(row)})")
    cds_cell = re.search(r'<td class="cds-class">(.*?)</td>', html).group(1)
    exon_cell = re.search(r'<td class="small muted exon-class">(.*?)</td>', html).group(1)
    assert cds_cell == "Exact_Match" and "Partial_Match" not in cds_cell
    assert exon_cell == "Partial_Match"
    assert html.index('class="cds-class"') < html.index('exon-class"')


def test_table_headers_name_both_classes_with_cds_first():
    source = (STATIC / "app.js").read_text()
    header = next(line for line in source.splitlines() if "Predicted gene (comparison ID)" in line)
    assert header.index("CDS_CLASS_LABEL") < header.index("EXON_CLASS_LABEL")
    assert "<th>Classification</th>" not in source
    assert f'EXON_CLASS_LABEL = "{EXON_LABEL}"' in source
    assert f'CDS_CLASS_LABEL = "{CDS_LABEL}"' in source


def test_filter_controls_are_labelled():
    html = (STATIC / "index.html").read_text()
    assert html.index('id="pcds"') < html.index('id="pclass"')
    assert f'aria-label="{EXON_LABEL}"' in html and f"{EXON_LABEL}: any" in html
    assert f'aria-label="{CDS_LABEL}"' in html and f"{CDS_LABEL}: any" in html
    assert "all classifications" not in html
    assert "CDS class" not in html


def _says_exact_match_is_not_identical_coordinates(text):
    assert "start and stop may differ" in text
    assert "does not mean identical CDS coordinates" in text
    assert "coordinate-exact" in text
    assert "each gene at most once" in text


def test_tooltip_separates_structural_class_from_exact_cds():
    source = (STATIC / "app.js").read_text()
    _says_exact_match_is_not_identical_coordinates(next(line for line in source.splitlines() if line.startswith("const CDS_CLASS_TIP")))
    assert '" · CDS " +' not in source  # a track label must not read "CDS Exact_Match"


def test_documentation_separates_structural_class_from_exact_cds():
    # documentation is read from the checkout (READMEs are not package data of an installed wheel)
    package = Path(__file__).resolve().parents[2] / "src/python/ensembl/genes/annotation_qc"
    notes = json.loads(DICTIONARY.read_text())["notes"]
    _says_exact_match_is_not_identical_coordinates(next(n for n in notes if n.startswith(CDS_LABEL)))
    assert "structural class" in (package / "README.md").read_text()
    text = re.sub(r"\s+", " ", (package / "dashboard" / "README.md").read_text())
    _says_exact_match_is_not_identical_coordinates(text)
    assert "cds_class`" not in text


def test_cds_class_filter_is_separate_from_exon_class_filter(dataset):
    ids = lambda **p: sorted(r["gene_id"] for r in _predictions(dataset, **p))  # noqa: E731
    assert ids(classification_cds="Exact_Match") == ["p_boundary", "p_exact"]
    assert ids(classification="Partial_Match") == ["p_boundary", "p_exact", "p_utr"]
    assert ids(classification_cds="Partial_Match") == ["p_utr"]
    assert ids(classification_cds="Exact_Match", classification="Exact_Match") == []


def test_tsv_export_names_both_classes(dataset):
    server = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(Datasets({"labels": dataset})))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        url = f"http://127.0.0.1:{server.server_address[1]}/api/predictions?reference=ref&policy=B&run=run&format=csv"
        text = urllib.request.urlopen(url).read().decode()
    finally:
        server.shutdown()
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    columns = reader.fieldnames
    assert columns.index("cds_structural_class") < columns.index("exon_class_utr_inclusive")
    assert columns.index("cds_structural_class") + 1 == columns.index("cds_structural_class_note")
    for old in ("classification", "classification_cds", "cds_class", "cds_exact", "one_to_one_partner"):
        assert old not in columns
    rows = {row["gene_id"]: row for row in reader}
    assert (rows["p_exact"]["cds_structural_class"], rows["p_exact"]["exon_class_utr_inclusive"]) == ("Exact_Match", "Partial_Match")
    # The comparator's value is kept; the note says there is no coding overlap.
    assert (rows["p_utr"]["cds_structural_class"], rows["p_utr"]["cds_structural_class_note"]) == ("Partial_Match", "no_shared_cds")
    assert rows["p_utr"]["cds_shared_bases"] == "0"
    # The same structural class, told apart by the stricter columns.
    measures = ("cds_structural_class", "cds_structural_class_note", "cds_coordinate_exact_best_pair", "one_to_one_exact_cds_partner")
    assert tuple(rows["p_exact"][m] for m in measures) == ("Exact_Match", "", "1", "g_exact")
    assert tuple(rows["p_boundary"][m] for m in measures) == ("Exact_Match", "", "0", "")


def test_json_keeps_the_comparators_column_names(dataset):
    row = _rows_by_id(dataset)["p_utr"]
    assert {"classification_cds", "classification", "cds_exact", "one_to_one_partner"} <= set(row)
    assert not {"cds_structural_class", "cds_structural_class_note"} & set(row)


def test_partial_without_shared_cds_says_so(dataset, page):
    rows = _rows_by_id(dataset)
    assert page(f"cdsClassText({json.dumps(rows['p_utr'])})") == "Partial_Match (no shared CDS)"
    assert page(f"cdsClassText({json.dumps(rows['p_exact'])})") == "Exact_Match"
    lines = page(f"classLines({json.dumps(rows['p_exact'])})")
    assert lines == f"{CDS_LABEL}: Exact_Match\n{EXON_LABEL}: Partial_Match"


def _gene(db, gene_id):
    con = queries.connect(db)
    try:
        return queries.gene_detail(con, "ref", "B", gene_id)["outcomes"]["run"]
    finally:
        con.close()


def test_cds_differences_need_shared_cds(dataset, page):
    no_cds = _gene(dataset, "g_utr")
    assert no_cds["cds_shared_bases"] == 0 and no_cds["cds_start_diff_bp"] is not None  # stored value kept
    text = page(f"cdsDifferences({json.dumps(no_cds)})")
    assert "not comparable: no shared CDS" in text and " bp" not in text.split("data-tip")[0]
    shared = _gene(dataset, "g_boundary")
    assert page(f"cdsDifferences({json.dumps(shared)})") == "start -30 bp"
    assert page(f"cdsDifferences({json.dumps(_gene(dataset, 'g_exact'))})") == "identical CDS"


def test_span_wording_and_support_wording():
    html = (STATIC / "index.html").read_text()
    source = (STATIC / "app.js").read_text()
    wording = "Same-strand span contact only; no shared CDS; not recovered as a CDS locus"
    assert wording in source and "not recovered as a CDS locus" in html
    assert "locus found without CDS overlap" not in html
    assert "supported by the reference annotation" in source and "recovered in predictions" in source
    assert "independent transcriptomic support" in html
    assert "unsupported" not in html


def _all_text(dictionary):
    parts = list(dictionary["notes"])
    for group in dictionary["groups"]:
        parts += [group["label"], group.get("note", "")]
    for metric in dictionary["metrics"]:
        parts += [metric["label"], metric["definition"], *metric["limitations"]]
    return "\n".join(parts)


def test_dictionary_wording():
    dictionary = json.loads(DICTIONARY.read_text())
    text = _all_text(dictionary)
    assert "near zero" not in text
    assert "paired by gene-record spans" not in text
    assert "variants are supplementary" not in text and "Compare original-coordinate" not in text
    metrics = {m["id"]: m for m in dictionary["metrics"]}
    assert "Depends on whether the reference transcript has UTRs" in metrics["exon_coordinate_exact_reference"]["limitations"][0]
    assert "not independent transcriptomic support" in metrics["query_unique_cds_introns_supported"]["limitations"][1]
    groups = {g["id"]: g for g in dictionary["groups"]}
    for group in ("loci", "predictions"):
        assert "UTR" in groups[group]["note"] and "not coding prediction errors" in groups[group]["note"]


def test_dictionary_holds_text_only():
    for metric in json.loads(DICTIONARY.read_text())["metrics"]:
        assert set(metric) == {"id", "group", "label", "definition", "limitations"}, metric["id"]


@pytest.fixture
def older_dataset(dataset, tmp_path):
    """A copy of the dataset whose stored texts are those of an earlier build."""
    copy = tmp_path / "copy.sqlite"
    shutil.copy(dataset, copy)
    wal = dataset.with_name(dataset.name + "-wal")
    if wal.exists():
        shutil.copy(wal, tmp_path / "copy.sqlite-wal")
    con = sqlite3.connect(copy)
    con.execute(
        "UPDATE meta SET value=? WHERE key='metric_dictionary'",
        (json.dumps({"notes": ["old"], "groups": [], "metrics": []}),),
    )
    record = {"limitations": [{"id": "stop_harmonised_best_pair_chain", "text": "Supplementary stop-harmonised variant"},
                              {"id": "other", "text": "unchanged"}]}  # fmt: skip
    con.execute("UPDATE results SET record=?", (json.dumps(record),))
    con.commit()
    con.close()
    return copy


def test_read_time_text_never_touches_stored_values(dataset, older_dataset):
    before = sqlite3.connect(older_dataset).execute("SELECT value FROM meta WHERE key='metric_dictionary'").fetchone()
    con = queries.connect(older_dataset)
    try:
        meta = queries.meta(con)
        overview = queries.overview(con, "ref")
    finally:
        con.close()
    assert meta["metric_dictionary"] == json.loads(DICTIONARY.read_text())
    assert meta["metric_dictionary_at_build"]["notes"] == ["old"]
    limitations = {item["id"]: item["text"] for item in overview["results"][0]["limitations"]}
    assert limitations["stop_harmonised_best_pair_chain"].startswith("Stop-harmonised result under policy A")
    assert "Supplementary" not in limitations["stop_harmonised_best_pair_chain"]
    assert limitations["other"] == "unchanged"
    con = queries.connect(dataset)
    try:
        assert overview["metrics"] == queries.overview(con, "ref")["metrics"]
    finally:
        con.close()
    assert sqlite3.connect(older_dataset).execute("SELECT value FROM meta WHERE key='metric_dictionary'").fetchone() == before


def test_tsv_export_keeps_a_legacy_schema(dataset):
    """tsv_schema=1.0 gives the pre-v1.0.1 download column for column; values are the same."""
    server = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(Datasets({"labels": dataset})))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{server.server_address[1]}/api/predictions?reference=ref&policy=B&run=run&format=csv"
    try:
        current = urllib.request.urlopen(base)
        legacy = urllib.request.urlopen(base + "&tsv_schema=1.0")
        current_text, legacy_text = current.read().decode(), legacy.read().decode()
        assert current.headers["X-Annotation-QC-TSV-Schema"] == "predictions/2.0"
        assert legacy.headers["X-Annotation-QC-TSV-Schema"] == "predictions/1.0"
        with pytest.raises(urllib.error.HTTPError):
            urllib.request.urlopen(base + "&tsv_schema=3.0")
    finally:
        server.shutdown()
    old = list(csv.DictReader(io.StringIO(legacy_text), delimiter="\t"))
    new = {r["gene_id"]: r for r in csv.DictReader(io.StringIO(current_text), delimiter="\t")}
    assert list(old[0]) == list(queries.PREDICTIONS_TSV_LEGACY_COLUMNS)
    renamed = {
        "classification": "exon_class_utr_inclusive",
        "classification_cds": "cds_structural_class",
        "cds_exact": "cds_coordinate_exact_best_pair",
        "one_to_one_partner": "one_to_one_exact_cds_partner",
    }
    assert len(old) == len(new)
    for row in old:
        for column, value in row.items():
            assert new[row["gene_id"]][renamed.get(column, column)] == value, (row["gene_id"], column)
