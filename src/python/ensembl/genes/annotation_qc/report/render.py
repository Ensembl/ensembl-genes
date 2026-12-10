"""
Portable HTML report of an assessment result bundle.

Reads the bundle only (manifest.json, validation.json, metric_definitions.json,
metrics.tsv, distributions/, diagnostics/, features/, evidence/, run_info.json); it opens
no database, starts no server and recomputes nothing. Values are embedded as
written in the bundle; the page's script only selects and formats them. The
output is one self-contained HTML file (inline CSS and JavaScript, no external
resources), so it works offline and can be regenerated at any time.

Bundle text is embedded as JSON in a <script type="application/json"> element
with <, > and & escaped, and the page inserts it with textContent: untrusted
identifiers cannot inject markup.

Large tables are embedded up to a cap (diagnostics: DIAGNOSTIC_CAP rows per
module, most severe first, then file order; examples: EXAMPLE_CAP). Whenever a
table is cut, the page shows a truncation notice with the number embedded, the
total, how the embedded rows were chosen, per-code totals for diagnostics, and
the bundle file holding every row.
"""

from __future__ import annotations

import hashlib
import html
import json
from pathlib import Path

import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.components import MODULES, report_identity

TEMPLATES = Path(__file__).resolve().parent / "templates"
DIAGNOSTIC_CAP = 2000
EXAMPLE_CAP = 500
GAP_EXAMPLES_PER_CATEGORY = 25
SEQUENCE_CAP = 1000
EVIDENCE_SOURCE_COLUMNS = [
    "source_id", "type", "format", "level", "file_name", "bytes", "registration_status", "registration_reason",
    "processing_state", "usability", "usability_reason", "declared_checksum", "duplicate_of", "material_group",
    "derived_from", "missing_critical", "limitations_declared", "limitations_derived",
    # evidence_sources/1.1 (absent from 1.0 tables: skipped)
    "content_reader", "records_read", "records_accepted", "records_rejected", "records_unresolved",
    "assembly_compatibility", "assembly_identity_basis", "content_sha256", "strain", "assembly_accession_declared",
]
# source_profiles.tsv rows shown as one row per source (section, key) -> column
EVIDENCE_PROFILE_FIELDS = {
    ("content", "observations"): "observations", ("content", "distinct_junctions"): "distinct",
    ("content", "invalid_lines"): "invalid", ("content", "duplicate_exact"): "dup_exact",
    ("content", "duplicate_conflicting"): "dup_conflicting", ("content", "sequence_regions_observed"): "regions",
    ("strand", "+"): "strand_plus", ("strand", "-"): "strand_minus", ("strand", "."): "strand_undefined",
    ("motif", "0:non_canonical"): "non_canonical", ("motif", "1:GT/AG"): "GT/AG", ("motif", "2:CT/AC"): "CT/AC",
    ("content", "multimapping_only_observations"): "multimap_only",
    ("unique_reads", "median"): "unique_median", ("unique_reads", "p90"): "unique_p90", ("unique_reads", "max"): "unique_max",
    ("multimapping_reads", "max"): "multi_max", ("max_overhang", "median"): "overhang_median",
    ("max_overhang", "max"): "overhang_max", ("intron_length", "min"): "intron_min", ("intron_length", "max"): "intron_max",
}


def _records(frame: pd.DataFrame) -> list[dict]:
    """Rows as written: strings, None for empty cells."""
    frame = frame.astype(object).where(frame.notna(), None)
    return frame.to_dict("records")


def _columnar(frame: pd.DataFrame) -> dict:
    """Compact form {columns, rows: [[...]]}; the page expands it to records."""
    frame = frame.astype(object).where(frame.notna(), None)
    return {"columns": list(frame.columns), "rows": frame.values.tolist()}


def _read(path: Path) -> pd.DataFrame | None:
    return contract.read_tsv(path) if path.exists() else None


def _table(frame: pd.DataFrame | None, columns: list[str] | None, cap: int) -> dict | None:
    if frame is None:
        return None
    columns = [c for c in (columns or list(frame.columns)) if c in frame.columns]
    return {"columns": columns, "rows": _records(frame[columns].head(cap)), "total": int(len(frame)),
            "selection": f"the first {cap:,} rows in file order"}


def _diagnostics(frame: pd.DataFrame) -> dict:
    """Most severe first (stable, so file order within a severity), capped, with per-code totals."""
    rank = frame["severity"].map({s: i for i, s in enumerate(contract.SEVERITIES)}).fillna(len(contract.SEVERITIES))
    ordered = frame.iloc[rank.to_numpy().argsort(kind="stable")]
    embedded = ordered.head(DIAGNOSTIC_CAP)
    totals, shown = frame["code"].value_counts(), embedded["code"].value_counts()
    return {
        "total": int(len(frame)),
        "rows": _records(embedded),
        "by_code": {str(c): {"total": int(n), "embedded": int(shown.get(c, 0))} for c, n in sorted(totals.items())},
        "selection": f"most severe first, then file order, at most {DIAGNOSTIC_CAP:,}",
    }


def load(bundle: Path) -> dict:
    """Everything the page shows, read from the bundle."""
    bundle = Path(bundle)
    manifest_bytes = (bundle / "manifest.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    validation = json.loads((bundle / "validation.json").read_text())
    defs = json.loads((bundle / "metric_definitions.json").read_text())
    run_info_path = bundle / "run_info.json"
    run_info = json.loads(run_info_path.read_text()) if run_info_path.exists() else None
    if run_info:
        run_info = {k: run_info.get(k) for k in ("started", "finished", "runtime_seconds", "step_seconds", "peak_memory")}
    metrics = contract.read_tsv(bundle / "metrics.tsv")

    distributions = {}
    for module in MODULES:
        frame = _read(bundle / "distributions" / f"{module}.tsv")
        if frame is not None:
            distributions[module] = _columnar(frame)
    diagnostics = {}
    for module in MODULES:
        frame = _read(bundle / "diagnostics" / f"{module}.tsv.gz")
        if frame is not None:
            diagnostics[module] = _diagnostics(frame)

    examples = {}
    cds = _read(bundle / "features" / "cds_integrity.cds.tsv.gz")
    if cds is not None:
        flagged = cds[(cds["orf_complete"] != "true") | (cds["internal_stop"] == "undocumented")]
        examples["cds"] = _table(
            flagged,
            ["transcript_id", "gene_id", "seqid", "strand", "cds_length", "first_phase", "genetic_code",
             "start_codon", "start_class", "terminal_codon", "next_codon", "terminal_stop", "internal_stop",
             "internal_stop_positions", "ambiguous_bases", "protein_length", "orf_complete",
             "not_assessable_reason", "start_reason", "terminal_reason", "documented_exception"],
            EXAMPLE_CAP,
        )
        examples["cds"]["selection"] = f"the first {EXAMPLE_CAP:,} in transcript_id order"
    gaps = _read(bundle / "features" / "gaps.gaps.tsv.gz")
    if gaps is not None:
        picked = gaps.groupby("category", sort=True, group_keys=False).head(GAP_EXAMPLES_PER_CATEGORY)
        examples["gaps"] = _table(
            picked,
            ["category", "transcript_id", "seqid", "start", "end", "strand", "length", "frame_relation",
             "donor", "acceptor", "motif", "excised", "excised_is_stop", "documented"],
            EXAMPLE_CAP,
        )
        examples["gaps"]["total"] = int(len(gaps))
        examples["gaps"]["per_category"] = GAP_EXAMPLES_PER_CATEGORY
        examples["gaps"]["selection"] = f"the first {GAP_EXAMPLES_PER_CATEGORY} of each category in coordinate order"
    tables = {}
    sequences = _read(bundle / "features" / "assembly.sequences.tsv.gz")
    if sequences is not None:
        tables["assembly_sequences"] = _table(sequences, None, SEQUENCE_CAP)

    evidence = None
    sources = _read(bundle / "evidence" / "sources.tsv")
    if sources is not None:  # schema 1.1 with --evidence; 1.0 bundles and no-evidence runs have none
        checks = _read(bundle / "evidence" / "checks.tsv")
        relations = _read(bundle / "evidence" / "relations.tsv")
        counts = checks.groupby(["stage", "result"], sort=True).size() if checks is not None else None
        profiles = _read(bundle / "evidence" / "source_profiles.tsv")
        profile_rows = []
        if profiles is not None and len(profiles):
            for source_id, group in profiles.groupby("source_id", sort=True):
                values = {(r.section, r.key): r.value for r in group.itertuples()}
                profile_rows.append({"source_id": source_id, **{name: values.get(key) for key, name in EVIDENCE_PROFILE_FIELDS.items()}})
        junction = None
        js_dir = bundle / "evidence" / "junction_support"
        js_summary = _read(js_dir / "summary.tsv")
        if js_summary is not None:  # M2.1b: STAR junction support
            js_dist = _read(js_dir / "distributions.tsv")
            keep = js_dist["variable"].isin(["assessability", "observation_class", "coordinate_match", "location_class"]) \
                if js_dist is not None else None
            js_tx = _read(js_dir / "transcript_summary.tsv")
            js_src = _read(js_dir / "sources.tsv")
            junction = {
                "summary": _records(js_summary),
                "distributions": _records(js_dist[keep & (js_dist["scope"] == "all")]) if js_dist is not None else [],
                "transcripts": _records(js_tx[js_tx["scope"] == "all"]) if js_tx is not None else [],
                "sources": _records(js_src) if js_src is not None else [],
            }
        evidence = {
            "junction": junction,
            "profiles": profile_rows,
            "sources": _records(sources[[c for c in EVIDENCE_SOURCE_COLUMNS if c in sources.columns]]),
            "relations": _records(relations) if relations is not None else None,
            "check_counts": [{"stage": k[0], "result": k[1], "checks": int(n)} for k, n in counts.items()]
            if counts is not None else [],
        }

    definition_list = [
        {k: m.get(k, "") for k in ("metric_id", "module", "name", "unit", "kind", "population", "definition",
                                   "applicability", "definition_status")}
        for m in defs["metrics"]
    ]
    scopes = list(dict.fromkeys(metrics["scope"].tolist())) or ["all"]
    if "all" in scopes:
        scopes.remove("all")
        scopes.insert(0, "all")
    ident = report_identity()
    return {
        "report": {
            "identity": {k: ident[k] for k in ("scheme", "component", "fingerprint")},
            "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        },
        "manifest": manifest,
        "validation": validation,
        "definition_list": definition_list,
        "conventions": defs.get("conventions", {}),
        "metrics": _columnar(metrics),
        "distributions": distributions,
        "diagnostics": diagnostics,
        "examples": examples,
        "tables": tables,
        "run_info": run_info,
        "scopes": scopes,
        "evidence": evidence,
    }


def embed_json(data) -> str:
    """JSON safe inside a <script> element (no '<', '>' or '&' characters)."""
    text = json.dumps(data, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return text.replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e").replace(
        "\u2028", "\\u2028").replace("\u2029", "\\u2029")


def render(bundle: Path) -> str:
    data = load(bundle)
    annotation = (data["manifest"].get("inputs") or {}).get("annotation") or {}
    title = f"Annotation QC: {annotation.get('name', 'assessment')}"
    page = (TEMPLATES / "report.html").read_text()
    # Placeholders are replaced in a fixed order; DATA last, so bundle text is never re-scanned.
    page = page.replace("/*__CSS__*/", (TEMPLATES / "report.css").read_text())
    page = page.replace("/*__JS__*/", (TEMPLATES / "report.js").read_text())
    # underscores escaped too, so a file name can never form a placeholder
    page = page.replace("__TITLE__", html.escape(title).replace("_", "&#95;"))
    page = page.replace("__REPORT_FINGERPRINT__", data["report"]["identity"]["fingerprint"])
    return page.replace("__DATA__", embed_json(data))


def write_report(bundle: Path, output: Path) -> Path:
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(render(Path(bundle)), encoding="utf-8")
    return output
