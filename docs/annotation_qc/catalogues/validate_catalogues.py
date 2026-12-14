"""Check the developer catalogues in this folder (standard library only).

    python docs/annotation_qc/catalogues/validate_catalogues.py [--eam-root PATH]

Checks: every TSV parses with a constant column count and unique ids; development_backlog.json parses;
every cross-reference resolves (tasks, decisions, missing inputs, modules, inputs, datasets, metrics,
recommended first tasks, ids quoted in backticks in docs/annotation_qc/*.md and AGENTS.md); task and
module dependencies have no cycles; repository paths cited for implemented code exist; paths labelled
PROPOSED do not exist yet; nothing proposed is marked implemented; the generated part of
DEVELOPMENT_ROADMAP.md matches the backlog (render_roadmap.py); the public documentation contains no
internal storage paths, personal paths, assembly accessions, data-root values or file checksums.
EAM paths (prefix "EAM:") are checked only with --eam-root. Exit status 1 on any error.

Project-specific records (named datasets, storage locations, data-use assignments, staging lists) are
not part of this repository; authorised project developers get them, with their own check, separately.
"""

import argparse
import csv
import glob
import json
import re
import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
DOCS = HERE.parent
errors: list[str] = []


def err(msg):
    errors.append(msg)


def tsv(name, key):
    path = HERE / name
    with open(path, newline="") as fh:
        lines = fh.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    width = len(lines[0].split("\t"))
    for n, line in enumerate(lines[1:], 2):
        if len(line.split("\t")) != width:
            err(f"{name}:{n}: {len(line.split(chr(9)))} columns, header has {width}")
    rows = list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))
    ids = [r[key] for r in rows]
    for dup in sorted({i for i in ids if ids.count(i) > 1}):
        err(f"{name}: duplicate {key} {dup}")
    for i in ids:
        if not i:
            err(f"{name}: empty {key}")
    return rows, set(ids)


def split(value):
    return [v.strip() for v in re.split(r";", value or "") if v.strip()]


def check_refs(where, values, known, allow=()):
    for v in values:
        if v in known or any(re.fullmatch(a, v) for a in allow):
            continue
        err(f"{where}: unknown reference {v}")


def repo_path_exists(p):
    p = p.strip().rstrip(",")
    if any(ch in p for ch in "*?["):
        return bool(glob.glob(str(REPO / p)))
    return (REPO / p).exists()


def check_paths(where, values, eam_root):
    for raw in values:
        for p in re.split(r";\s*", raw):
            p = p.strip()
            if not p:
                continue
            if p.startswith("PROPOSED:"):
                target = p.split(":", 1)[1].strip().split(" ")[0]
                if target.startswith(("src/", "tests/", "docs/")) and repo_path_exists(target):
                    err(f"{where}: path labelled PROPOSED already exists: {target}")
                continue
            if p.startswith("EAM:"):
                if eam_root and not (Path(eam_root) / p[4:]).exists():
                    err(f"{where}: EAM path not found: {p}")
                continue
            first = p.split(" ")[0]
            if first.startswith(("src/", "tests/", "docs/")) or first == "pyproject.toml":
                if not repo_path_exists(first):
                    err(f"{where}: path not found: {first}")


def cycles(graph, label):
    state = {}

    def visit(n, stack):
        state[n] = 1
        for m in graph.get(n, ()):
            if state.get(m) == 1:
                err(f"{label}: dependency cycle {' -> '.join(stack + [n, m])}")
            elif m not in state:
                visit(m, stack + [n])
        state[n] = 2

    for n in graph:
        if n not in state:
            visit(n, [])


# Internal or personal details that must not enter the public documentation and catalogues.
RESTRICTED = [
    (r"/nfs/|/hps/|/lustre/", "internal storage path"),
    (r"/Users/|/home/[a-z]", "personal path"),
    (r"\bGDM_[A-Z0-9_]*ROOT\b|\bensembl_gdm\b", "internal data-root name"),
    (r"\bGC[AF]_\d{9}\.\d+\b", "assembly accession (dataset selections stay internal)"),
    (r"dataset_split\.csv|\b(?:held[- ]out|test[- ]split|training[- ]split) (?:assembl|dataset|mammal)", "dataset-split detail"),
    (r"\b[0-9a-f]{64}\b", "file checksum"),
]


def public_safety(agents):
    files = [p for p in DOCS.rglob("*") if p.is_file() and p.suffix in (".md", ".tsv", ".json")
             and "reference_scripts" not in p.parts]
    files += [agents] if agents.exists() else []
    for f in sorted(files):
        text = f.read_text()
        for pattern, what in RESTRICTED:
            for m in re.finditer(pattern, text):
                line = text.count("\n", 0, m.start()) + 1
                err(f"{f.relative_to(REPO)}:{line}: {what} in public documentation: {m.group(0)!r}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--eam-root", help="checkout of ensembl-annotation-metrics, to check EAM: paths")
    a = ap.parse_args(argv)

    modules, mod_ids = tsv("module_inventory.tsv", "module_id")
    inputs, in_ids = tsv("input_requirements.tsv", "input_id")
    metrics, metric_ids = tsv("metric_catalogue.tsv", "metric_id")
    datasets, ds_ids = tsv("dataset_inventory.tsv", "dataset_id")
    backlog = json.loads((HERE / "development_backlog.json").read_text())
    tasks = {t["id"]: t for t in backlog["tasks"]}
    if len(tasks) != len(backlog["tasks"]):
        err("development_backlog.json: duplicate task ids")
    dec_ids = {d["id"] for d in backlog["decisions"]}
    mi_ids = {m["id"] for m in backlog["missing_inputs"]}
    all_ids = set(tasks) | dec_ids | mod_ids | in_ids | ds_ids | metric_ids
    WILD = (r"ds\.class\.\*", r"ds\.synthetic_\*")

    # modules
    for m in modules:
        w = f"module_inventory {m['module_id']}"
        check_refs(w + " dependencies", split(m["dependencies"]), mod_ids)
        check_refs(w + " input_ids", split(m["input_ids"]), in_ids)
        check_refs(w + " backlog_task_ids", split(m["backlog_task_ids"]), set(tasks))
        planned = m["status"] == "planned"
        if planned != m["module_id"].startswith("plan."):
            err(f"{w}: plan.* ids and status planned must coincide")
        if planned and not m["source_paths"].startswith("PROPOSED:"):
            err(f"{w}: planned module without PROPOSED source path")
        if m["status"] in ("implemented", "implemented_legacy") and m["authoritative_repository"] == "Ensembl/ensembl-genes":
            for p in split(m["source_paths"]) + split(m["test_paths"]):
                first = p.split(" ")[0]
                if first.startswith(("src/", "tests/")) and not repo_path_exists(first):
                    err(f"{w}: path not found: {first}")
        if planned:  # every path of a planned module is proposed
            parts = re.split(r";\s*", m["source_paths"].split(":", 1)[1])
            check_paths(w, ["PROPOSED: " + p.strip() for p in parts if p.strip()], None)
    cycles({m["module_id"]: split(m["dependencies"]) for m in modules}, "module_inventory")

    # inputs
    for i in inputs:
        check_refs(f"input_requirements {i['input_id']} consuming_module_ids",
                   [v for v in split(i["consuming_module_ids"]) if not v.startswith("none")], mod_ids)

    # metrics
    for r in metrics:
        w = f"metric_catalogue {r['metric_id']}"
        if r["module_id"]:
            check_refs(w + " module_id", [r["module_id"]], mod_ids)
        check_refs(w + " required_input_ids", split(r["required_input_ids"]), in_ids)
        check_refs(w + " superseded_by", split(r["superseded_by"]), metric_ids)
        if r["status"] == "implemented" and (not r["module_id"] or r["output_location"] == "not implemented"):
            err(f"{w}: implemented without module or output location")
        if r["status"] in ("proposed", "superseded") and (r["module_id"] or r["output_location"] != "not implemented"):
            err(f"{w}: proposed metric presented with an implementation")
        if r["status"] == "implemented" and r["module_id"].startswith("plan."):
            err(f"{w}: implemented metric points at a planned module")

    # datasets: public fixtures (in Git) and generic dataset classes only
    for dsr in datasets:
        w = f"dataset_inventory {dsr['dataset_id']}"
        if dsr["kind"] not in ("public_fixture", "dataset_class"):
            err(f"{w}: kind must be public_fixture or dataset_class")
        if dsr["kind"] == "public_fixture" and not repo_path_exists(dsr["location"]):
            err(f"{w}: fixture location not found: {dsr['location']}")

    # backlog
    for t in backlog["tasks"]:
        w = f"backlog {t['id']}"
        check_refs(w + " depends_on", t["depends_on"], set(tasks))
        check_refs(w + " decisions", t["decisions"], dec_ids)
        check_refs(w + " blocking_missing_inputs", t["blocking_missing_inputs"], mi_ids)
        check_refs(w + " input_ids", t["input_ids"], in_ids)
        check_refs(w + " validation_dataset_ids", t["validation_dataset_ids"], ds_ids)
        check_refs(w + " module_ids", t["module_ids"], mod_ids)
        check_paths(w + " code_references", t["code_references"], a.eam_root)
        check_paths(w + " proposed_locations", t["proposed_locations"], a.eam_root)
        for p in t["proposed_locations"]:
            if not p.startswith("PROPOSED:"):
                err(f"{w}: proposed location not labelled PROPOSED: {p}")
        for d in t["doc_references"]:
            if not (REPO / d).exists():
                err(f"{w}: doc not found: {d}")
        if t["status"] == "ready" and any(tasks.get(dep, {}).get("status") != "done" for dep in t["depends_on"]) and t["depends_on"]:
            pass  # ready = can start design/implementation; dependency order is shown in the roadmap
    cycles({t["id"]: t["depends_on"] for t in backlog["tasks"]}, "development_backlog")
    check_refs("backlog recommended_first_tasks", [r["id"] for r in backlog.get("recommended_first_tasks", [])], set(tasks))
    for m in backlog["missing_inputs"]:
        for ref in re.findall(r"task\.[a-z0-9_.]+[a-z0-9_]", m["affects"]):
            check_refs(f"missing_input {m['id']} affects", [ref], set(tasks))
    for d in backlog["decisions"]:
        for ref in re.findall(r"task\.[a-z0-9_.]+[a-z0-9_]", d["blocks"]):
            check_refs(f"decision {d['id']} blocks", [ref], set(tasks))

    roadmap = DOCS / "DEVELOPMENT_ROADMAP.md"
    if roadmap.exists():
        text = roadmap.read_text()
        for tid in tasks:
            if f"#### `{tid}`" not in text:
                err(f"DEVELOPMENT_ROADMAP.md: no section for {tid}")
        try:
            current, fresh = runpy.run_path(str(HERE / "render_roadmap.py"))["expected"]()
            if current != fresh:
                err("DEVELOPMENT_ROADMAP.md: generated part differs from development_backlog.json (run render_roadmap.py)")
        except ValueError as exc:
            err(str(exc))

    # ids quoted in the documentation
    agents = REPO / "AGENTS.md"
    for md in sorted(DOCS.rglob("*.md")) + ([agents] if agents.exists() else []):
        text = md.read_text()
        for ref in re.findall(r"`((?:task|dec|mod|plan|ext|ds|in)\.[A-Za-z0-9_.*-]*[A-Za-z0-9_*])`", text):
            if ref not in all_ids and not any(re.fullmatch(p, ref) for p in WILD + (r"[a-z0-9]+\.\*",)):
                err(f"{md.relative_to(REPO)}: unknown id `{ref}`")
        for ref in re.findall(r"\b(MI\d\d)\b", text):
            if ref not in mi_ids:
                err(f"{md.relative_to(REPO)}: unknown missing-input id {ref}")
        for link in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", text):
            if "://" in link or link.startswith("mailto:"):
                continue
            if not (md.parent / link).exists():
                err(f"{md.relative_to(REPO)}: broken link {link}")

    public_safety(agents)

    counts = dict(modules=len(modules), inputs=len(inputs), metrics=len(metrics), datasets=len(datasets),
                  tasks=len(tasks), decisions=len(dec_ids), missing_inputs=len(mi_ids))
    for e in errors:
        print("ERROR", e)
    print("catalogues:", ", ".join(f"{k} {v}" for k, v in counts.items()), "|", "OK" if not errors else f"{len(errors)} errors")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
