"""Regenerate the generated part of docs/annotation_qc/DEVELOPMENT_ROADMAP.md (standard library only).

    python3 docs/annotation_qc/catalogues/render_roadmap.py           # rewrite the generated part
    python3 docs/annotation_qc/catalogues/render_roadmap.py --check   # exit 1 if it is out of date

development_backlog.json is authoritative. Everything in the roadmap below MARKER is produced from it:
recommended first tasks, decisions, missing inputs and one section per task. The text above MARKER is
written by hand. validate_catalogues.py runs the same comparison, so the test suite fails when the two
disagree.
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROADMAP = HERE.parent / "DEVELOPMENT_ROADMAP.md"
BACKLOG = HERE / "development_backlog.json"
MARKER = "<!-- GENERATED BELOW by catalogues/render_roadmap.py from development_backlog.json; do not edit by hand -->"
WORKSTREAMS = ["data", "reporting", "protein", "transcriptomic", "utr", "intrinsic", "repeats", "production"]


def cell(x):
    return str(x).replace("|", "\\|").replace("\n", " ")


def code(ids):
    return ", ".join(f"`{i}`" for i in ids) if ids else "—"


def render(b):
    tasks = {t["id"]: t for t in b["tasks"]}
    p = [MARKER, "\n\n## 4. Recommended first tasks\n\n",
         "These can start now and unblock most other work. The list is `recommended_first_tasks` in the backlog.\n\n",
         "| | task | status | why |\n|---|---|---|---|\n"]
    for n, r in enumerate(b["recommended_first_tasks"], 1):
        t = tasks[r["id"]]
        p.append(f"| {n} | `{r['id']}` — {cell(t['title'])} | {t['status']} | {cell(r['why'])} |\n")
    p.append("\n## 5. Decisions needed\n\n| id | question | blocks |\n|---|---|---|\n")
    for d in b["decisions"]:
        p.append(f"| `{d['id']}` | {cell(d['question'])} (owner: {cell(d['owner'])}; {cell(d['status'])}) | {cell(d['blocks'])} |\n")
    p.append("\n## 6. Missing inputs\n\n| id | item | status | affects |\n|---|---|---|---|\n")
    for m in b["missing_inputs"]:
        p.append(f"| {m['id']} | {cell(m['item'])} | {cell(m['status'])} | {cell(m['affects'])} |\n")
    p.append("\n## 7. Tasks\n")
    for ws in WORKSTREAMS + sorted({t["workstream"] for t in b["tasks"]} - set(WORKSTREAMS)):
        group = [t for t in b["tasks"] if t["workstream"] == ws]
        if not group:
            continue
        p.append(f"\n### Workstream: {ws}\n")
        for t in group:
            flag = " — *shared interface*" if t["shared_interface"] else ""
            p.append(f"\n#### `{t['id']}` — {t['title']}{flag}\n\n**Objective.** {t['objective']}\n\n")
            p.append(f"**Priority / status.** {t['priority']} · {t['status']}")
            if t["parallel_note"]:
                p.append(f" · {t['parallel_note']}")
            p.append("\n\n")
            rows = [
                ("depends on", code(t["depends_on"])),
                ("decisions", code(t["decisions"])),
                ("scientific questions", "; ".join(t["scientific_questions"]) or "—"),
                ("inputs", code(t["input_ids"])),
                ("development data", code(t["validation_dataset_ids"])),
                ("data notes", t["data_notes"] or "—"),
                ("missing inputs", ", ".join(t["blocking_missing_inputs"]) or "—"),
                ("code to reuse", ", ".join(f"`{c}`" for c in t["code_references"]) or "—"),
                ("modules", code(t["module_ids"])),
                ("proposed location", "; ".join(t["proposed_locations"]) or "—"),
                ("outputs", "; ".join(t["outputs"]) or "—"),
                ("tests", "; ".join(t["tests"]) or "—"),
                ("acceptance", "; ".join(t["acceptance_criteria"]) or "—"),
                ("out of scope", "; ".join(t["exclusions"]) or "—"),
            ]
            p.append("| | |\n|---|---|\n" + "".join(f"| {k} | {cell(v)} |\n" for k, v in rows))
    return "".join(p)


def expected():
    """Return (current roadmap text, roadmap text with a freshly generated part)."""
    text = ROADMAP.read_text()
    if MARKER not in text:
        raise ValueError(f"{ROADMAP.name}: marker line not found")
    head = text.split(MARKER, 1)[0]
    return text, head + render(json.loads(BACKLOG.read_text()))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    current, fresh = expected()
    if "--check" in argv:
        if current != fresh:
            print(f"{ROADMAP.name} is out of date: run render_roadmap.py")
            return 1
        print(f"{ROADMAP.name} matches development_backlog.json")
        return 0
    ROADMAP.write_text(fresh)
    print(f"wrote {ROADMAP}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
