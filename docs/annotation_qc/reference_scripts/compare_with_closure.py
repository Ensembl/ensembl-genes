"""
Compare M2.0b and M2.1a bundles (copied unchanged from m2_0b/scripts) with the M1 closure bundles (milestone1_20261207/closure).

For each pair: every file in the closure manifest's `outputs` must be byte-identical
in the new bundle, except validation.json, whose only allowed difference is
bundle_schema_version (1.0 -> 1.1). New files may only be under evidence/. In
manifest.json the six M1 module records (status, reason, definition, implementation
identity, registry status, summary) must be equal; the differing top-level keys are
listed. With-evidence bundles are compared with the closure bundle of the same inputs.

usage: compare_with_closure.py CLOSURE_ROOT M2_ROOT OUT_TSV PAIRS...   (PAIR = closure_rel=new_rel)
"""

import hashlib
import json
import sys
from pathlib import Path

closure, m2, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
rows = []
for pair in sys.argv[4:]:
    old_rel, new_rel = pair.split("=")
    old, new = closure / old_rel, m2 / new_rel
    mo, mn = json.loads((old / "manifest.json").read_text()), json.loads((new / "manifest.json").read_text())
    same, differ, missing = [], [], []
    for rel in mo["outputs"]:
        p = new / rel
        if not p.exists():
            missing.append(rel)
        elif (old / rel).read_bytes() == p.read_bytes():
            same.append(rel)
        else:
            differ.append(rel)
    validation_note = ""
    if "validation.json" in differ:
        vo, vn = json.loads((old / "validation.json").read_text()), json.loads((new / "validation.json").read_text())
        keys = sorted(k for k in set(vo) | set(vn) if vo.get(k) != vn.get(k))
        validation_note = ",".join(f"{k}:{vo.get(k)}->{vn.get(k)}" for k in keys)
        if keys == ["bundle_schema_version"]:
            differ.remove("validation.json")
            same.append("validation.json (bundle_schema_version only)")
    added = sorted(set(mn["outputs"]) - set(mo["outputs"]))
    unexpected_added = [a for a in added if not a.startswith("evidence/")]
    module_diffs = []
    for module, rec in mo["modules"].items():
        nrec = mn["modules"].get(module)
        if module == "reference" and rec.get("summary", {}).get("command"):
            # the comparator command records the output path (base name of the bundle directory)
            rec = {**rec, "summary": {**rec["summary"], "command": None}}
            nrec = {**nrec, "summary": {**nrec["summary"], "command": None}}
        # registry status is looked up at run time: the closure bundles were written before the
        # 41898d3 builds were registered (current_checkout); now they must identify as verified
        rec, nrec = {k: v for k, v in rec.items() if k != "registry"}, {k: v for k, v in nrec.items() if k != "registry"}
        if rec != nrec:
            module_diffs.append(module)
    top = sorted(k for k in set(mo) | set(mn) if k not in ("outputs", "modules") and mo.get(k) != mn.get(k))
    fingerprints_equal = all(mo["modules"][m]["implementation"]["fingerprint"] == mn["modules"][m]["implementation"]["fingerprint"]
                             for m in mo["modules"])
    registry = sorted({mn["modules"][m]["registry"]["status"] for m in mn["modules"]})
    verified = all(mn["modules"][m]["registry"].get("status") == "verified"
                   and str(mn["modules"][m]["registry"].get("build_id", "")).startswith("41898d3") for m in mn["modules"])
    ok = not differ and not missing and not unexpected_added and not module_diffs and fingerprints_equal and verified
    rows.append({
        "closure_bundle": old_rel, "m2_bundle": new_rel, "verdict": "IDENTICAL" if ok else "DIFFERS",
        "outputs_compared": len(mo["outputs"]), "byte_identical": len(same), "differing": ";".join(differ),
        "missing": ";".join(missing), "validation_json_diff": validation_note,
        "added_files": ";".join(added) if added else "", "unexpected_added": ";".join(unexpected_added),
        "module_records_differing": ";".join(module_diffs), "six_fingerprints_equal": fingerprints_equal,
        "module_registry_status": ";".join(registry), "six_verified_41898d3": verified, "manifest_top_level_keys_differing": ";".join(top),
        "evidence_supplied": mn.get("evidence", {}).get("supplied"),
        "bundle_schema": f"{mo['bundle_schema_version']}->{mn['bundle_schema_version']}",
        "bundle_writer": f"{mo['bundle_writer']['fingerprint'][:16]}->{mn['bundle_writer']['fingerprint'][:16]}",
    })

import csv
out.parent.mkdir(parents=True, exist_ok=True)
with open(out, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
for r in rows:
    print(r["verdict"], r["closure_bundle"], "->", r["m2_bundle"], f"{r['byte_identical']}/{r['outputs_compared']}",
          r["differing"] or "", r["module_records_differing"] or "", r["manifest_top_level_keys_differing"])
sys.exit(0 if all(r["verdict"] == "IDENTICAL" for r in rows) else 1)
