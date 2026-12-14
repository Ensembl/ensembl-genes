"""
Register the M2.1c scheme-3 builds whose identity changed: the bundle writer (its identity covers the
junction-support code and specification) and STAR junction support ev_junction_support (definition 2026-12.j2).
The six M1 modules, evidence_registration and the STAR reader ev_star_sj are unchanged and already verified:
this script checks that and stops otherwise.

Same process as m2_1b/scripts/register_m2_1b_builds.py. Evidence is read from the M2.1c result files:
  - regression/closure_comparison.tsv: every pair IDENTICAL against the M1 closure bundles;
  - regression/m2_1b_vs_m2_1c.tsv: every output outside evidence/junction_support/ byte-identical to the
    M2.1b bundle of the same inputs (STAR reader and registration outputs unchanged);
  - regression/repeat.tsv: the repeated Z. tritici run byte-identical;
  - regression/cross_annotation.tsv: assembly-level evidence files byte-identical across annotations;
  - summaries/j1_vs_j2_headline.tsv: j2 primary support equals the j1 assessing-source count in every row;
  - every M2.1c bundle records the fingerprint being registered.
registry.entry_from_identity checks each file hash against the git objects of COMMIT.
Prints the entries; with --write appends them to the registry.

usage: register_m2_1c_builds.py REPO COMMIT M2_1C_DIR TESTS_SUMMARY [--write]
"""

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

repo, commit, root = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
tests_summary = sys.argv[4]
write = "--write" in sys.argv
sys.path.insert(0, str(repo / "src" / "python"))

from ensembl.genes.annotation_qc.assessment import components  # noqa: E402
from ensembl.genes.annotation_qc.assessment.evidence.support import junctions  # noqa: E402
from ensembl.genes.annotation_qc.benchmark import registry  # noqa: E402

reg_now = registry.Registry.load()
for name in list(components.MODULES) + ["evidence_registration", "ev_star_sj"]:
    st = registry.identify({"implementation": components.component(name)}, reg_now)
    if st.get("status") != "verified":
        raise SystemExit(f"{name} is {st.get('status')}: expected unchanged and verified")

bundles = sorted(p.parent for p in root.glob("*/*/*/manifest.json"))
manifests = {p: json.loads((p / "manifest.json").read_text()) for p in bundles}
evidence_bundles = [p for p, m in manifests.items() if m["evidence"]["supplied"]]


def table(rel):
    return pd.read_csv(root / rel, sep="\t", dtype=str, keep_default_na=False)


closure = table("regression/closure_comparison.tsv")
if not (closure["verdict"] == "IDENTICAL").all():
    raise SystemExit("closure regression not identical: not registering")
prev = table("regression/m2_1b_vs_m2_1c.tsv")
outside = prev[prev["junction_support"] == "False"]
if not (outside["identical"] == "True").all():
    raise SystemExit("outputs outside junction_support differ from M2.1b: not registering")
repeat = table("regression/repeat.tsv")
if not (repeat["identical"] == "True").all():
    raise SystemExit("repeat run differs: not registering")
cross = table("regression/cross_annotation.tsv")
if not (cross["identical"] == "True").all():
    raise SystemExit("assembly-level evidence differs across annotations of one FASTA: not registering")
head = table("summaries/j1_vs_j2_headline.tsv")
if not (head["primary_equals_j1_assessing"] == "True").all():
    raise SystemExit("j2 primary support differs from the j1 assessing-source count: check before registering")

COMMON = [
    {"type": "tests", "detail": tests_summary},
    {"type": "regression", "detail": f"{len(closure)} M2.1c bundles compared with the M1 closure bundles "
     "(without evidence: D0 x4, zt_reference, zt_ensembl_anno_vs_reference, cat_reference; with STAR evidence: "
     "D0 x3, zt_reference (and repeat), zt_ensembl_anno_vs_reference, cat_reference, cat_internal_vs_reference): "
     "every checksummed M1 output byte-identical, six module records and fingerprints equal, verified 41898d3 "
     "(milestone2_20261208/m2_1c/regression/closure_comparison.tsv)"},
    {"type": "regression", "detail": f"{len(outside)} checksummed outputs outside evidence/junction_support/ of 7 "
     "with-evidence bundles byte-identical to the M2.1b bundles of the same inputs (STAR reader, registration, "
     "relations); j2 primary pooled support equal to the j1 supported_by_assessing_source count in every headline "
     "row (m2_1c/regression/m2_1b_vs_m2_1c.tsv, m2_1c/summaries/j1_vs_j2_headline.tsv)"},
    {"type": "reproducibility", "detail": f"Z. tritici reference with the STAR manifest assessed twice: {len(repeat)} files "
     "(manifest.json and every checksummed output) byte-identical (m2_1c/regression/repeat.tsv)"},
    {"type": "reuse", "detail": "assembly-level evidence files byte-identical across annotations of one FASTA "
     "(m2_1c/regression/cross_annotation.tsv)"},
]
NOTES = {
    "bundle": "bundle writer (schema 1.1; junction support j2 outputs; M1 outputs unchanged).",
    "ev_junction_support": "STAR junction support 2026-12.j2 (policy star_junction_support/1): primary pooled support "
                           "from a source that can assess the feature, verified-source support informative; observed "
                           "junctions by coordinate match; STAR output filters as alternatives; M2.1c decisions recorded.",
}
entries = []
for name in ("bundle", "ev_junction_support"):
    ident = components.component(name)
    used = []
    for path, m in manifests.items():
        if name == "bundle":
            record = m["bundle_writer"]
        elif path not in evidence_bundles:
            continue
        else:
            record = m["evidence"].get("junction_support", {}).get("implementation")
            if record is None:
                continue
        if record["fingerprint"] != ident["fingerprint"]:
            raise SystemExit(f"{path.name}: {name} fingerprint {record['fingerprint'][:16]} != {ident['fingerprint'][:16]}")
        used.append(path)
    evidence = COMMON + [{
        "type": "real_data",
        "detail": "M2.1c bundles recording this fingerprint: " + ", ".join(str(p.relative_to(root)) for p in used),
        "manifests_sha256": {str(p.relative_to(root)): hashlib.sha256((p / "manifest.json").read_bytes()).hexdigest()
                             for p in used},
    }]
    entries.append(registry.entry_from_identity(
        ident, repo, commit, build_id=f"{commit[:7]}-py3.13-{name}",
        definition_version="2026-12.2" if name == "bundle" else junctions.spec()["definition_version"],
        evidence=evidence, notes="Unified annotation QC M2.1c: " + NOTES[name],
    ))

path = repo / "src/python/ensembl/genes/annotation_qc/benchmark/implementation_registry.json"
data = json.loads(path.read_text())
known = {(b["scheme"], b["fingerprint"]) for b in data["builds"]}
new = [e for e in entries if (e["scheme"], e["fingerprint"]) not in known]
print(json.dumps([{k: e[k] for k in ("build_id", "component", "fingerprint")} for e in new], indent=1))
if write and new:
    data["builds"].extend(new)
    reg = registry.Registry()
    for b in data["builds"]:
        reg.add(b, "check")
    path.write_text(json.dumps(data, indent=1, sort_keys=True) + "\n")
    print(f"appended {len(new)} builds to {path}")
