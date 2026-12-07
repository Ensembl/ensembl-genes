"""
G07 reference agreement: the validated pairwise comparator, invoked unchanged.

The comparator (runners/pairwise_compare.py, output contract 1.0, definitions
2026-10.1) runs in a subprocess on this checkout's code with the assessed
annotation as query and the supplied reference. Its complete output bundle is
written to comparisons/pairwise/ and kept as is; its metrics.tsv is read through
benchmark/contract_reader.py and copied verbatim into the assessment metrics
with metric ids prefixed 'cmp.' (scope_id -> scope, side -> stratum
'side=<side>'). Nothing is recomputed or redefined here.

Parameters are passed through as written (--comparator-arg, repeatable) and
recorded with the comparator's own manifest (population, selection, scopes,
implementation identity). Without a reference every comparator metric is
reported as not_available with reason missing_input:reference.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.benchmark import contract_reader
from ensembl.genes.annotation_qc.metrics.pairwise import contract as comparator_contract

MODULE = "reference"
SUBDIR = Path("comparisons") / "pairwise"
RUNNER = "ensembl.genes.annotation_qc.runners.pairwise_compare"
MISSING = "missing_input:reference"


def _source_root() -> str:
    """src/python of this checkout, so the subprocess runs the same code."""
    return str(Path(__file__).resolve().parents[4])


def command(
    query: str,
    reference: str,
    outdir: Path,
    genome: str | None,
    seqname_map: str | None,
    scopes: dict[str, list[str]],
    extra: list[str],
) -> list[str]:
    argv = [sys.executable, "-m", RUNNER, "--query", query, "--reference", reference, "--outdir", str(outdir)]
    if genome:
        argv += ["--genome", genome]
    if seqname_map:
        argv += ["--seqname-map", seqname_map]
    for scope_id, seqs in scopes.items():
        argv += ["--analysis-scope", f"{scope_id}={','.join(seqs)}"]
    return argv + list(extra)


def not_available(
    reason: str = MISSING, status: str = contract.NOT_AVAILABLE, scopes=("all",)
) -> contract.ModuleResult:
    """Every comparator metric, in every scope, with ``status`` and ``reason`` (no value)."""
    result = contract.ModuleResult(MODULE, status=status, reason=reason)
    for scope in scopes:
        for mid, definition in sorted(comparator_contract.metric_definitions().items()):
            result.unavailable(f"cmp.{mid}", status, reason, definition["unit"] or "", scope=scope)
    return result


def run(
    query: str,
    reference: str,
    bundle: Path,
    genome: str | None = None,
    seqname_map: str | None = None,
    scopes: dict[str, list[str]] | None = None,
    extra: list[str] | None = None,
) -> contract.ModuleResult:
    outdir = bundle / SUBDIR
    outdir.parent.mkdir(parents=True, exist_ok=True)
    argv = command(query, reference, outdir, genome, seqname_map, scopes or {}, extra or [])
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([_source_root()] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    proc = subprocess.run(argv, capture_output=True, text=True, env=env, check=False)
    (bundle / SUBDIR.parent / "pairwise.log").write_text(proc.stdout + proc.stderr)
    shown = [a if not os.path.isabs(a) else os.path.basename(a) for a in argv[1:]]
    if proc.returncode != 0:
        tail = (proc.stderr.strip().splitlines() or ["no message"])[-1][:300]
        result = not_available(f"comparator_failed:{tail}", contract.FAILED, ["all", *(scopes or {})])
        result.summary = {"command": shown, "returncode": proc.returncode}
        return result

    result = contract.ModuleResult(MODULE)
    for row in contract_reader.metrics(outdir):
        stratum = f"side={row['side']}" if row["side"] else "all"
        result.metrics.append(
            {
                "module": MODULE,
                "metric_id": f"cmp.{row['metric_id']}",
                "scope": row["scope_id"],
                "stratum": stratum,
                "statistic": "fraction" if row["denominator"] is not None else "value",
                "value": row["value"],
                "numerator": row["numerator"],
                "denominator": row["denominator"],
                "unit": row["unit"],
                "status": row["status"],
                "reason": row["reason"] or "",
            }
        )
    manifest = contract_reader.manifest(outdir)
    keep = (
        "contract", "definition_version", "parameters", "selection", "reference_selection",
        "query_selection", "analysis_scopes", "implementation", "code_version", "inputs",
    )
    result.summary = {
        "command": shown,
        "bundle": str(SUBDIR),
        "comparator_manifest": {k: manifest[k] for k in keep if k in manifest},
        "comparator_manifest_keys": sorted(manifest),
    }
    return result
