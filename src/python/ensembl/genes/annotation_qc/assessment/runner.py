"""
Run the standalone structural assessment and write the result bundle.

Inputs: a genome FASTA and one annotation (GFF3/GTF/Tiberius, plain or gzip);
optionally a reference annotation for the comparator (G07). Nothing else is
required: no database, network or orchestration.

One pass over the FASTA feeds G01 (composition counts), G04 (CDS sequences)
and G06 (gap sequences). Metrics are then computed for the whole input (scope
"all") and for each named analysis scope (a set of sequences) from the same
observations. A module that raises is reported as failed (its metrics carry
status failed and the error), without stopping the other modules.

Bundle layout (schema in docs/annotation_qc/assessment_bundle.md):

    manifest.json            deterministic: inputs (name, size, sha256),
                             parameters, module identities, output checksums
    run_info.json            volatile: times, peak memory, host, paths, argv
    metrics.tsv              every metric row of every module and scope
    metric_definitions.json  the definitions used (versioned spec, conventions)
    validation.json          compatibility, conventions, limitations, counts
    distributions/<module>.tsv
    diagnostics/<module>.tsv.gz
    features/<module>.<table>.tsv.gz
    comparisons/pairwise/    the comparator bundle (with --reference)
    evidence/                only with --evidence: registered evidence sources
                             (sources, checks, relations, evidence set, definitions)
                             and, for formats with a reader, the normalised
                             observations, invalid records, per-sequence
                             compatibility and source profiles; with STAR sources,
                             junction_support/ (support of annotated introns and CDS
                             gaps: per source, pooled, transcript chains, sensitivity)
    report.html              optional, written by the report command

Bundle schema 1.1 (BUNDLE_SCHEMA_VERSION below) adds evidence/ and
manifest.evidence to 1.0; every 1.0 file and column is unchanged.
contract.BUNDLE_SCHEMA_VERSION ("1.0") stays the version of the core 1.0 files:
contract.py belongs to every analytical closure and is deliberately untouched.
Without --evidence no evidence file is written and no evidence row is added.
Evidence never adds a metric row and never changes an M1 value: sources are
registered before the FASTA pass and read after the metrics, each in isolation
(a failing reader marks its source read_failed; the assessment continues). The
junction support assessment (evidence/support/junctions.py) runs after reading
on the M1 gaps and composition tables; its results stay in evidence/ and a
failure is recorded without affecting anything else.
"""

from __future__ import annotations

import hashlib
import json
import platform
import resource
import socket
import sys
import time
import traceback
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from ensembl.genes.annotation_qc import identity
from ensembl.genes.annotation_qc.assessment import (
    assembly,
    components,
    composition,
    contract,
    definitions,
    genome,
    reference,
    validity,
)
from ensembl.genes.annotation_qc.assessment.evidence import compatibility as evidence_compatibility
from ensembl.genes.annotation_qc.assessment.evidence import manifest as evidence_manifest
from ensembl.genes.annotation_qc.assessment.evidence import reading as evidence_reading
from ensembl.genes.annotation_qc.assessment.evidence import registration as evidence_registration
from ensembl.genes.annotation_qc.assessment.evidence.support import junctions as evidence_junctions
from ensembl.genes.annotation_qc.assessment.cds_integrity import DEFAULT_STOP_THRESHOLD, CdsIntegrity
from ensembl.genes.annotation_qc.assessment.gaps import DEFAULT_SHORT_GAP_THRESHOLDS, EXCISED_MAX, Gaps
from ensembl.genes.annotation_qc.assessment.model import load_annotation
from ensembl.genes.annotation_qc.benchmark import registry
from ensembl.genes.annotation_qc.metrics.pairwise import contract as comparator_contract
from ensembl.genes.annotation_qc.metrics.pairwise.stop_codons import parse_genetic_code_policy

BUNDLE_SCHEMA_VERSION = "1.1"
VOLATILE = (
    "manifest.json",
    "run_info.json",
    "report.html",
    "comparisons/pairwise.log",
    "comparisons/pairwise/comparison_manifest.json",
)
FILE_SCHEMAS = {
    "metrics.tsv": "metrics/1.0",
    "distributions": "distributions/1.0",
    "diagnostics": "diagnostics/1.0",
    "features": "features/1.0",
    "metric_definitions.json": "metric_definitions/1.0",
    "validation.json": "validation/1.0",
}


@dataclass
class Options:
    genome: str
    annotation: str
    outdir: str
    reference: str | None = None
    annotation_format: str = "auto"
    seqname_map: str | None = None
    genetic_code: int = 1
    genetic_code_overrides: list[str] = field(default_factory=list)
    stop_codon_convention: str | None = None
    stop_convention_threshold: float = DEFAULT_STOP_THRESHOLD
    short_gap_thresholds: tuple[int, ...] = DEFAULT_SHORT_GAP_THRESHOLDS
    contig_break_min_n: int = 10
    analysis_scopes: dict[str, list[str]] = field(default_factory=dict)
    comparator_args: list[str] = field(default_factory=list)
    evidence_manifests: list[str] = field(default_factory=list)
    junction_policy: dict = field(default_factory=dict)  # overrides of the junction support policy (None = default)


def _sha256(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def _input(path: str | None) -> dict | None:
    if not path:
        return None
    p = Path(path)
    return {"name": p.name, "bytes": p.stat().st_size, "sha256": _sha256(path)}


def read_seqname_map(path: str | None) -> dict[str, str]:
    """Two-column TSV/CSV: annotation seqname -> genome seqname ('#' comments allowed)."""
    if not path:
        return {}
    mapping = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.replace(",", "\t").split("\t")
        if len(parts) < 2:
            raise ValueError(f"{path}: expected two columns, got '{line}'")
        mapping[parts[0].strip()] = parts[1].strip()
    return mapping


def parse_scopes(items: list[str] | None) -> dict[str, list[str]]:
    scopes: dict[str, list[str]] = {}
    for item in items or []:
        name, sep, seqs = item.partition("=")
        if not sep or not name.strip() or name.strip() == "all":
            raise ValueError(f"Expected ID=SEQ[,SEQ...] with ID other than 'all', got '{item}'")
        scopes[name.strip()] = [s.strip() for s in seqs.split(",") if s.strip()]
    return scopes


def _failed(module: str, error: BaseException) -> contract.ModuleResult:
    reason = f"module_failed:{type(error).__name__}: {error}"[:300]
    result = contract.ModuleResult(module, status=contract.FAILED, reason=reason)
    for metric in definitions.metrics_for({module}):
        result.unavailable(metric["metric_id"], contract.FAILED, reason, metric["unit"])
    return result


def _guard(module: str, errors: dict, fn, *args):
    try:
        return fn(*args)
    except Exception as error:  # noqa: BLE001 - a failing module must not stop the others
        errors[module] = traceback.format_exc()
        return _failed(module, error)


def _peak_rss() -> dict:
    scale = 1 if sys.platform == "darwin" else 1024
    return {
        "self_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * scale,
        "children_bytes": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * scale,
    }


def _json(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1, sort_keys=True, default=_jsonable, ensure_ascii=False) + "\n")


def _jsonable(value):
    if hasattr(value, "item"):
        return value.item()
    if isinstance(value, (set, frozenset)):
        return sorted(value)
    if isinstance(value, Path):
        return str(value)
    raise TypeError(f"not JSON serialisable: {type(value).__name__}")


def _complete(results: dict[str, contract.ModuleResult]) -> None:
    """Every specified metric gets a row: not_implemented when a module emitted none."""
    for module, result in results.items():
        if module == "reference":
            continue
        emitted = {m["metric_id"] for m in result.metrics}
        for metric in definitions.metrics_for({module}):
            if metric["metric_id"] not in emitted:
                result.unavailable(metric["metric_id"], contract.NOT_IMPLEMENTED, "no_rows_emitted", metric["unit"])


def _scope_results(model, stats, cds, gp, lengths, options, policy, errors, seqs=None):
    """All annotation/sequence modules for one scope (seqs None = everything)."""
    if seqs is not None:
        model = model.subset(seqs)
        stats = [s for s in stats if s.name in seqs]
    cds_table = cds.finish()
    gap_table = gp.observations()
    if seqs is not None:
        cds_table = cds_table[cds_table["seqid"].isin(seqs)] if len(cds_table) else cds_table
        gap_table = gap_table[gap_table["seqid"].isin(seqs)]
    out = {
        "assembly": _guard("assembly", errors, assembly.assess, stats, options.contig_break_min_n),
        "composition": _guard("composition", errors, composition.assess, model),
    }
    cds_out = _guard("cds_integrity", errors, cds.assess, cds_table)
    if isinstance(cds_out, tuple):
        out["cds_integrity"], convention = cds_out
    else:
        out["cds_integrity"], convention = cds_out, None
    out["validity"] = _guard(
        "validity", errors, validity.assess, model, lengths, convention, cds.genetic_code_convention()
    )
    out["gaps"] = _guard("gaps", errors, gp.assess, gap_table, model)
    return out


def _rows(results_by_scope: dict, reference_result: contract.ModuleResult) -> tuple[pd.DataFrame, dict]:
    metrics, distributions = [], {}
    definition = definitions.definition_version()
    for module in components.MODULES:
        label = components.short(module)
        if module == "reference":
            for row in reference_result.metrics:
                metrics.append({**row, "definition_version": comparator_contract.DEFINITION_VERSION,
                                "implementation": label})
            continue
        for scope, results in results_by_scope.items():
            result = results[module]
            for row in result.metrics:
                metrics.append({**row, "scope": scope, "definition_version": definition, "implementation": label})
            for row in result.distributions:
                distributions.setdefault(module, []).append({**row, "scope": scope})
    return pd.DataFrame(metrics, columns=contract.METRIC_COLUMNS), distributions


def _outputs(outdir: Path) -> dict:
    out = {}
    for path in sorted(p for p in outdir.rglob("*") if p.is_file()):
        rel = path.relative_to(outdir).as_posix()
        if rel in VOLATILE:
            continue
        out[rel] = {"sha256": _sha256(str(path)), "bytes": path.stat().st_size}
    return out


def run(options: Options, argv: list[str] | None = None) -> Path:
    started = datetime.now(timezone.utc)
    t0 = time.monotonic()
    outdir = Path(options.outdir)
    if outdir.exists() and any(outdir.iterdir()):
        raise FileExistsError(f"{outdir} exists and is not empty; results are never overwritten")
    # an invalid evidence manifest stops the run before anything is written or computed
    evidence_set = evidence_manifest.load(options.evidence_manifests) if options.evidence_manifests else None
    junction_policy = evidence_junctions.resolve_policy(options.junction_policy) if evidence_set is not None else None
    outdir.mkdir(parents=True, exist_ok=True)

    timings: dict[str, float] = {}
    genome_input = annotation_input = registration = None
    if evidence_set is not None:
        t = time.monotonic()
        genome_input, annotation_input = _input(options.genome), _input(options.annotation)
        registration = evidence_registration.register(evidence_set, genome=genome_input)
        timings["evidence_registration"] = time.monotonic() - t
    mapping = read_seqname_map(options.seqname_map)
    model = load_annotation(options.annotation, options.annotation_format, mapping or None)
    timings["load_annotation"] = time.monotonic() - t0
    policy = parse_genetic_code_policy(options.genetic_code, options.genetic_code_overrides)
    cds = CdsIntegrity(model, policy, options.stop_codon_convention, options.stop_convention_threshold)
    gp = Gaps(model, policy, tuple(options.short_gap_thresholds))
    sequence_md5: dict[str, str] | None = None
    visitors = [cds.visit, gp.visit]
    if registration is not None and evidence_reading.needs_md5(registration):
        sequence_md5 = {}  # only when a source declares sequence digests

        def _md5(sequence):
            sequence_md5[sequence.name] = evidence_compatibility.sequence_md5(sequence.data)

        visitors.append(_md5)
    t = time.monotonic()
    stats = genome.scan(options.genome, visitors, options.contig_break_min_n)
    timings["genome_scan"] = time.monotonic() - t
    lengths = {s.name: s.length for s in stats}

    errors: dict[str, str] = {}
    t = time.monotonic()
    results = {"all": _scope_results(model, stats, cds, gp, lengths, options, policy, errors)}
    scope_checks = {}
    annotation_seqs = model.sequences()
    for scope_id, seqs in options.analysis_scopes.items():
        wanted = set(seqs)
        scope_checks[scope_id] = {
            "sequences": sorted(wanted),
            "missing_from_fasta": sorted(wanted - set(lengths)),
            "missing_from_annotation": sorted(wanted - annotation_seqs),
        }
        results[scope_id] = _scope_results(model, stats, cds, gp, lengths, options, policy, errors, wanted)
    timings["metrics"] = time.monotonic() - t

    t = time.monotonic()
    if options.reference:
        ref_result = _guard(
            "reference", errors, reference.run, options.annotation, options.reference, outdir,
            options.genome, options.seqname_map, options.analysis_scopes, options.comparator_args,
        )
    else:
        ref_result = reference.not_available(scopes=["all", *options.analysis_scopes])
    timings["reference"] = time.monotonic() - t
    for scope_results in results.values():
        _complete(scope_results)

    reading = None
    if registration is not None:
        t = time.monotonic()
        assembly_ctx = evidence_compatibility.Assembly(genome_input["name"], genome_input["sha256"], lengths, sequence_md5)
        labels = {fmt: components.short(name) for fmt, name in components.READER_COMPONENTS.items()}
        try:
            reading = evidence_reading.read(registration, assembly_ctx, labels)
            errors.update({f"evidence_reader:{k}": v for k, v in reading.errors.items()})
        except Exception:  # noqa: BLE001 - evidence never stops the assessment
            errors["evidence_reading"] = traceback.format_exc()
            reading = None
        timings["evidence_reading"] = time.monotonic() - t

    junction = None
    junction_record = None
    if registration is not None:
        t = time.monotonic()
        annotation_ident = {"name": annotation_input["name"], "sha256": annotation_input["sha256"]}
        gaps_result, comp_result = results["all"]["gaps"], results["all"]["composition"]
        if not any(s.declared.format == "star_sj" for s in registration.sources):
            junction_record = evidence_junctions.not_performed("no star_sj source")
        elif reading is None:
            junction_record = evidence_junctions.not_performed("evidence reading failed")
        elif "gaps" in errors or "gaps" not in gaps_result.tables or "composition" in errors:
            junction_record = evidence_junctions.not_performed("gaps or composition module failed: no annotated features")
        else:
            try:
                scopes = {"all": None, **{k: set(v) for k, v in options.analysis_scopes.items()}}
                junction = evidence_junctions.assess(
                    registration, reading, evidence_registration.relations_table(registration, annotation_ident),
                    gaps_result.tables["gaps"], comp_result.tables["transcripts"], comp_result.tables["genes"],
                    annotation_ident["sha256"], scopes, junction_policy,
                )
                junction_record = junction.record
            except Exception as error:  # noqa: BLE001 - evidence never stops the assessment
                errors["evidence_junction_support"] = traceback.format_exc()
                junction_record = evidence_junctions.not_performed(f"failed: {type(error).__name__}: {error}"[:300])
        timings["evidence_junction_support"] = time.monotonic() - t

    # -- write ---------------------------------------------------------------
    t = time.monotonic()
    metrics, distributions = _rows(results, ref_result)
    contract.write_tsv(outdir / "metrics.tsv", metrics, contract.METRIC_COLUMNS)
    everything = {**results["all"], "reference": ref_result}
    for module in components.MODULES:
        if module in distributions:
            contract.write_tsv(
                outdir / "distributions" / f"{module}.tsv",
                pd.DataFrame(distributions[module], columns=contract.DISTRIBUTION_COLUMNS),
                contract.DISTRIBUTION_COLUMNS,
            )
        result = everything[module]
        contract.write_tsv(
            outdir / "diagnostics" / f"{module}.tsv.gz",
            pd.DataFrame(result.diagnostics, columns=contract.DIAGNOSTIC_COLUMNS),
            contract.DIAGNOSTIC_COLUMNS,
        )
        for name, table in sorted(result.tables.items()):
            contract.write_tsv(outdir / "features" / f"{module}.{name}.tsv.gz", table)

    spec = definitions.spec()
    _json(
        outdir / "metric_definitions.json",
        {
            "spec_id": spec["spec_id"],
            "spec_version": spec["spec_version"],
            "definition_version": spec["definition_version"],
            "derived_from": spec.get("derived_from"),
            "conventions": spec["conventions"],
            "bins": spec["bins"],
            "biotype_classes": definitions.biotype_classes(),
            "representative_policy": definitions.REPRESENTATIVE_POLICY,
            "metrics": spec["metrics"],
            "comparator": {
                "contract": comparator_contract.CONTRACT_VERSION,
                "definition_version": comparator_contract.DEFINITION_VERSION,
                "metric_definitions": comparator_contract.metric_definitions(),
            },
        },
    )
    val = everything["validity"].summary or {}
    cds_summary = everything["cds_integrity"].summary or {}
    _json(
        outdir / "validation.json",
        {
            "bundle_schema_version": BUNDLE_SCHEMA_VERSION,
            "annotation_format": model.format,
            "parse_diagnostics": model.parse_diagnostics,
            "seqname_map_applied": model.seqname_map_applied,
            "compatibility": {
                "annotation_sequences": len(annotation_seqs),
                "fasta_sequences": len(lengths),
                "annotation_sequences_missing_from_fasta": sorted(annotation_seqs - set(lengths)),
            },
            "conventions": val.get("conventions", []),
            "limitations": val.get("limitations", []),
            "issue_counts": val.get("issue_counts", {}),
            "severity_counts": val.get("severity_counts", {}),
            "stop_codon_convention": cds_summary.get("stop_codon_convention"),
            "genetic_code_policy": cds_summary.get("genetic_code_policy", policy.describe()),
            "cds_not_assessable": {
                k: cds_summary.get(k, {})
                for k in ("not_assessable_reasons", "start_not_assessable_reasons", "terminal_not_assessable_reasons")
            },
            "analysis_scopes": scope_checks,
        },
    )
    evidence_files: dict[str, str] = {}
    evidence_record: dict = {"supplied": False}
    if registration is not None:
        annotation_ident = {"name": annotation_input["name"], "sha256": annotation_input["sha256"]}
        evidence_files = evidence_registration.write(registration, outdir / "evidence", annotation_ident)
        if reading is not None:
            evidence_files.update(evidence_reading.write(reading, outdir / "evidence"))
        if junction is not None:
            evidence_files.update(evidence_junctions.write(junction, outdir / "evidence"))
        relations = evidence_registration.relations_table(registration, annotation_ident)
        evidence_record = evidence_registration.summary(registration, relations, evidence_reading.summary(registration, reading))
        evidence_record["assembly_identity"] = evidence_registration.assembly_identity(genome_input, lengths)
    timings["write"] = time.monotonic() - t

    reg = registry.Registry.load()
    if registration is not None:
        ident = components.component("evidence_registration")
        evidence_record["registration_implementation"] = {
            **{k: ident[k] for k in ("scheme", "component", "fingerprint")},
            "registry": {k: v for k, v in registry.identify({"implementation": ident}, reg).items()
                         if k in ("status", "build_id", "commit", "reason")},
        }
        readers = {}
        for fmt in sorted((reading.readers if reading is not None else {})):
            rident = components.component(components.READER_COMPONENTS[fmt])
            readers[fmt] = {
                **{k: rident[k] for k in ("scheme", "component", "fingerprint")},
                "registry": {k: v for k, v in registry.identify({"implementation": rident}, reg).items()
                             if k in ("status", "build_id", "commit", "reason")},
            }
        evidence_record["reader_implementations"] = readers
        if junction_record is not None:
            if junction_record.get("performed"):
                jident = components.component(components.SUPPORT_COMPONENTS["junction_support"])
                junction_record["implementation"] = {
                    **{k: jident[k] for k in ("scheme", "component", "fingerprint")},
                    "registry": {k: v for k, v in registry.identify({"implementation": jident}, reg).items()
                                 if k in ("status", "build_id", "commit", "reason")},
                }
            evidence_record["junction_support"] = junction_record
            if junction_record.get("performed"):
                evidence_record["biological_assessment"] = "star_junction_support"
                evidence_record["note"] = (
                    "Sources were registered (file identity), and sources with a content reader were read and checked "
                    "against the assembly. STAR junction observations were compared with the annotated introns and "
                    "CDS gaps (evidence/junction_support/, manifest.evidence.junction_support): agreement with "
                    "observations, not proof of correctness; no qualifying support is never evidence that a feature "
                    "is wrong. No other evidence type is assessed.")
    modules = {}
    for module in components.MODULES:
        result = everything[module]
        ident = components.component(module)
        modules[module] = {
            "status": result.status if not (module in errors) else contract.FAILED,
            "reason": result.reason,
            "definition_version": comparator_contract.DEFINITION_VERSION
            if module == "reference"
            else definitions.definition_version(),
            "implementation": {k: ident[k] for k in ("scheme", "component", "entries", "fingerprint", "versions")},
            "implementation_files": ident["source_files"],
            "registry": {
                k: v
                for k, v in registry.identify({"implementation": ident}, reg).items()
                if k in ("status", "build_id", "commit", "reason")
            },
            "summary": {
                k: v for k, v in (result.summary or {}).items() if k not in ("conventions", "limitations")
            },
        }
    if options.reference and ref_result.status == contract.OK:
        cmp_manifest = json.loads((outdir / reference.SUBDIR / "comparison_manifest.json").read_text())
        comparator_identity = registry.identify(cmp_manifest, reg)
        modules["reference"]["summary"] = {
            "command": ref_result.summary["command"],
            "bundle": ref_result.summary["bundle"],
            "comparator": {
                "contract_version": cmp_manifest.get("contract_version"),
                "definition_version": cmp_manifest.get("definition_version"),
                "policies": cmp_manifest.get("policies"),
                "scope": cmp_manifest.get("scope"),
                "thresholds": cmp_manifest.get("thresholds"),
                "analyses": cmp_manifest.get("analyses"),
                "inputs": {
                    side: {k: v for k, v in (rec or {}).items() if k != "path"}
                    for side, rec in (cmp_manifest.get("inputs") or {}).items()
                },
                "implementation": {
                    k: comparator_identity.get(k) for k in ("status", "scheme", "fingerprint", "build_id", "commit")
                },
            },
        }

    manifest = {
        "bundle": "annotation-qc.assessment",
        "bundle_schema_version": BUNDLE_SCHEMA_VERSION,
        "file_schemas": {**FILE_SCHEMAS, **evidence_files},
        "spec_id": spec["spec_id"],
        "definition_version": definitions.definition_version(),
        "software": identity.software_version(),
        "bundle_writer": {
            k: components.component("bundle")[k] for k in ("scheme", "component", "fingerprint")
        },
        "inputs": {
            "genome": genome_input or _input(options.genome),
            "annotation": {**(annotation_input or _input(options.annotation)), "format": model.format},
            "reference": _input(options.reference),
            "seqname_map": _input(options.seqname_map),
        },
        "parameters": {
            "annotation_format": options.annotation_format,
            "genetic_code": policy.describe(),
            "stop_codon_convention_declared": options.stop_codon_convention,
            "stop_convention_threshold": options.stop_convention_threshold,
            "short_gap_thresholds": list(options.short_gap_thresholds),
            "excised_sequence_max_bp": EXCISED_MAX,
            "contig_break_min_n": options.contig_break_min_n,
            "analysis_scopes": options.analysis_scopes,
            "comparator_args": options.comparator_args,
            "representative_policy": definitions.REPRESENTATIVE_POLICY,
            "transcript_population": "all transcripts (no filtering)",
        },
        "modules": modules,
        "evidence": evidence_record,
        "volatile_files": list(VOLATILE),
        "outputs": _outputs(outdir),
    }
    _json(outdir / "manifest.json", manifest)
    _json(
        outdir / "run_info.json",
        {
            "started": started.isoformat(),
            "finished": datetime.now(timezone.utc).isoformat(),
            "runtime_seconds": round(time.monotonic() - t0, 3),
            "step_seconds": {k: round(v, 3) for k, v in timings.items()},
            "peak_memory": _peak_rss(),
            "host": socket.gethostname(),
            "environment": identity.execution_environment(),
            "argv": argv,
            "options": asdict(options),
            "module_errors": errors,
            "evidence_paths": {
                "manifests": [m["path"] for m in evidence_set.manifests],
                "sources": {s.id: s.path for s in evidence_set.sources},
            } if evidence_set is not None else None,
            "platform": platform.platform(),
        },
    )
    return outdir
