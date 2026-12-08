"""Evidence manifest check: validate manifests and register their sources, without assessing.

    python -m ensembl.genes.annotation_qc.assessment.evidence.cli check --evidence M.json [...]

Not (yet) a subcommand of `annotation-qc`: the top-level cli.py is part of the
pairwise comparator's registered scheme-2 identity (loaded files), so adding a
command there would change that identity. register(subparsers) is ready for it.

Uses exactly the manifest loading and source registration of `assess --evidence`
(decision E13). No evidence content is read. With --genome / --annotation the
declared assembly and annotation identities are compared with those files
(SHA-256 only); with --outdir the evidence/ files are written as in a bundle.
Exit status: 0 all sources registered, 1 invalid manifest, 2 a source failed registration.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def register(subparsers) -> None:
    parser = subparsers.add_parser(
        "evidence",
        help="Check evidence manifests and register their sources (no content is read, nothing is assessed).",
        description="Evidence manifest tools.",
    )
    sub = parser.add_subparsers(dest="evidence_command", required=True)
    check = sub.add_parser(
        "check",
        help="Validate manifests and register every source: existence, readability, size, SHA-256, duplicates.",
        description=__doc__,
    )
    check.add_argument("--evidence", action="append", required=True, metavar="MANIFEST",
                       help="Evidence manifest (JSON). Repeatable; ids must be unique across manifests.")
    check.add_argument("--genome", default=None, help="Optional FASTA: compare declared assembly.fasta.sha256 with it.")
    check.add_argument("--annotation", default=None, help="Optional annotation: write relations.tsv for it.")
    check.add_argument("--outdir", default=None, help="Optional new (or empty) directory for the evidence/ files.")
    check.set_defaults(func=_check)


def _file(path: str | None) -> dict | None:
    if not path:
        return None
    from ensembl.genes.annotation_qc.assessment.evidence.registration import sha256_file

    size, sha = sha256_file(path)
    return {"name": Path(path).name, "bytes": size, "sha256": sha}


def _check(args) -> None:
    from ensembl.genes.annotation_qc.assessment.evidence import manifest, registration

    try:
        manifests = manifest.load(args.evidence)
    except manifest.ManifestError as error:
        sys.exit(f"ERROR: {error}")
    outdir = Path(args.outdir) if args.outdir else None
    if outdir and outdir.exists() and any(outdir.iterdir()):
        sys.exit(f"ERROR: {outdir} exists and is not empty; results are never overwritten")
    genome, annotation = _file(args.genome), _file(args.annotation)
    reg = registration.register(manifests, genome=genome)
    relations = registration.relations_table(reg, annotation) if annotation else None
    summary = registration.summary(reg, relations)
    table = registration.sources_table(reg)
    cols = ["source_id", "type", "format", "registration_status", "usability", "declared_checksum",
            "duplicate_of", "material_group", "missing_critical"]
    print(table[cols].fillna("").to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("state", "biological_assessment", "evidence_set_id", "counts",
                                              "failed_sources")}, indent=1))
    if outdir:
        outdir.mkdir(parents=True, exist_ok=True)
        files = registration.write(reg, outdir / "evidence", annotation)
        record = {"command": "annotation-qc evidence check", "summary": summary, "genome": genome,
                  "annotation": annotation, "file_schemas": files,
                  "assembly_identity": registration.assembly_identity(genome)}
        (outdir / "evidence_check.json").write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")
        print(f"evidence files written to {outdir / 'evidence'}")
    if summary["counts"]["registration_failed"]:
        sys.exit(2)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="python -m ensembl.genes.annotation_qc.assessment.evidence.cli")
    subparsers = parser.add_subparsers(dest="command", required=True)
    register(subparsers)
    args = parser.parse_args(["evidence", *(sys.argv[1:] if argv is None else argv)])
    args.func(args)


if __name__ == "__main__":
    main()
