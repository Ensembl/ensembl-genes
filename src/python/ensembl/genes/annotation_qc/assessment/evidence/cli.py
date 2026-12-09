"""Evidence manifest check: validate manifests and register their sources, without assessing.

    python -m ensembl.genes.annotation_qc.assessment.evidence.cli check --evidence M.json [...]

Not (yet) a subcommand of `annotation-qc`: the top-level cli.py is part of the
pairwise comparator's registered scheme-2 identity (loaded files), so adding a
command there would change that identity. register(subparsers) is ready for it.

Uses exactly the manifest loading, source registration and content reading of
`assess --evidence` (decision E13). Sources whose format has a reader (star_sj)
are read and validated; with --genome their observations are also placed on
that FASTA (sequence names, bounds, declared digests), without it assembly
compatibility is not checked. With --annotation, relations.tsv is written for
that annotation (SHA-256 only); with --outdir the evidence/ files are written
as in a bundle. Nothing is assessed and no support is computed.
Exit status: 0 no failure, 1 invalid manifest, 2 a source failed registration or reading.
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
    check.add_argument("--genome", default=None,
                       help="Optional FASTA: compare declared assembly identities with it and place read observations on it.")
    check.add_argument("--annotation", default=None, help="Optional annotation: write relations.tsv for it.")
    check.add_argument("--outdir", default=None, help="Optional new (or empty) directory for the evidence/ files.")
    check.set_defaults(func=_check)


def _file(path: str | None) -> dict | None:
    if not path:
        return None
    from ensembl.genes.annotation_qc.assessment.evidence.registration import sha256_file

    size, sha = sha256_file(path)
    return {"name": Path(path).name, "bytes": size, "sha256": sha}


def _assembly(path: str, genome_record: dict, md5: bool):
    from ensembl.genes.annotation_qc.assessment import genome
    from ensembl.genes.annotation_qc.assessment.evidence.compatibility import Assembly, sequence_md5

    lengths, digests = {}, ({} if md5 else None)
    for name, data in genome.records(path):
        lengths[name] = len(data)
        if md5:
            digests[name] = sequence_md5(data)
    return Assembly(genome_record["name"], genome_record["sha256"], lengths, digests)


def _labels() -> dict[str, str]:
    from ensembl.genes.annotation_qc.assessment import components

    return {fmt: components.short(name) for fmt, name in components.READER_COMPONENTS.items()}


def _check(args) -> None:
    from ensembl.genes.annotation_qc.assessment.evidence import manifest, reading, registration

    try:
        manifests = manifest.load(args.evidence)
    except manifest.ManifestError as error:
        sys.exit(f"ERROR: {error}")
    outdir = Path(args.outdir) if args.outdir else None
    if outdir and outdir.exists() and any(outdir.iterdir()):
        sys.exit(f"ERROR: {outdir} exists and is not empty; results are never overwritten")
    genome, annotation = _file(args.genome), _file(args.annotation)
    reg = registration.register(manifests, genome=genome)
    assembly = _assembly(args.genome, genome, reading.needs_md5(reg)) if args.genome else None
    read = reading.read(reg, assembly, _labels())
    relations = registration.relations_table(reg, annotation) if annotation else None
    summary = registration.summary(reg, relations, reading.summary(reg, read))
    table = registration.sources_table(reg)
    cols = ["source_id", "type", "format", "registration_status", "processing_state", "usability", "declared_checksum",
            "records_read", "records_accepted", "records_rejected", "records_unresolved", "assembly_compatibility",
            "duplicate_of", "material_group", "missing_critical"]
    print(table[cols].fillna("").to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("state", "biological_assessment", "evidence_set_id", "counts",
                                              "failed_sources", "reading")}, indent=1))
    if outdir:
        outdir.mkdir(parents=True, exist_ok=True)
        files = registration.write(reg, outdir / "evidence", annotation)
        files.update(reading.write(read, outdir / "evidence"))
        record = {"command": "annotation-qc evidence check", "summary": summary, "genome": genome,
                  "annotation": annotation, "file_schemas": files,
                  "assembly_identity": registration.assembly_identity(genome, assembly.lengths if assembly else None)}
        (outdir / "evidence_check.json").write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")
        print(f"evidence files written to {outdir / 'evidence'}")
    if summary["counts"]["registration_failed"] or summary["reading"].get("read_failed"):
        sys.exit(2)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="python -m ensembl.genes.annotation_qc.assessment.evidence.cli")
    subparsers = parser.add_subparsers(dest="command", required=True)
    register(subparsers)
    args = parser.parse_args(["evidence", *(sys.argv[1:] if argv is None else argv)])
    args.func(args)


if __name__ == "__main__":
    main()
