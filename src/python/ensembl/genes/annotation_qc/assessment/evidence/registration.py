"""
Register evidence sources: observe file identity, never contents.

Registration establishes, for every declared source: that the path exists, is
of the kind its format needs (file or directory) and can be read; its size and
SHA-256 (a directory-tree digest for directory formats); whether a declared
checksum matches; and whether two sources have identical content. It records
the declared metadata, the interpretation-critical fields that are missing,
limitation codes, material groups (shared reads or libraries), lineage
(derived_from), and, per assessed annotation, the declared relation to its
generation (relations).

Registration itself does NOT read, parse or validate evidence contents, and
establishes no compatibility with the assembly or the annotation from content.
Every such check is written with result not_performed, and a registered source
has processing_state 'registered' and usability 'not_determined': it is never
described as verified or usable.

Formats with a reader (evidence/readers, evidence_spec.json formats.<f>.reader)
are then read by reading.py, which replaces the not_performed rows it covers
(Source.set_check), sets processing_state, usability, content_sha256, record
counts and assembly compatibility, and adds content limitations
(Source.content_limitations; Source.refresh_limitations merges them).

Identities kept apart:
  assembly identity          the assessed FASTA (file SHA-256; names+lengths
                             digest from the existing FASTA pass)
  evidence-set identity      evidence_set_id: SHA-256 of the canonical source
                             records (observed checksums + interpretation-
                             relevant declarations), independent of paths,
                             annotation, assembly and run time
  assessment-policy identity policy_id: SHA-256 of the evidence definition
                             version and its policy rules (evidence_spec.json)
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.evidence.manifest import DeclaredSource, ManifestSet, missing_critical, spec

READ_BASED = ("splice_junctions", "rnaseq_coverage", "transcript_models")
PROTEIN_DB = ("protein_alignment", "protein_hits")

READ_COLUMNS = ["records_read", "records_valid", "records_invalid", "records_accepted", "records_rejected",
                "records_unresolved", "assembly_compatibility", "assembly_identity_basis"]
SOURCE_COLUMNS = [
    "source_id", "type", "format", "level", "label", "manifest",
    "file_name", "path_kind", "bytes", "sha256", "checksum_kind", "sha256_declared", "declared_checksum",
    "duplicate_of", "selection_run_id", "content_sha256",
    "registration_status", "registration_reason", "processing_state", "usability", "usability_reason",
    "content_reader", "coordinate_convention_declared",
    "assembly_accession_declared", "assembly_fasta_sha256_declared", "annotation_sha256_declared",
    "sample_id", "run_accession", "library_id", "strain", "tissue", "condition",
    "technology", "layout", "strandedness", "strandedness_basis", "track_strand", "track_scaling",
    "software", "software_version", "software_commit", "parameters",
    "protein_database", "protein_database_release", "target_species_excluded",
    "material_group", "material_group_basis", "derived_from",
    "provenance_status", "missing_critical", "limitations_declared", "limitations_derived",
    *READ_COLUMNS,
]
CHECK_COLUMNS = ["source_id", "stage", "check", "result", "observed", "expected", "detail"]
RELATION_COLUMNS = [
    "source_id", "level", "annotation_name", "annotation_sha256", "relation", "relation_matched_by",
    "relation_basis", "generation_independence", "annotation_identity_declared", "attachment", "attachment_reason",
]
FILE_SCHEMAS = {
    "evidence/sources.tsv": "evidence_sources/1.1",
    "evidence/checks.tsv": "evidence_checks/1.0",
    "evidence/relations.tsv": "evidence_relations/1.0",
    "evidence/evidence_set.json": "evidence_set/1.0",
    "evidence/evidence_definitions.json": "evidence_definitions/1.0",
}



@dataclass
class Check:
    source_id: str
    stage: str
    check: str
    result: str
    observed: str = ""
    expected: str = ""
    detail: str = ""


@dataclass
class Source:
    declared: DeclaredSource
    path_kind: str = ""
    bytes: int | None = None
    sha256: str | None = None
    checksum_kind: str = ""
    declared_checksum: str = "not_computed"
    registration_status: str = "failed"
    registration_reason: str = ""
    processing_state: str = "declared"
    usability: str = "not_determined"
    usability_reason: str = ""
    content_sha256: str | None = None
    duplicate_of: str = ""
    material_group: str = ""
    material_group_basis: str = ""
    missing_critical: list[str] = field(default_factory=list)
    limitations_derived: list[str] = field(default_factory=list)
    checks: list[Check] = field(default_factory=list)
    # set by a content reader (reading.py); empty / None when not read
    content_reader: str = ""
    records_read: int | None = None
    records_valid: int | None = None
    records_invalid: int | None = None
    records_accepted: int | None = None
    records_rejected: int | None = None
    records_unresolved: int | None = None
    assembly_compatibility: str = ""
    assembly_identity_basis: str = ""
    content_limitations: list[str] = field(default_factory=list)

    @property
    def id(self) -> str:
        return self.declared.id

    @property
    def record(self) -> dict:
        return self.declared.record

    def add_check(self, stage, check, result, observed="", expected="", detail="") -> None:
        self.checks.append(Check(self.id, stage, check, result, str(observed), str(expected), detail))

    def set_check(self, stage, check, result, observed="", expected="", detail="") -> None:
        """Replace the row (stage, check) in place (e.g. a not_performed row), or append it."""
        new = Check(self.id, stage, check, result, str(observed), str(expected), detail)
        for i, existing in enumerate(self.checks):
            if (existing.stage, existing.check) == (stage, check):
                self.checks[i] = new
                return
        self.checks.append(new)

    def sort_checks(self) -> None:
        order = {stage: i for i, stage in enumerate(spec()["vocabularies"]["check_stage"])}
        self.checks.sort(key=lambda c: order[c.stage])  # stable

    def refresh_limitations(self) -> None:
        """Registration-derived limitations plus the reader's content limitations."""
        base = [c for c in _derived_limitations(self) if not (self.content_reader and c == "content_not_read")]
        self.limitations_derived = list(dict.fromkeys(base + self.content_limitations))


@dataclass
class Registration:
    sources: list[Source]
    manifests: list[dict]
    genome: dict | None = None


def sha256_file(path: str) -> tuple[int, str]:
    digest, size = hashlib.sha256(), 0
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
            size += len(block)
    return size, digest.hexdigest()


def _sha256_tree(path: str) -> tuple[int, str]:
    """Digest of a directory: SHA-256 over 'relative_path TAB bytes TAB sha256 LF' of every file, sorted."""
    lines, total = [], 0
    for dirpath, dirnames, filenames in os.walk(path):
        dirnames.sort()
        for name in sorted(filenames):
            full = os.path.join(dirpath, name)
            if not os.path.isfile(full):
                continue
            size, sha = sha256_file(full)
            total += size
            lines.append(f"{os.path.relpath(full, path)}\t{size}\t{sha}\n")
    return total, hashlib.sha256("".join(sorted(lines)).encode()).hexdigest()


def _get(record: dict, dotted: str):
    node = record
    for part in dotted.split("."):
        node = node.get(part) if isinstance(node, dict) else None
    return node


def _canonical(data) -> str:
    return json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def _observe(src: Source, fspec: dict) -> None:
    """Registration checks: existence, kind, readability, size and checksum. Sets registration_status."""
    path, kind = src.declared.path, fspec["kind"]
    declared_sha = src.record.get("sha256")
    src.processing_state = "registration_failed"
    src.usability, src.usability_reason = "unusable", "registration_failed"
    if not os.path.exists(path):
        src.add_check("registration", "path_exists", "fail", detail="no file or directory at the declared path")
        src.registration_reason = "file_not_found"
        return
    src.add_check("registration", "path_exists", "pass")
    src.path_kind = "directory" if os.path.isdir(path) else "file"
    if src.path_kind != kind:
        src.add_check("registration", "path_kind", "fail", src.path_kind, kind)
        src.registration_reason = f"expected_{kind}"
        return
    src.add_check("registration", "path_kind", "pass", src.path_kind, kind)
    try:
        if kind == "file":
            with open(path, "rb") as handle:
                handle.read(1)
            src.bytes, src.sha256 = sha256_file(path)
            src.checksum_kind = "file_sha256"
        else:
            os.listdir(path)
            src.bytes, src.sha256 = _sha256_tree(path)
            src.checksum_kind = "directory_tree_sha256"
    except OSError as error:
        src.add_check("registration", "readable", "fail", detail=type(error).__name__)
        src.registration_reason = "not_readable"
        return
    src.add_check("registration", "readable", "pass")
    src.add_check("registration", "size_and_checksum", "pass", f"{src.bytes} bytes; {src.sha256}",
                  detail="observed " + src.checksum_kind)
    if declared_sha is None:
        src.declared_checksum = "not_declared"
        src.add_check("registration", "declared_checksum", "not_declared")
    elif declared_sha == src.sha256:
        src.declared_checksum = "matched"
        src.add_check("registration", "declared_checksum", "pass", src.sha256, declared_sha,
                      "file identity matches the declaration; contents not validated")
    else:
        src.declared_checksum = "mismatch"
        src.add_check("registration", "declared_checksum", "fail", src.sha256, declared_sha,
                      "the file at the path is not the declared file")
        src.registration_reason = "checksum_mismatch"
        return
    src.registration_status, src.registration_reason = "registered", ""
    src.processing_state = "registered"
    src.usability, src.usability_reason = "not_determined", "contents_not_read"
    if src.bytes == 0:
        src.add_check("registration", "non_empty", "fail", 0, ">0", "registered, but there is no content to use")
        src.usability, src.usability_reason = "unusable", "empty_file"
    else:
        src.add_check("registration", "non_empty", "pass", src.bytes)


def reader_available(fspec: dict) -> bool:
    return not (fspec["reader"] == "not_implemented" or fspec["reader"].startswith("deferred"))


def _content_checks(src: Source, fspec: dict) -> None:
    """Content and assembly checks that need a reader: listed explicitly as not performed."""
    reader = fspec["reader"]
    why = "registration failed" if src.registration_status != "registered" else (
        f"content not read (reader {reader} not run)" if reader_available(fspec) else
        "empty file" if src.usability_reason == "empty_file" else f"no content reader for {src.declared.format} ({reader})")
    src.add_check("content", "parse", "not_performed", detail=why)
    src.add_check("content", "record_count", "not_performed", detail=why)
    convention = src.record.get("coordinate_convention", "format_default")
    expected = fspec["coordinate_convention"] if convention == "format_default" else convention
    src.add_check("content", "coordinate_convention", "not_performed" if expected != "not_applicable" else "not_applicable",
                  expected=expected, detail=why if expected != "not_applicable" else "format has no coordinates")
    if fspec["container"]:
        src.add_check("content", "selected_run_present", "not_performed",
                      expected=src.record["selection"]["run_id"], detail=why)
        src.add_check("content", "content_digest", "not_performed",
                      detail=why + "; the file SHA-256 identifies the container, not the selected run (mutable_container)")


def _assembly_checks(src: Source, fspec: dict, genome: dict | None) -> None:
    """Declared-identity comparison (metadata only) and the content checks against the FASTA (not performed)."""
    declared = _get(src.record, "assembly.fasta.sha256")
    if declared is None:
        src.add_check("assembly", "declared_fasta_sha256", "not_declared")
    elif genome is None:
        src.add_check("assembly", "declared_fasta_sha256", "not_performed", expected=declared, detail="no FASTA supplied")
    elif declared == genome["sha256"]:
        src.add_check("assembly", "declared_fasta_sha256", "pass", genome["sha256"], declared,
                      "declared for the assessed FASTA file; content compatibility not checked")
    else:
        src.add_check("assembly", "declared_fasta_sha256", "warn", genome["sha256"], declared,
                      "declared for a different FASTA file (the sequences may still be the same); content compatibility not checked")
    accession = _get(src.record, "assembly.accession")
    src.add_check("assembly", "declared_accession", "not_declared" if accession is None else "not_performed",
                  expected=accession or "", detail="" if accession is None else "the assessed FASTA carries no accession: recorded only")
    coordinates = fspec["coordinate_convention"] != "not_applicable"
    why = ("registration failed" if src.registration_status != "registered"
           else "content not read: evidence sequence names and coordinates not compared" if reader_available(fspec)
           else "no content reader: evidence sequence names and coordinates not read")
    for check in ("sequence_names", "coordinate_bounds"):
        src.add_check("assembly", check, "not_performed" if coordinates else "not_applicable",
                      detail=why if coordinates else "format has no coordinates")
    digests = _get(src.record, "assembly.sequence_digests")
    src.add_check("assembly", "sequence_digests", "not_declared" if digests is None else "not_performed",
                  detail="" if digests is None else "sequence digests are compared once readers exist")


def _derived_limitations(src: Source) -> list[str]:
    r, kind = src.record, src.declared.type
    out = []
    if "sha256" not in r:
        out.append("checksum_not_supplied")
    if src.declared.level == "assembly" and not (_get(r, "assembly.accession") or _get(r, "assembly.fasta.sha256")):
        out.append("assembly_not_declared")
    if not (_get(r, "software.version") or _get(r, "software.commit")):
        out.append("software_version_unknown")
    if not _get(r, "software.parameters"):
        out.append("parameters_unknown")
    if kind in READ_BASED:
        if not any(_get(r, f"sample.{k}") for k in ("sample_id", "run_accession", "library_id")):
            out.append("sample_metadata_missing")
        if _get(r, "library.strandedness") in (None, "unknown"):
            out.append("strandedness_unknown")
    if _get(r, "provenance.status") in (None, "unverified"):
        out.append("provenance_unverified")
    gen = r.get("generation") or {}
    if not gen.get("used_to_build") and "default_relation" not in gen:
        out.append("generation_relationship_unknown")
    if kind in PROTEIN_DB and r.get("protein_database") and not (
            _get(r, "protein_database.sha256") or _get(r, "protein_database.n_sequences")):
        out.append("protein_database_composition_unknown")
    if r.get("derived_from"):
        out.append("derived_from_other_source")
    if src.duplicate_of:
        out.append("duplicate_content")
    if src.bytes == 0 and src.registration_status == "registered":
        out.append("empty_file")
    out.append("content_not_read" if reader_available(spec()["formats"][src.declared.format])
               else "format_reader_not_implemented")
    return out


def _material_groups(sources: list[Source]) -> None:
    """Union of declared material_group, shared library_id / run_accession and identical content."""
    parent = {s.id: s.id for s in sources}
    basis: dict[str, set] = {s.id: set() for s in sources}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def join(members: list[str], why: str, always: bool = False):
        if len(members) < 2 and not always:
            return
        for m in members:
            basis[m].add(why)
        for m in members[1:]:
            parent[find(m)] = find(members[0])

    keyed: dict[tuple, list[str]] = {}
    for s in sources:
        if s.record.get("material_group"):
            keyed.setdefault(("declared", s.record["material_group"]), []).append(s.id)
        for field_, why in (("library_id", "shared_library_id"), ("run_accession", "shared_run_accession")):
            value = _get(s.record, f"sample.{field_}")
            if value:
                keyed.setdefault((why, value), []).append(s.id)
        if s.duplicate_of:
            keyed.setdefault(("duplicate_content", s.duplicate_of), [s.duplicate_of]).append(s.id)
    for (why, _), members in sorted(keyed.items()):
        join(members, why, always=(why == "declared"))
    components: dict[str, list[Source]] = {}
    for s in sources:
        components.setdefault(find(s.id), []).append(s)
    for members in components.values():
        declared = sorted(m.record["material_group"] for m in members if m.record.get("material_group"))
        name = declared[0] if declared else min(m.id for m in members)
        for m in members:
            m.material_group = name
            m.material_group_basis = ";".join(sorted(basis[m.id])) or "own"


def register(manifest_set: ManifestSet, genome: dict | None = None) -> Registration:
    """Register every declared source (sorted by id). ``genome``: {name, sha256} of the assessed FASTA, if any."""
    spec_ = spec()
    sources = [Source(declared=d) for d in manifest_set.sources]
    for src in sources:
        fspec = spec_["formats"][src.declared.format]
        _observe(src, fspec)
        _content_checks(src, fspec)
        _assembly_checks(src, fspec, genome)
        src.missing_critical = missing_critical(src.record, spec_)
    first: dict[tuple, str] = {}
    for src in sources:
        if src.registration_status == "registered" and src.bytes:
            key = (src.checksum_kind, src.sha256)
            if key in first:
                src.duplicate_of = first[key]
            else:
                first[key] = src.id
    for src in sources:
        if src.registration_status != "registered":
            src.add_check("registration", "duplicate_content", "not_performed", detail="registration failed")
        elif not src.bytes:
            src.add_check("registration", "duplicate_content", "not_applicable", detail="empty")
        elif src.duplicate_of:
            src.add_check("registration", "duplicate_content", "warn", src.duplicate_of,
                          detail="identical content to another source: kept, never counted twice")
        else:
            src.add_check("registration", "duplicate_content", "pass")
    _material_groups(sources)
    for src in sources:
        src.limitations_derived = _derived_limitations(src)
    order = {stage: i for i, stage in enumerate(spec_["vocabularies"]["check_stage"])}
    for src in sources:
        src.checks.sort(key=lambda c: order[c.stage])  # stable: registration, content, assembly
    manifests = [{k: v for k, v in m.items() if k != "path"} for m in manifest_set.manifests]
    return Registration(sources=sources, manifests=sorted(manifests, key=lambda m: m["name"]), genome=genome)


# -- identities --------------------------------------------------------------------------

_COSMETIC = ("id", "type", "format", "path", "label", "notes")


def canonical_sources(reg: Registration) -> list[dict]:
    return [{
        "id": s.id, "type": s.declared.type, "format": s.declared.format, "level": s.declared.level,
        "bytes": s.bytes, "sha256": s.sha256, "checksum_kind": s.checksum_kind or None,
        "registration_status": s.registration_status,
        "declared": {k: v for k, v in sorted(s.record.items()) if k not in _COSMETIC},
        "material_group": s.material_group,
    } for s in reg.sources]


def evidence_set_id(reg: Registration) -> str:
    return hashlib.sha256(_canonical(canonical_sources(reg)).encode()).hexdigest()


def policy_identity(spec_: dict | None = None) -> dict:
    spec_ = spec_ or spec()
    body = {"definition_version": spec_["definition_version"], "policy": spec_["policy"]}
    return {"definition_version": spec_["definition_version"],
            "policy_id": hashlib.sha256(_canonical(body).encode()).hexdigest()}


def assembly_identity(genome: dict | None, lengths: dict[str, int] | None = None) -> dict | None:
    """The assessed FASTA: file identity, plus a digest of its sorted (name, length) pairs when known."""
    if genome is None:
        return None
    out = {"fasta_name": genome["name"], "fasta_sha256": genome["sha256"]}
    if lengths is not None:
        text = "".join(f"{name}\t{length}\n" for name, length in sorted(lengths.items()))
        out["sequences"] = len(lengths)
        out["names_lengths_sha256"] = hashlib.sha256(text.encode()).hexdigest()
    return out


# -- tables ------------------------------------------------------------------------------


def _join(values) -> str:
    return ";".join(str(v) for v in values)


def sources_table(reg: Registration) -> pd.DataFrame:
    rows = []
    spec_ = spec()
    for s in reg.sources:
        r = s.record
        fspec = spec_["formats"][s.declared.format]
        convention = r.get("coordinate_convention", "format_default")
        rows.append({
            "source_id": s.id, "type": s.declared.type, "format": s.declared.format, "level": s.declared.level,
            "label": r.get("label"), "manifest": s.declared.manifest,
            "file_name": os.path.basename(s.declared.path.rstrip("/")), "path_kind": s.path_kind or None,
            "bytes": s.bytes, "sha256": s.sha256, "checksum_kind": s.checksum_kind or None,
            "sha256_declared": r.get("sha256"), "declared_checksum": s.declared_checksum,
            "duplicate_of": s.duplicate_of or None, "selection_run_id": _get(r, "selection.run_id"),
            "content_sha256": s.content_sha256,
            "registration_status": s.registration_status, "registration_reason": s.registration_reason or None,
            "processing_state": s.processing_state, "usability": s.usability, "usability_reason": s.usability_reason or None,
            "content_reader": s.content_reader or ("not_run" if reader_available(fspec) else "not_implemented"),
            "coordinate_convention_declared": fspec["coordinate_convention"] if convention == "format_default" else convention,
            "assembly_accession_declared": _get(r, "assembly.accession"),
            "assembly_fasta_sha256_declared": _get(r, "assembly.fasta.sha256"),
            "annotation_sha256_declared": _get(r, "annotation.sha256") or _get(r, "annotation.protein_set.sha256"),
            **{k: _get(r, f"sample.{k}") for k in ("sample_id", "run_accession", "library_id", "strain", "tissue", "condition")},
            "technology": _get(r, "library.technology"), "layout": _get(r, "library.layout"),
            "strandedness": _get(r, "library.strandedness"), "strandedness_basis": _get(r, "library.strandedness_basis"),
            "track_strand": _get(r, "track.strand"), "track_scaling": _get(r, "track.scaling"),
            "software": _get(r, "software.name"), "software_version": _get(r, "software.version"),
            "software_commit": _get(r, "software.commit"), "parameters": _get(r, "software.parameters"),
            "protein_database": _get(r, "protein_database.name"),
            "protein_database_release": _get(r, "protein_database.release"),
            "target_species_excluded": _get(r, "protein_database.target_species_excluded"),
            "material_group": s.material_group, "material_group_basis": s.material_group_basis,
            "derived_from": _join(r.get("derived_from", [])) or None,
            "provenance_status": _get(r, "provenance.status") or "unverified",
            "missing_critical": _join(s.missing_critical) or None,
            "limitations_declared": _join(r.get("limitations", [])) or None,
            "limitations_derived": _join(s.limitations_derived) or None,
            **{k: getattr(s, k) if k.startswith("records_") else (getattr(s, k) or None) for k in READ_COLUMNS},
        })
    return pd.DataFrame(rows, columns=SOURCE_COLUMNS)


def checks_table(reg: Registration) -> pd.DataFrame:
    return pd.DataFrame([c.__dict__ for s in reg.sources for c in s.checks], columns=CHECK_COLUMNS)


def _relation(record: dict, annotation: dict) -> tuple[str, str, str]:
    gen = record.get("generation") or {}
    for entry in gen.get("used_to_build", []):
        if entry["annotation"] == annotation.get("sha256"):
            return entry["relation"], "sha256", entry.get("basis", "")
    for entry in gen.get("used_to_build", []):
        if entry["annotation"] == annotation.get("name"):
            return entry["relation"], "name", entry.get("basis", "")
    if "default_relation" in gen:
        return gen["default_relation"], "default", ""
    return "unknown", "none", ""


def relations_table(reg: Registration, annotation: dict) -> pd.DataFrame:
    """Per source, relative to the assessed annotation ({name, sha256}): declared relation and identity."""
    independence = spec()["policy"]["relation_to_independence"]
    rows = []
    for s in reg.sources:
        r = s.record
        relation, matched_by, basis = _relation(r, annotation)
        if s.declared.level == "assembly":
            identity_declared, attachment, reason = "not_applicable", "not_applicable", ""
        else:
            sha = _get(r, "annotation.sha256") or _get(r, "annotation.protein_set.sha256")
            name = _get(r, "annotation.name")
            if sha:
                identity_declared = "identical" if sha == annotation.get("sha256") else "different"
            elif name:
                identity_declared = "name_only" if name == annotation.get("name") else "name_differs"
            else:
                identity_declared = "not_declared"
            attachment, reason = "not_determined", "annotation compatibility not checked (no content reader)"
        rows.append({
            "source_id": s.id, "level": s.declared.level, "annotation_name": annotation.get("name"),
            "annotation_sha256": annotation.get("sha256"), "relation": relation, "relation_matched_by": matched_by,
            "relation_basis": basis or None, "generation_independence": independence[relation],
            "annotation_identity_declared": identity_declared, "attachment": attachment, "attachment_reason": reason or None,
        })
    return pd.DataFrame(rows, columns=RELATION_COLUMNS)


# -- summary and files -------------------------------------------------------------------


def summary(reg: Registration, relations: pd.DataFrame | None = None, reading: dict | None = None) -> dict:
    """Run-level record for manifest.json (counts only; no support value). ``reading``: reading.summary()."""
    read = bool(reading and reading.get("performed"))
    status = [s.registration_status for s in reg.sources]
    n_failed = status.count("failed")
    state = ("registration_failed" if n_failed == len(status) else
             "registered_with_failures" if n_failed else "registered")
    out = {
        "supplied": True,
        "state": state,
        "processing_state": "registered" if n_failed < len(status) else "registration_failed",
        "biological_assessment": "not_implemented",
        "note": ("Sources were registered (file identity), and sources with a content reader were read and "
                 "checked against the assembly. No support for the annotation is assessed or reported; "
                 "usability describes content and assembly compatibility only." if read else
                 "Sources were registered (file identity only). Their contents were not read, so no source is "
                 "described as verified or usable, and no support is reported."),
        "manifests": reg.manifests,
        "evidence_set_id": evidence_set_id(reg),
        "policy": policy_identity(),
        "counts": {
            "sources": len(reg.sources),
            "registered": status.count("registered"),
            "registration_failed": n_failed,
            "unusable": sum(s.usability == "unusable" for s in reg.sources),
            "duplicate_content": sum(bool(s.duplicate_of) for s in reg.sources),
            "with_missing_critical": sum(bool(s.missing_critical) for s in reg.sources),
            "derived": sum(bool(s.record.get("derived_from")) for s in reg.sources),
            "material_groups": len({s.material_group for s in reg.sources}),
            "by_type": dict(sorted(pd.Series([s.declared.type for s in reg.sources]).value_counts().items())),
            "by_level": dict(sorted(pd.Series([s.declared.level for s in reg.sources]).value_counts().items())),
        },
        "failed_sources": {s.id: s.registration_reason for s in reg.sources if s.registration_status == "failed"},
    }
    if relations is not None:
        out["generation_independence"] = dict(sorted(relations["generation_independence"].value_counts().items()))
    out["reading"] = reading or {"performed": False}
    return json.loads(json.dumps(out, default=int))


def write(reg: Registration, directory: Path, annotation: dict | None = None) -> dict[str, str]:
    """Write the evidence/ files; returns {relative file: schema} of the files written."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    spec_ = spec()
    contract.write_tsv(directory / "sources.tsv", sources_table(reg), SOURCE_COLUMNS)
    contract.write_tsv(directory / "checks.tsv", checks_table(reg), CHECK_COLUMNS)
    written = ["evidence/sources.tsv", "evidence/checks.tsv"]
    if annotation is not None:
        contract.write_tsv(directory / "relations.tsv", relations_table(reg, annotation), RELATION_COLUMNS)
        written.append("evidence/relations.tsv")
    groups: dict[str, list[str]] = {}
    for s in reg.sources:
        groups.setdefault(s.material_group, []).append(s.id)
    evidence_set = {
        "schema": "evidence_set/1.0",
        "evidence_set_id": evidence_set_id(reg),
        "identity_rule": "SHA-256 of the canonical JSON (sorted keys, no whitespace) of 'sources'",
        "definition_version": spec_["definition_version"],
        "sources": canonical_sources(reg),
        "material_groups": dict(sorted(groups.items())),
        "lineage": {s.id: s.record["derived_from"] for s in reg.sources if s.record.get("derived_from")},
        "manifests": reg.manifests,
    }
    for name, data in (("evidence_set.json", evidence_set), ("evidence_definitions.json", spec_)):
        (directory / name).write_text(json.dumps(data, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    written += ["evidence/evidence_set.json", "evidence/evidence_definitions.json"]
    return {rel: FILE_SCHEMAS[rel] for rel in written}
