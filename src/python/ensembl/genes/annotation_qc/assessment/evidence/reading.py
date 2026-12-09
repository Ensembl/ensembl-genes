"""
Read registered evidence sources with their format reader and check them against the assembly.

The stage after registration (registration.py). For every source whose
registration succeeded and whose format has a reader (readers.READERS):

  1. parse and validate the content (the reader; nothing is thresholded);
  2. place every observation on the assessed FASTA (compatibility.py);
  3. give every record one outcome and a reason:
       accepted    valid, not rejected by a content rule, inside an assessed sequence
       rejected    invalid line; duplicate_exact / duplicate_conflicting;
                   motif_strand_inconsistent; out_of_bounds; declared_sequence_differs
       unresolved  valid, but its sequence is not in the assessed FASTA
                   (sequence_not_in_assembly), or no FASTA was supplied
                   (assembly_not_checked)
     records_read = accepted + rejected + unresolved; nothing is dropped silently;
  4. replace the registration's not_performed content and assembly checks by
     the checks performed, and set processing_state (read_failed / read /
     compatibility_checked), usability, content_sha256 and limitations.

Sources are isolated: a reader error or an unreadable file sets that source to
read_failed (usability unusable) and the next source is read; the assessment
itself never depends on evidence.

usability after reading describes the content and its assembly compatibility
only (can a later assessment use the records?). It is not support for the
annotation, and declared metadata limitations (strandedness, strain,
provenance, ...) stay in the limitation columns for the support assessment:
  usable                   records accepted; no content or compatibility limitation
  usable_with_limitations  records accepted, with content or compatibility limitations
                           (usability_reason lists them)
  incompatible             observations exist and none is inside an assessed sequence
  unusable                 registration or reading failed, no valid record, or no
                           accepted record
  not_determined           read, but the assembly was not checked (no FASTA)
"""

from __future__ import annotations

import traceback
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.evidence import compatibility
from ensembl.genes.annotation_qc.assessment.evidence.compatibility import Assembly
from ensembl.genes.annotation_qc.assessment.evidence.readers import READERS

RECORD_COLUMNS = ["seqid", "placement", "record_status", "reason"]
PROFILE_COLUMNS = ["source_id", "reader", "section", "key", "value"]
FILE_SCHEMAS = {
    "evidence/source_profiles.tsv": "evidence_source_profiles/1.0",
    "evidence/sequence_compatibility.tsv.gz": "evidence_sequence_compatibility/1.0",
    "evidence/observations/star_sj.tsv.gz": "evidence_observations_star_sj/1.0",
    "evidence/observations/star_sj.invalid.tsv": "evidence_invalid_records/1.0",
}
INVALID_COLUMNS = ["source_id", "line", "reason", "n_fields", "raw_sha256", "raw_excerpt"]
_PLACEMENT_REJECTED = ("out_of_bounds", "declared_sequence_differs")


@dataclass
class SourceRead:
    observations: pd.DataFrame | None = None
    invalid: pd.DataFrame | None = None
    sequences: pd.DataFrame | None = None
    profile: list[tuple] = field(default_factory=list)


@dataclass
class Reading:
    by_source: dict[str, SourceRead]
    readers: dict[str, str]  # format -> implementation label
    errors: dict[str, str]  # source_id -> traceback (reader errors only)
    assembly_checked: bool


def has_reader(fmt: str) -> bool:
    return fmt in READERS


def needs_md5(reg) -> bool:
    """Whether a readable source declares sequence digests (then the FASTA pass computes per-sequence MD5)."""
    return any(compatibility.needs_md5(s.record) for s in reg.sources
               if s.registration_status == "registered" and has_reader(s.declared.format))


def _fail(src, reason: str, label: str) -> None:
    src.content_reader = label
    src.processing_state = "read_failed"
    src.usability, src.usability_reason = "unusable", "read_failed"
    src.set_check("content", "parse", "fail", detail=reason)
    for check in ("record_count", "content_digest"):
        src.set_check("content", check, "not_performed", detail="reading failed")
    for check in ("sequence_names", "coordinate_bounds", "assembly_compatibility"):
        src.set_check("assembly", check, "not_performed", detail="reading failed")
    src.content_limitations = ["read_failed"]


def _detection_limits(src, lengths: pd.Series) -> None:
    limits = src.record.get("detection_limits") or {}
    declared = {k: limits[k] for k in ("min_intron_bp", "max_intron_bp") if k in limits}
    if not declared:
        src.set_check("content", "detection_limits", "not_declared")
        return
    if lengths.empty:
        src.set_check("content", "detection_limits", "not_applicable", detail="no observations")
        return
    low, high = int(lengths.min()), int(lengths.max())
    beyond = ("max_intron_bp" in declared and high > declared["max_intron_bp"]) or (
        "min_intron_bp" in declared and low < declared["min_intron_bp"])
    src.set_check("content", "detection_limits", "warn" if beyond else "pass", f"intron length {low}-{high}",
                  "; ".join(f"{k}={v}" for k, v in declared.items()),
                  "observations outside the declared limits of the generating run" if beyond
                  else "observed lengths inside the declared limits (descriptive; nothing filtered)")
    if beyond:
        src.content_limitations.append("beyond_declared_detection_limits")


def _read_one(src, module, assembly: Assembly | None, label: str) -> SourceRead:
    src.content_reader = label
    try:
        parsed = module.parse(src.declared.path)
    except module.ReadError as error:
        _fail(src, str(error), label)
        return SourceRead()
    obs = parsed.observations
    content_reason, counts = module.content_outcomes(obs)
    placed = compatibility.place(src.id, src.record, src.declared.manifest_dir, obs["seqname"], obs["start0"],
                                 obs["end"], assembly)

    status = pd.Series("accepted", index=obs.index, dtype=object)
    reason = pd.Series("", index=obs.index, dtype=object)
    unresolved = placed.placement.isin(["not_in_assembly", "not_checked"])
    status[unresolved] = "unresolved"
    reason[placed.placement == "not_in_assembly"] = "sequence_not_in_assembly"
    reason[placed.placement == "not_checked"] = "assembly_not_checked"
    bad_place = placed.placement.isin(_PLACEMENT_REJECTED)
    status[bad_place] = "rejected"
    reason[bad_place] = placed.placement[bad_place]
    content_bad = content_reason != ""
    status[content_bad] = "rejected"
    reason[content_bad] = content_reason[content_bad]  # a content rule takes precedence; placement stays in its column

    n_invalid, n_valid = len(parsed.invalid), len(obs)
    src.records_read = parsed.lines
    src.records_valid, src.records_invalid = n_valid, n_invalid
    src.records_accepted = int((status == "accepted").sum())
    src.records_rejected = int((status == "rejected").sum()) + n_invalid
    src.records_unresolved = int((status == "unresolved").sum())
    assert src.records_read == src.records_accepted + src.records_rejected + src.records_unresolved
    src.content_sha256 = parsed.content_sha256
    src.assembly_compatibility, src.assembly_identity_basis = placed.level, placed.basis
    src.content_limitations = []

    # -- content checks (replace the registration's not_performed rows) ------------------
    src.set_check("content", "parse", "pass", f"{parsed.compression}; {parsed.lines} lines",
                  detail=f"read by {label}")
    if parsed.lines == 0:
        src.set_check("content", "record_count", "warn", 0, ">0",
                      "no records: an empty file cannot tell a failed run from a run without observations")
        src.content_limitations.append("no_observations")
    else:
        src.set_check("content", "record_count", "pass" if not n_invalid else "warn",
                      f"{parsed.lines} lines: {n_valid} valid, {n_invalid} invalid")
    if n_invalid:
        reasons = parsed.invalid["reason"].str.split(";").explode().value_counts()
        src.set_check("content", "field_values", "warn", f"{n_invalid} invalid lines",
                      detail="; ".join(f"{k} {v}" for k, v in sorted(reasons.items())) + " (kept in the invalid-record table)")
        src.content_limitations.append("invalid_records")
    else:
        src.set_check("content", "field_values", "pass" if parsed.lines else "not_applicable",
                      detail="nine fields: integers, codes and coordinates valid" if parsed.lines else "no records")
    if parsed.final_newline is False:
        src.set_check("content", "final_newline", "warn", "missing", detail="the last line is not terminated: the file may be truncated")
        src.content_limitations.append("final_newline_missing")
    else:
        src.set_check("content", "final_newline", "pass" if parsed.final_newline else "not_applicable")
    n_dup = counts["duplicate_exact"] + counts["duplicate_conflicting"]
    if n_valid:
        src.set_check("content", "duplicate_records", "warn" if n_dup else "pass",
                      f"{counts['duplicate_exact']} exact copies rejected; {counts['duplicate_conflicting']} conflicting records rejected",
                      "0", "duplicate junctions are never summed" if n_dup else "")
    else:
        src.set_check("content", "duplicate_records", "not_applicable", detail="no observations")
    if n_dup:
        src.content_limitations.append("duplicate_records")
    if hasattr(module, "MOTIF_STRAND"):
        n_inc = counts.get("motif_strand_inconsistent", 0)
        if n_valid:
            src.set_check("content", "motif_strand_consistency", "warn" if n_inc else "pass",
                          f"{n_inc} canonical-motif observations with strand 0 or the other strand", "0",
                          "strand kept as reported; undefined strand is never assigned to both strands")
        else:
            src.set_check("content", "motif_strand_consistency", "not_applicable", detail="no observations")
        if n_inc:
            src.content_limitations.append("motif_strand_inconsistent")
    convention = src.record.get("coordinate_convention", "format_default")
    src.set_check("content", "coordinate_convention", "pass", "one_based_inclusive_intron",
                  module.COORDINATE_CONVENTION if convention == "format_default" else convention,
                  "held zero-based half-open internally (start0 = start - 1); written one-based inclusive")
    _detection_limits(src, obs["end"] - obs["start0"])
    src.set_check("content", "content_digest", "pass", parsed.content_sha256,
                  detail=f"{module.CANONICAL_HEADER}: independent of compression, line order and line endings; "
                         "the file SHA-256 is kept separately")

    # -- assembly checks ------------------------------------------------------------------
    for c in list(src.checks):  # the registration's declaration-only row now has a content counterpart
        if (c.stage, c.check) == ("assembly", "declared_fasta_sha256") and c.result in ("pass", "warn"):
            src.set_check("assembly", c.check, c.result, c.observed, c.expected,
                          c.detail.replace("content compatibility not checked",
                                           "content compatibility: see assembly_compatibility"))
    for check, result, observed, expected, detail in placed.checks:
        src.set_check("assembly", check, result, observed, expected, detail)
    src.content_limitations += placed.limitations

    # -- state and usability --------------------------------------------------------------
    src.processing_state = "read" if placed.level == "not_checked" else "compatibility_checked"
    if n_valid == 0:
        src.usability = "unusable"
        src.usability_reason = ("empty_file" if src.bytes == 0 else "no_records" if parsed.lines == 0
                                else "no_valid_records")
    elif placed.level == "not_checked":
        src.usability, src.usability_reason = "not_determined", "assembly_compatibility_not_checked"
    elif placed.level == "incompatible":
        src.usability, src.usability_reason = "incompatible", "no_observation_inside_an_assessed_sequence"
    elif src.records_accepted == 0:
        src.usability, src.usability_reason = "unusable", "no_accepted_records"
    else:
        why = []
        if n_invalid:
            why.append("invalid_records")
        if n_dup:
            why.append("duplicate_records")
        if counts.get("motif_strand_inconsistent"):
            why.append("motif_strand_inconsistent")
        if placed.level == "partial":
            why.append("partial_assembly_compatibility")
        if placed.level in ("sequence_dictionary_compatible", "coordinates_compatible"):
            why.append("assembly_identity_not_verified")
        if parsed.final_newline is False:
            why.append("final_newline_missing")
        src.usability = "usable_with_limitations" if why else "usable"
        src.usability_reason = ";".join(why)

    # -- outputs --------------------------------------------------------------------------
    table = module.observation_table(obs)
    table.insert(0, "source_id", src.id)
    table.insert(3, "seqid", placed.seqid.to_numpy())
    table["placement"] = placed.placement.to_numpy()
    table["record_status"] = status.to_numpy()
    table["reason"] = reason.replace("", None).to_numpy()
    invalid = parsed.invalid.copy()
    invalid.insert(0, "source_id", src.id)
    profile = [(src.id, label, *row) for row in module.profile(parsed, counts)]
    for key, value in (("records_read", src.records_read), ("accepted", src.records_accepted),
                       ("rejected", src.records_rejected), ("unresolved", src.records_unresolved)):
        profile.append((src.id, label, "records", key, str(value)))
    outcome_reasons = pd.concat([reason[reason != ""], parsed.invalid["reason"].map(lambda r: "invalid:" + r)])
    for key, value in sorted(outcome_reasons.value_counts().items()):
        profile.append((src.id, label, "record_reason", key, str(int(value))))
    profile.append((src.id, label, "assembly", "compatibility", placed.level))
    if placed.sequences is not None:
        for key, value in sorted(placed.sequences["search_status"].value_counts().items()):
            profile.append((src.id, label, "sequence_search_status", key, str(int(value))))
    return SourceRead(table, invalid, placed.sequences, profile)


def read(reg, assembly: Assembly | None, labels: dict[str, str]) -> Reading:
    """Read every registered source that has a reader; ``labels``: format -> implementation label."""
    out = Reading(by_source={}, readers={}, errors={}, assembly_checked=assembly is not None)
    for src in reg.sources:
        fmt = src.declared.format
        if src.registration_status != "registered" or not has_reader(fmt):
            continue
        label = labels.get(fmt, fmt)
        out.readers[fmt] = label
        try:
            out.by_source[src.id] = _read_one(src, READERS[fmt], assembly, label)
        except Exception as error:  # noqa: BLE001 - one source never stops the others or the assessment
            out.errors[src.id] = traceback.format_exc()
            _fail(src, f"reader_error:{type(error).__name__}: {error}"[:300], label)
            out.by_source[src.id] = SourceRead()
    _content_duplicates(reg, out)
    for src in reg.sources:
        if src.id in out.by_source:
            src.refresh_limitations()
            src.sort_checks()
    return out


def _content_duplicates(reg, out: Reading) -> None:
    """Sources with identical normalised content (e.g. a plain and a gzip copy): flagged, never merged here.

    File-level duplicates are found at registration (duplicate_of, material group);
    this catches the same records in different files. The first source by id is
    the reference; a later support assessment must count them once.
    """
    groups: dict[str, list] = {}
    for src in reg.sources:
        if src.id in out.by_source and src.processing_state != "read_failed" and src.records_valid:
            groups.setdefault(src.content_sha256, []).append(src)
    for members in groups.values():
        first = members[0]
        # identical files are already registration duplicates (duplicate_of): not flagged twice
        others = [m for m in members[1:] if m.duplicate_of != first.id and not (m.duplicate_of and m.duplicate_of == first.duplicate_of)]
        for src in members:
            if src is first:
                src.set_check("content", "duplicate_normalised_content", "warn" if others else "pass",
                              ";".join(m.id for m in others),
                              detail="the same normalised records as the listed sources (files differ)" if others else "")
            elif src in others:
                src.set_check("content", "duplicate_normalised_content", "warn", first.id,
                              detail="the same normalised records as another source (files differ): count once")
                src.content_limitations.append("duplicate_normalised_content")
            else:
                src.set_check("content", "duplicate_normalised_content", "not_applicable", src.duplicate_of,
                              detail="identical file: registration duplicate_content (duplicate_of)")


def write(reading: Reading, directory: Path) -> dict[str, str]:
    """Write the observation, invalid-record, sequence and profile tables; {relative file: schema}."""
    directory = Path(directory)
    written: list[str] = []
    if not reading.readers:
        return {}
    profiles = [row for r in reading.by_source.values() for row in r.profile]
    contract.write_tsv(directory / "source_profiles.tsv", pd.DataFrame(profiles, columns=PROFILE_COLUMNS),
                       PROFILE_COLUMNS)
    written.append("evidence/source_profiles.tsv")
    if reading.assembly_checked:
        frames = [r.sequences for r in reading.by_source.values() if r.sequences is not None]
        seqs = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=compatibility.SEQUENCE_COLUMNS)
        contract.write_tsv(directory / "sequence_compatibility.tsv.gz", seqs, compatibility.SEQUENCE_COLUMNS)
        written.append("evidence/sequence_compatibility.tsv.gz")
    for fmt in sorted(reading.readers):
        module = READERS[fmt]
        columns = ["source_id", *module.OUTPUT_COLUMNS[:2], "seqid", *module.OUTPUT_COLUMNS[2:], "placement",
                   "record_status", "reason"]
        frames = [r.observations for r in reading.by_source.values() if r.observations is not None
                  and r.observations.shape[1]]
        obs = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=columns)
        obs = obs.sort_values(["source_id", *module.SORT_COLUMNS], kind="mergesort")
        contract.write_tsv(directory / "observations" / f"{fmt}.tsv.gz", obs, columns)
        invalid_frames = [r.invalid for r in reading.by_source.values() if r.invalid is not None]
        invalid = pd.concat(invalid_frames, ignore_index=True) if invalid_frames else pd.DataFrame(columns=INVALID_COLUMNS)
        invalid = invalid.sort_values(["source_id", "line"], kind="mergesort")
        contract.write_tsv(directory / "observations" / f"{fmt}.invalid.tsv", invalid, INVALID_COLUMNS)
        written += [f"evidence/observations/{fmt}.tsv.gz", f"evidence/observations/{fmt}.invalid.tsv"]
    return {rel: FILE_SCHEMAS[rel] for rel in written}


def summary(reg, reading: Reading | None) -> dict:
    """Run-level reading record for manifest.json (counts only; no support value)."""
    if reading is None or not reading.readers:
        return {"performed": False}
    read_sources = [s for s in reg.sources if s.id in reading.by_source]

    def count(values):
        return dict(sorted(pd.Series(values, dtype=object).value_counts().items())) if values else {}

    return {
        "performed": True,
        "assembly_checked": reading.assembly_checked,
        "sources_read": len(read_sources),
        "read_failed": sorted(s.id for s in read_sources if s.processing_state == "read_failed"),
        "processing_state": count([s.processing_state for s in read_sources]),
        "usability": count([s.usability for s in read_sources]),
        "assembly_compatibility": count([s.assembly_compatibility for s in read_sources if s.assembly_compatibility]),
        "records": {k: int(sum(getattr(s, f"records_{k}") or 0 for s in read_sources))
                    for k in ("read", "valid", "invalid", "accepted", "rejected", "unresolved")},
        "readers": dict(sorted(reading.readers.items())),
        "reader_errors": sorted(reading.errors),
    }
