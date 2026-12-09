"""
Content-level compatibility of coordinate evidence with the assessed assembly.

Generic over coordinate formats: a reader supplies observations with an
evidence sequence name and an interval (zero-based half-open internally); this
module places each one on the assessed FASTA and decides, per source, what kind
of compatibility has been established. It never changes a declaration and
never discards an observation: every one gets a placement and stays in the
output.

Inputs:
  the assessed FASTA       name, file SHA-256, sequence lengths (the FASTA pass
                           of the assessment) and, only when a source declares
                           sequence digests, the MD5 of each upper-cased sequence
  assembly.seqname_map     optional: evidence seqname -> FASTA seqname, the
                           format of --seqname-map (two columns, TSV or CSV,
                           '#' comments); names absent from the map are used
                           as written, as for the annotation
  assembly.sequence_digests optional TSV: name, length, md5 (md5 may be empty:
                           a sequence dictionary of names and lengths only)
  assembly.fasta.sha256    declared FASTA of the evidence's alignment
  detection_limits.sequences_searched  optional: sequences the generating run
                           searched (evidence names)

Placement of one observation:
  in_bounds                 the sequence is in the FASTA and 0 <= start0 < end <= length
  out_of_bounds             the sequence is in the FASTA, the interval is not inside it
  not_in_assembly           the (mapped) sequence name is not in the FASTA
  declared_sequence_differs the source declares a length or MD5 for the sequence
                            that differs from the assessed FASTA
  not_checked               no FASTA available (evidence check without --genome)

Source-level assembly_compatibility (strongest that holds):
  fasta_identity_verified        every observation in bounds, and the declared
                                 FASTA SHA-256 equals the assessed FASTA's
  sequence_identity_verified     every observation in bounds, and every observed
                                 sequence has a declared MD5 equal to the
                                 assessed sequence's
  sequence_dictionary_compatible every observation in bounds, and every observed
                                 sequence has a declared length equal to the
                                 assessed one (names and lengths, no sequence)
  coordinates_compatible         every observation in bounds; nothing else is
                                 established. Coordinates within bounds never
                                 establish sequence identity.
  partial                        some observations in bounds, some not
  incompatible                   observations exist and none is in bounds
  not_applicable                 no observations
  not_checked                    no FASTA

A sample's strain is never used here: compatibility is with the assembly the
evidence was aligned to, recorded separately from the sample (sources.tsv
strain vs assembly_* columns).
"""

from __future__ import annotations

import hashlib
import os
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

IDENTITY_LEVELS = ("fasta_identity_verified", "sequence_identity_verified", "sequence_dictionary_compatible",
                   "coordinates_compatible")
LEVELS = IDENTITY_LEVELS + ("partial", "incompatible", "not_applicable", "not_checked")
SEQUENCE_COLUMNS = ["source_id", "seqid", "evidence_seqname", "in_assembly", "fasta_length", "declared_length",
                    "declared_md5", "observations", "accepted", "rejected", "unresolved", "search_status"]


@dataclass
class Assembly:
    """The assessed FASTA as seen by the compatibility checks."""

    name: str
    sha256: str
    lengths: dict[str, int]
    md5: dict[str, str] | None = None  # upper-cased sequence MD5, only when some source declares digests

    @property
    def names_lengths_sha256(self) -> str:
        text = "".join(f"{n}\t{length}\n" for n, length in sorted(self.lengths.items()))
        return hashlib.sha256(text.encode()).hexdigest()


def sequence_md5(data: bytes) -> str:
    return hashlib.md5(data.upper()).hexdigest()


def read_seqname_map(path: str) -> dict[str, str]:
    """Same format as the assessment's --seqname-map: two columns (TSV or CSV), '#' comments."""
    mapping = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.replace(",", "\t").split("\t")
        if len(parts) < 2:
            raise ValueError(f"{os.path.basename(path)}: expected two columns, got '{line}'")
        mapping[parts[0].strip()] = parts[1].strip()
    return mapping


def read_sequence_digests(path: str) -> dict[str, tuple[int | None, str | None]]:
    """TSV name, length, md5 (header line optional; md5 or length may be empty)."""
    out: dict[str, tuple[int | None, str | None]] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split("\t")]
        if parts[0] == "name":
            continue
        length = int(parts[1]) if len(parts) > 1 and parts[1] else None
        md5 = parts[2].lower() if len(parts) > 2 and parts[2] else None
        out[parts[0]] = (length, md5)
    return out


def _get(record: dict, dotted: str):
    node = record
    for part in dotted.split("."):
        node = node.get(part) if isinstance(node, dict) else None
    return node


def _aux(record: dict, dotted: str, manifest_dir: str) -> str | None:
    value = _get(record, dotted)
    if not value:
        return None
    path = Path(os.path.expanduser(value))
    return os.path.normpath(str(path if path.is_absolute() else Path(manifest_dir) / path))


def needs_md5(record: dict) -> bool:
    return bool(_get(record, "assembly.sequence_digests"))


@dataclass
class Result:
    placement: pd.Series
    seqid: pd.Series
    level: str
    basis: str
    sequences: pd.DataFrame | None
    checks: list[tuple] = field(default_factory=list)  # (check, result, observed, expected, detail)
    limitations: list[str] = field(default_factory=list)


def place(source_id: str, record: dict, manifest_dir: str, seqnames: pd.Series, start0: pd.Series,
          end: pd.Series, assembly: Assembly | None) -> Result:
    """Placement of every observation and the source-level verdict."""
    checks: list[tuple] = []
    limitations: list[str] = []
    n = len(seqnames)
    if assembly is None:
        why = "no FASTA supplied: sequence names and coordinates not compared"
        for check in ("seqname_map", "sequence_names", "coordinate_bounds", "sequence_digests", "assembly_compatibility"):
            checks.append((check, "not_performed", "", "", why))
        return Result(pd.Series("not_checked", index=seqnames.index, dtype=object),
                      pd.Series(None, index=seqnames.index, dtype=object), "not_checked", "", None, checks, limitations)

    # -- sequence-name mapping -----------------------------------------------------------
    mapping: dict[str, str] = {}
    map_path = _aux(record, "assembly.seqname_map", manifest_dir)
    if map_path is None:
        checks.append(("seqname_map", "not_declared", "", "", "evidence names used as written"))
    else:
        try:
            mapping = read_seqname_map(map_path)
            observed = set(seqnames.unique())
            used = sorted(observed & set(mapping))
            targets = [mapping[name] for name in used]
            collide = len(set(targets)) < len(targets)
            checks.append(("seqname_map", "warn" if collide else "pass", f"{len(used)} of {len(observed)} observed names mapped",
                           f"{len(mapping)} entries",
                           "several evidence names map to one FASTA sequence" if collide else "applied as declared"))
            if collide:
                limitations.append("seqname_map_collision")
        except (OSError, ValueError) as error:
            checks.append(("seqname_map", "fail", "", "", f"declared map unreadable ({type(error).__name__}); names used as written"))
            limitations.append("seqname_map_unreadable")
    unique_names = pd.Series(seqnames.unique())
    resolved = {name: mapping.get(name, name) for name in unique_names}

    # -- declared sequence digests -------------------------------------------------------
    digests: dict[str, tuple[int | None, str | None]] | None = None
    digest_path = _aux(record, "assembly.sequence_digests", manifest_dir)
    if digest_path is not None:
        try:
            digests = read_sequence_digests(digest_path)
        except (OSError, ValueError, IndexError) as error:
            checks.append(("sequence_digests", "fail", "", "", f"declared digests unreadable ({type(error).__name__})"))
            limitations.append("sequence_digests_unreadable")
    differs: set[str] = set()  # evidence names whose declared length/MD5 contradicts the FASTA
    md5_ok: set[str] = set()
    length_ok: set[str] = set()
    if digests is not None:
        compared = mismatched = 0
        for evname, (length, md5) in digests.items():
            fasta_name = mapping.get(evname, evname)
            if fasta_name not in assembly.lengths:
                continue
            compared += 1
            bad = length is not None and length != assembly.lengths[fasta_name]
            if md5 is not None and assembly.md5 is not None:
                bad = bad or md5 != assembly.md5.get(fasta_name)
                if not bad:
                    md5_ok.add(evname)
            if length is not None and not bad:
                length_ok.add(evname)
            if bad:
                differs.add(evname)
                mismatched += 1
        missing = sum(mapping.get(e, e) not in assembly.lengths for e in digests)
        checks.append(("sequence_digests", "fail" if mismatched else ("warn" if missing else "pass"),
                       f"{compared - mismatched} of {compared} declared sequences agree; {missing} declared not in FASTA",
                       f"{len(digests)} declared",
                       "declared length or MD5 differs from the assessed sequence: observations on it are rejected"
                       if mismatched else "declared names, lengths and MD5 compared with the assessed FASTA"))
    elif digest_path is None:
        checks.append(("sequence_digests", "not_declared", "", "", ""))

    # -- placement -----------------------------------------------------------------------
    seqid = seqnames.map(resolved)
    in_fasta = seqid.isin(assembly.lengths.keys())
    lengths = seqid.map(assembly.lengths)
    inside = in_fasta & (start0 >= 0) & (end <= lengths.fillna(-1)) & (start0 < end)
    placement = pd.Series("in_bounds", index=seqnames.index, dtype=object)
    placement[in_fasta & ~inside] = "out_of_bounds"
    placement[~in_fasta] = "not_in_assembly"
    placement[seqnames.isin(differs)] = "declared_sequence_differs"
    seqid = seqid.where(in_fasta, None)

    observed_names = set(unique_names)
    unresolved_names = sorted(name for name in observed_names if resolved[name] not in assembly.lengths)
    if not n:
        checks.append(("sequence_names", "not_applicable", "", "", "no observations"))
        checks.append(("coordinate_bounds", "not_applicable", "", "", "no observations"))
    else:
        checks.append(("sequence_names", "pass" if not unresolved_names else ("fail" if len(unresolved_names) == len(observed_names) else "warn"),
                       f"{len(observed_names) - len(unresolved_names)} of {len(observed_names)} observed sequence names in the FASTA",
                       f"{len(assembly.lengths)} FASTA sequences",
                       "" if not unresolved_names else "not in the FASTA (kept, unresolved): " + ", ".join(unresolved_names[:10])
                       + (" …" if len(unresolved_names) > 10 else "")))
        oob = int((placement == "out_of_bounds").sum())
        checks.append(("coordinate_bounds", "pass" if not oob else "fail",
                       f"{oob} of {int(in_fasta.sum())} observations on FASTA sequences outside the sequence", "0",
                       "within bounds; this does not establish sequence identity" if not oob
                       else "observations beyond the sequence end are rejected (kept in the output)"))

    # -- verdict -------------------------------------------------------------------------
    declared_fasta = _get(record, "assembly.fasta.sha256")
    fasta_match = declared_fasta is not None and declared_fasta == assembly.sha256
    if declared_fasta is not None and not fasta_match:
        limitations.append("assembly_declaration_differs")
    n_in = int((placement == "in_bounds").sum())
    observed_in_fasta = {name for name in observed_names if resolved[name] in assembly.lengths}
    if not n:
        level, basis = "not_applicable", "no observations"
    elif n_in == 0:
        level, basis = "incompatible", "no observation is inside an assessed sequence"
    elif n_in < n:
        level, basis = "partial", f"{n_in} of {n} observations inside an assessed sequence"
    elif fasta_match:
        level, basis = "fasta_identity_verified", "declared assembly.fasta.sha256 equals the assessed FASTA"
    elif observed_in_fasta and observed_in_fasta <= md5_ok:
        level, basis = "sequence_identity_verified", "declared MD5 equals the assessed sequence for every observed sequence"
    elif observed_in_fasta and observed_in_fasta <= length_ok:
        level, basis = "sequence_dictionary_compatible", "declared names and lengths equal the assessed FASTA for every observed sequence"
    else:
        level, basis = "coordinates_compatible", "sequence names found and coordinates within bounds; identity not established"
    if fasta_match and n_in < n:
        limitations.append("assembly_declaration_contradicted")
        basis += "; contradicts the declared FASTA identity (the declaration is kept, not overridden)"
    if level == "sequence_dictionary_compatible":
        limitations.append("assembly_matched_by_names_and_lengths")
    if level == "coordinates_compatible":
        limitations.append("assembly_matched_by_coordinates_only")
    result = {"fasta_identity_verified": "pass", "sequence_identity_verified": "pass",
              "sequence_dictionary_compatible": "warn", "coordinates_compatible": "warn", "partial": "warn",
              "incompatible": "fail", "not_applicable": "not_applicable"}[level]
    checks.append(("assembly_compatibility", result, level, "", basis))

    # -- per sequence: observed, searched without observations, not searched, unknown -----
    searched_declared = _get(record, "detection_limits.sequences_searched")
    searched = {mapping.get(s, s) for s in searched_declared} if searched_declared else None
    frame = pd.DataFrame({"seqid": seqid, "evidence_seqname": seqnames, "placement": placement})
    rows = []
    reverse: dict[str, list[str]] = {}
    for name in observed_names:
        reverse.setdefault(resolved[name], []).append(name)
    total = frame.groupby("seqid").size()
    accepted = frame[frame["placement"] == "in_bounds"].groupby("seqid").size()
    rejected = frame[frame["placement"].isin(["out_of_bounds", "declared_sequence_differs"])].groupby("seqid").size()
    unresolved = frame[frame["placement"] == "not_in_assembly"].groupby("evidence_seqname").size()
    for fasta_name in sorted(assembly.lengths):
        n_acc = int(accepted.get(fasta_name, 0))
        if n_acc:
            status = "observed"
        elif searched is not None:
            status = "searched_none_observed" if fasta_name in searched else "not_searched"
        elif fasta_match and n:
            # aligned to this very FASTA and the run produced output: every sequence was in its index.
            # An empty source cannot tell a failed run from a run without observations: unknown.
            status = "searched_none_observed"
        else:
            status = "unknown_none_observed"
        names = sorted(reverse.get(fasta_name, []))
        declared = digests.get(names[0]) if digests and names else (digests.get(fasta_name) if digests else None)
        rows.append({
            "source_id": source_id, "seqid": fasta_name, "evidence_seqname": ";".join(names) or None,
            "in_assembly": "yes", "fasta_length": assembly.lengths[fasta_name],
            "declared_length": declared[0] if declared else None,
            "declared_md5": None if not declared or declared[1] is None else
            ("not_compared" if assembly.md5 is None else ("match" if declared[1] == assembly.md5.get(fasta_name) else "mismatch")),
            "observations": int(total.get(fasta_name, 0)), "accepted": n_acc, "rejected": int(rejected.get(fasta_name, 0)),
            "unresolved": 0, "search_status": status,
        })
    for name in unresolved_names:
        n_obs = int(unresolved.get(name, 0))
        rows.append({
            "source_id": source_id, "seqid": None, "evidence_seqname": name, "in_assembly": "no", "fasta_length": None,
            "declared_length": None, "declared_md5": None, "observations": n_obs, "accepted": 0, "rejected": 0,
            "unresolved": n_obs, "search_status": "observed_not_in_assembly",
        })
    return Result(placement, seqid, level, basis, pd.DataFrame(rows, columns=SEQUENCE_COLUMNS), checks, limitations)
