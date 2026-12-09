"""
Reader for STAR splice-junction tables (SJ.out.tab), format star_sj.

STAR writes one tab-separated line per collapsed junction, nine columns
(STAR manual, "Splice junctions"):

    1 seqname             sequence region name, as in the STAR genome index
    2 first intron base   1-based
    3 last intron base    1-based (inclusive)
    4 strand              0 undefined, 1 +, 2 -
    5 intron motif        0 non-canonical, 1 GT/AG, 2 CT/AC, 3 GC/AG, 4 CT/GC, 5 AT/AC, 6 GT/AT
    6 annotated           0 unannotated, 1 annotated in the splice-junction database (in two-pass
                          mode: also every junction found in pass 1, so it is NOT independent of
                          the reads)
    7 unique reads        uniquely mapping reads crossing the junction
    8 multimapping reads  multi-mapping reads crossing the junction
    9 maximum overhang    maximum spliced-alignment overhang

STAR derives the strand from the motif: odd canonical motifs are on +, even
ones on -, and a non-canonical junction has strand 0 (undefined) unless the
aligner had other information. The strand is kept exactly as reported:
undefined stays undefined ('.') and is never assigned to both strands.

This module only parses and validates the file. It applies no read-count,
overhang or motif threshold, never sums or merges observations, and knows
nothing about the assembly (compatibility.py) or the annotation.

Coordinates: STAR columns 2-3 (1-based, inclusive intron) are held internally
zero-based half-open (start0 = column 2 - 1, end = column 3), the convention of
assessment/model.py; output tables write them one-based inclusive again, so the
written start/end equal STAR's columns 2-3.

Per line, one outcome:
  invalid       the line is not a STAR record (column count, a non-integer or
                negative value, start < 1, end < start, unknown strand / motif /
                annotated code, empty or blank seqname, not UTF-8, blank line).
                Kept in the invalid table with every reason and the SHA-256 of
                the raw line.
  observation   all nine fields valid. Observation-level content outcomes are
                set later by duplicates() and motif_strand():
                  duplicate_exact        the same nine fields on several lines:
                                         the lowest line is kept, the other
                                         copies are rejected (never summed)
                  duplicate_conflicting  one junction (seqname, start, end) on
                                         several lines with different values:
                                         every copy is rejected (never summed)
                  motif_strand_inconsistent  a canonical motif with strand 0 or
                                         the opposite strand

content_sha256 (canonical_digest) identifies the normalised content,
independently of compression, line order and line endings:
    SHA-256 of "star_sj_canonical/1\\n" followed by the sorted lines
      seqname TAB start TAB end TAB strand_code TAB motif TAB annotated TAB unique TAB multi TAB overhang
    (one per valid observation, integers in canonical decimal form, start/end
    one-based inclusive as written by STAR) and
      "#invalid" TAB SHA-256 of the raw line (without its line terminator)
    (one per invalid line), each terminated by LF. Exact duplicate lines count
    as many times as they occur. It can be recomputed from the written
    observation and invalid tables.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import re
import zlib
from dataclasses import dataclass, field

import pandas as pd

FORMAT = "star_sj"
READER_ID = "star_sj/1"
CANONICAL_HEADER = "star_sj_canonical/1"
FIELD_NAMES = ("seqname", "start", "end", "strand_code", "motif_code", "star_annotated",
               "unique_reads", "multimapping_reads", "max_overhang")
STRAND = {0: ".", 1: "+", 2: "-"}
MOTIF = {0: "non_canonical", 1: "GT/AG", 2: "CT/AC", 3: "GC/AG", 4: "CT/GC", 5: "AT/AC", 6: "GT/AT"}
MOTIF_STRAND = {1: 1, 2: 2, 3: 1, 4: 2, 5: 1, 6: 2}  # canonical motif -> the strand STAR derives from it
COORDINATE_CONVENTION = "one_based_inclusive_intron"
EXCERPT = 200
_INTEGER = re.compile(rb"[0-9]+\Z")
_NEGATIVE = re.compile(rb"-[0-9]+\Z")
_MAGIC = ((b"\x1f\x8b", "gzip"), (b"BZh", "bzip2"), (b"\xfd7zXZ\x00", "xz"), (b"\x28\xb5\x2f\xfd", "zstd"))
SUPPORTED_COMPRESSION = ("plain", "gzip")  # gzip includes BGZF

# internal frame: one row per valid observation (start0 zero-based, end exclusive)
OBS_COLUMNS = ["line", "seqname", "start0", "end", "strand_code", "motif_code", "star_annotated",
               "unique_reads", "multimapping_reads", "max_overhang"]
INVALID_COLUMNS = ["line", "reason", "n_fields", "raw_sha256", "raw_excerpt"]
# written observation columns (reading.py adds source_id, seqid, placement, record_status, reason)
OUTPUT_COLUMNS = ["line", "seqname", "start", "end", "strand", "strand_code", "motif_code", "motif", "star_annotated",
                  "unique_reads", "multimapping_reads", "max_overhang", "intron_length"]
SORT_COLUMNS = ["seqname", "start", "end", "line"]


class ReadError(Exception):
    """The file could not be read as a whole (unsupported or corrupt compression, I/O error)."""


@dataclass
class Parsed:
    compression: str
    lines: int = 0  # content lines (every line of the file, blank ones included)
    final_newline: bool | None = None  # None: no lines
    observations: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=OBS_COLUMNS))
    invalid: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=INVALID_COLUMNS))
    content_sha256: str = ""


def compression_of(path: str) -> str:
    with open(path, "rb") as handle:
        head = handle.read(6)
    for magic, kind in _MAGIC:
        if head.startswith(magic):
            return kind
    return "plain"


def _open(path: str, compression: str):
    if compression == "gzip":
        return gzip.open(path, "rb")
    if compression == "plain":
        return io.BufferedReader(open(path, "rb"), buffer_size=1 << 22)
    raise ReadError(f"unsupported_compression:{compression}")


def _check(raw_fields: list[bytes]) -> tuple[tuple | None, list[str]]:
    """(values, reasons): values only if every field is valid."""
    if len(raw_fields) != 9:
        return None, [f"column_count:{len(raw_fields)}"]
    reasons: list[str] = []
    try:
        seqname = raw_fields[0].decode("utf-8")
    except UnicodeDecodeError:
        return None, ["not_utf8"]
    if not seqname or any(ch.isspace() for ch in seqname):
        reasons.append("seqname_invalid")
    numbers = []
    for name, raw in zip(FIELD_NAMES[1:], raw_fields[1:]):
        if _INTEGER.match(raw):
            numbers.append(int(raw))
        else:
            reasons.append(("negative:" if _NEGATIVE.match(raw) else "non_integer:") + name)
            numbers.append(None)
    start, end, strand, motif, annotated = numbers[:5]
    if start is not None and start < 1:
        reasons.append("start_below_one")
    if start is not None and end is not None and end < start:
        reasons.append("end_before_start")
    if strand is not None and strand not in STRAND:
        reasons.append("strand_code")
    if motif is not None and motif not in MOTIF:
        reasons.append("motif_code")
    if annotated is not None and annotated not in (0, 1):
        reasons.append("annotated_flag")
    if reasons:
        return None, reasons
    return (seqname, *numbers), []


def parse(path: str) -> Parsed:
    """Read and validate every line. Raises ReadError if the file cannot be read as a whole."""
    compression = compression_of(path)
    out = Parsed(compression=compression)
    rows, invalid, canonical = [], [], []
    try:
        with _open(path, compression) as handle:
            last = b""
            for number, raw in enumerate(handle, 1):
                last = raw
                text = raw.rstrip(b"\n")
                text = text[:-1] if text.endswith(b"\r") else text
                out.lines = number
                if not text.strip():
                    values, reasons = None, ["blank_line"]
                    n_fields = 0
                else:
                    parts = text.split(b"\t")
                    n_fields = len(parts)
                    values, reasons = _check(parts)
                if values is None:
                    digest = hashlib.sha256(text).hexdigest()
                    invalid.append((number, ";".join(reasons), n_fields, digest,
                                    text[:EXCERPT].decode("utf-8", errors="replace")))
                    canonical.append(f"#invalid\t{digest}")
                else:
                    seqname, start, end = values[0], values[1], values[2]
                    rows.append((number, seqname, start - 1, end, *values[3:]))
                    canonical.append("\t".join(str(v) for v in values))
            out.final_newline = last.endswith(b"\n") if out.lines else None
    except ReadError:
        raise
    except (OSError, EOFError, zlib.error, ValueError) as error:
        raise ReadError(f"{type(error).__name__}: {error}"[:200]) from error
    out.observations = pd.DataFrame(rows, columns=OBS_COLUMNS)
    for column in OBS_COLUMNS:
        if column != "seqname":
            out.observations[column] = out.observations[column].astype("int64")
    out.invalid = pd.DataFrame(invalid, columns=INVALID_COLUMNS)
    out.content_sha256 = canonical_digest(canonical)
    return out


def canonical_digest(lines: list[str]) -> str:
    digest = hashlib.sha256((CANONICAL_HEADER + "\n").encode())
    for line in sorted(lines):
        digest.update(line.encode("utf-8") + b"\n")
    return digest.hexdigest()


def content_outcomes(obs: pd.DataFrame) -> tuple[pd.Series, dict]:
    """Content-level rejection reason per observation ('' = none) and counts.

    Duplicates are keyed by (seqname, start, end): STAR writes one line per
    junction, and the strand and motif follow from the sequence. Exact copies
    keep the lowest line; conflicting copies are all rejected. Nothing is summed.
    """
    reason = pd.Series("", index=obs.index, dtype=object)
    counts = {"duplicate_exact": 0, "duplicate_conflicting": 0, "motif_strand_inconsistent": 0,
              "duplicated_junctions": 0}
    if obs.empty:
        return reason, counts
    key = ["seqname", "start0", "end"]
    dup = obs.duplicated(key, keep=False)
    if dup.any():
        values = [c for c in OBS_COLUMNS if c != "line"]
        group = obs[dup]
        variants = group.drop_duplicates(values).groupby(key).size()
        conflicting_keys = variants[variants > 1].index
        in_conflict = pd.MultiIndex.from_frame(group[key]).isin(conflicting_keys)
        conflicting = group.index[in_conflict]
        exact = group.index[~in_conflict]
        kept = obs.loc[exact].sort_values("line").drop_duplicates(key, keep="first").index
        reason.loc[conflicting] = "duplicate_conflicting"
        reason.loc[exact.difference(kept)] = "duplicate_exact"
        counts["duplicate_exact"] = int(len(exact.difference(kept)))
        counts["duplicate_conflicting"] = int(len(conflicting))
        counts["duplicated_junctions"] = int(group.drop_duplicates(key).shape[0])
    canonical = obs["motif_code"].map(MOTIF_STRAND)
    inconsistent = canonical.notna() & (canonical != obs["strand_code"]) & (reason == "")
    reason.loc[inconsistent] = "motif_strand_inconsistent"
    counts["motif_strand_inconsistent"] = int(inconsistent.sum())
    return reason, counts


def _quantiles(values: pd.Series) -> dict:
    """Nearest-rank quantiles of integers (no interpolation: deterministic integers)."""
    if values.empty:
        return {}
    ordered = values.sort_values().to_numpy()
    n = len(ordered)

    def rank(per_mille: int) -> int:  # smallest value with at least per_mille/1000 of the values <= it
        return int(ordered[max(1, -(-per_mille * n // 1000)) - 1])

    return {"n": n, "min": int(ordered[0]), "p10": rank(100), "p25": rank(250), "median": rank(500),
            "p75": rank(750), "p90": rank(900), "max": int(ordered[-1]), "sum": int(ordered.sum()),
            "zero": int((ordered == 0).sum())}


def profile(parsed: Parsed, counts: dict) -> list[tuple[str, str, str]]:
    """Source-level description (section, key, value): properties of the file, not of annotation support.

    Distributions are over the valid observations (every parsed line, before
    assembly placement); nothing is thresholded or binned.
    """
    obs = parsed.observations
    out: list[tuple[str, str, str]] = []

    def add(section, key, value):
        out.append((section, str(key), str(value)))

    add("content", "compression", parsed.compression)
    add("content", "lines", parsed.lines)
    add("content", "observations", len(obs))
    add("content", "invalid_lines", len(parsed.invalid))
    add("content", "distinct_junctions", obs.drop_duplicates(["seqname", "start0", "end"]).shape[0] if len(obs) else 0)
    add("content", "distinct_junctions_with_strand",
        obs.drop_duplicates(["seqname", "start0", "end", "strand_code"]).shape[0] if len(obs) else 0)
    for key in ("duplicate_exact", "duplicate_conflicting", "duplicated_junctions", "motif_strand_inconsistent"):
        add("content", key, counts.get(key, 0))
    add("content", "sequence_regions_observed", obs["seqname"].nunique())
    add("content", "zero_read_observations",
        int(((obs["unique_reads"] == 0) & (obs["multimapping_reads"] == 0)).sum()) if len(obs) else 0)
    add("content", "multimapping_only_observations",
        int(((obs["unique_reads"] == 0) & (obs["multimapping_reads"] > 0)).sum()) if len(obs) else 0)
    for code, symbol in STRAND.items():
        add("strand", symbol, int((obs["strand_code"] == code).sum()))
    for code, name in MOTIF.items():
        add("motif", f"{code}:{name}", int((obs["motif_code"] == code).sum()))
    for flag in (0, 1):
        add("star_annotated", flag, int((obs["star_annotated"] == flag).sum()))
    length = obs["end"] - obs["start0"]
    for section, series in (("unique_reads", obs["unique_reads"]), ("multimapping_reads", obs["multimapping_reads"]),
                            ("max_overhang", obs["max_overhang"]), ("intron_length", length)):
        for key, value in _quantiles(series).items():
            add(section, key, value)
    for reason, n in sorted(parsed.invalid["reason"].str.split(";").explode().value_counts().items()) \
            if len(parsed.invalid) else []:
        add("invalid_reason", reason, int(n))
    per_seq = obs.groupby("seqname").size() if len(obs) else pd.Series(dtype=int)
    for name, n in sorted(per_seq.items()):
        add("sequence_region", name, int(n))
    return out


def observation_table(obs: pd.DataFrame) -> pd.DataFrame:
    """Every valid observation with all nine STAR fields, one-based inclusive (start/end = STAR columns 2-3)."""
    return pd.DataFrame({
        "line": obs["line"].to_numpy(),
        "seqname": obs["seqname"].to_numpy(),
        "start": (obs["start0"] + 1).to_numpy(),
        "end": obs["end"].to_numpy(),
        "strand": obs["strand_code"].map(STRAND).to_numpy(),
        "strand_code": obs["strand_code"].to_numpy(),
        "motif_code": obs["motif_code"].to_numpy(),
        "motif": obs["motif_code"].map(MOTIF).to_numpy(),
        "star_annotated": obs["star_annotated"].to_numpy(),
        "unique_reads": obs["unique_reads"].to_numpy(),
        "multimapping_reads": obs["multimapping_reads"].to_numpy(),
        "max_overhang": obs["max_overhang"].to_numpy(),
        "intron_length": (obs["end"] - obs["start0"]).to_numpy(),
    }, columns=OUTPUT_COLUMNS)
