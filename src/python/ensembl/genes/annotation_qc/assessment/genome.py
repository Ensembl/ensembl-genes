"""
Genome FASTA access for the assessment: one sequential pass, no index files.

The FASTA (plain, gzip or BGZF; detected from content) is read once, sequence by
sequence. For each sequence the composition counts needed by G01 are taken, and
the sequence is handed to the modules that need bases (CDS checks, gap motifs)
while it is in memory. Only one sequence is held at a time, so memory is bounded
by the longest sequence. Nothing is written beside the input (no .fai/.gzi):
source data stay untouched, and no cache is needed for a single pass.
"""

from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterator

_UNAMBIGUOUS = b"ACGTacgt"
_AMBIGUITY = b"RYSWKMBDHVryswkmbdhv"
_VALID = b"ACGTNacgtn" + _AMBIGUITY + b"-*"
_NOT_LOWER_AMBIGUITY = bytes(b for b in range(256) if b not in b"ryswkmbdhv")
_COMPLEMENT = bytes.maketrans(b"ACGTNRYKMBDHVSWacgtnrykmbdhvsw", b"TGCANYRMKVHDBSWtgcanyrmkvhdbsw")


@dataclass
class SequenceStats:
    name: str
    length: int
    a: int
    c: int
    g: int
    t: int
    n: int
    ambiguous: int
    invalid: int
    lower: int
    n_runs: int
    n_run_bases: int
    contig_lengths: list[int]


class Sequence:
    """One FASTA sequence held as bytes; slices are returned upper-case."""

    def __init__(self, name: str, data: bytes):
        self.name = name
        self.data = data

    def __len__(self) -> int:
        return len(self.data)

    def get(self, start: int, end: int, strand: str = "+") -> str:
        """Bases [start, end) zero-based half-open, reverse-complemented on '-'."""
        if start < 0 or end > len(self.data) or start > end:
            raise IndexError(f"{self.name}:{start}-{end} outside 0-{len(self.data)}")
        piece = self.data[start:end].upper()
        if strand == "-":
            piece = piece.translate(_COMPLEMENT)[::-1]
        return piece.decode("ascii", errors="replace")


def _open(path: str):
    with open(path, "rb") as handle:
        compressed = handle.read(2) == b"\x1f\x8b"
    raw = gzip.open(path, "rb") if compressed else open(path, "rb")
    return io.BufferedReader(raw, buffer_size=1 << 22)


def records(path: str) -> Iterator[tuple[str, bytes]]:
    """(name, bases) per sequence in file order; name = first word of the header."""
    seen: set[str] = set()
    name, chunks = None, []
    with _open(path) as handle:
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                header = line[1:].split(maxsplit=1)
                name = header[0].decode() if header else ""
                if name in seen:
                    raise ValueError(f"duplicate FASTA sequence name '{name}' in {path}")
                seen.add(name)
                chunks = []
            elif name is not None:
                chunks.append(line.rstrip(b"\r\n").replace(b" ", b""))
            elif line.strip():
                raise ValueError(f"{path}: sequence data before the first header")
    if name is not None:
        yield name, b"".join(chunks)


def composition(name: str, data: bytes, contig_break_min_n: int) -> SequenceStats:
    counts = {base: data.count(bytes([base])) for base in b"ACGTNacgtn"}
    invalid = len(data.translate(None, _VALID))
    gaps = data.count(b"-") + data.count(b"*")
    pattern = re.compile(rb"[Nn]{%d,}" % contig_break_min_n)
    contig_lengths, n_runs, n_run_bases, previous = [], 0, 0, 0
    for match in pattern.finditer(data):
        n_runs += 1
        n_run_bases += match.end() - match.start()
        if match.start() > previous:
            contig_lengths.append(match.start() - previous)
        previous = match.end()
    if len(data) > previous:
        contig_lengths.append(len(data) - previous)
    return SequenceStats(
        name=name,
        length=len(data),
        a=counts[ord("A")] + counts[ord("a")],
        c=counts[ord("C")] + counts[ord("c")],
        g=counts[ord("G")] + counts[ord("g")],
        t=counts[ord("T")] + counts[ord("t")],
        n=counts[ord("N")] + counts[ord("n")],
        ambiguous=len(data) - sum(counts.values()) - invalid - gaps,
        invalid=invalid,
        lower=sum(counts[b] for b in b"acgtn")
        + len(data.translate(None, _NOT_LOWER_AMBIGUITY)),
        n_runs=n_runs,
        n_run_bases=n_run_bases,
        contig_lengths=contig_lengths,
    )


def scan(
    path: str | Path,
    visitors: list[Callable[[Sequence], None]],
    contig_break_min_n: int = 10,
) -> list[SequenceStats]:
    """Read the FASTA once; per sequence collect composition and call every visitor."""
    stats = []
    for name, data in records(str(path)):
        stats.append(composition(name, data, contig_break_min_n))
        sequence = Sequence(name, data)
        for visit in visitors:
            visit(sequence)
    return stats
