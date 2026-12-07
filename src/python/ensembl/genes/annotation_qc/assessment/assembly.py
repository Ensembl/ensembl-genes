"""
G01 assembly composition: properties of the supplied FASTA.

Values describe the sequences given, which may be a subset of the published
assembly (e.g. chromosomes only); they are never presented as assembly-level
statistics of the accession. Counts come from genome.composition (one pass).
"""

from __future__ import annotations

import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.definitions import bins
from ensembl.genes.annotation_qc.assessment.genome import SequenceStats

MODULE = "assembly"


def nx(lengths: list[int], fraction: float) -> tuple[int, int]:
    """(Nx, Lx): length and rank reaching ``fraction`` of the total, longest first."""
    ordered = sorted(lengths, reverse=True)
    target = fraction * sum(ordered)
    running = 0
    for rank, length in enumerate(ordered, start=1):
        running += length
        if running >= target:
            return length, rank
    return 0, 0


def assess(stats: list[SequenceStats], contig_break_min_n: int) -> contract.ModuleResult:
    result = contract.ModuleResult(MODULE)
    lengths = [s.length for s in stats]
    total = sum(lengths)
    result.value("asm.sequence_count", len(stats), "sequences")
    result.value("asm.total_length", total, "bp")
    result.summary_of("asm.sequence_length", lengths, "bp", bins("seq_length"))
    for pct in (50, 90):
        n, l = nx(lengths, pct / 100)
        result.value(f"asm.sequence_n{pct}", n, "bp")
        result.value(f"asm.sequence_l{pct}", l, "sequences")
    contigs = [c for s in stats for c in s.contig_lengths]
    result.value("asm.contig_count", len(contigs), "contigs")
    result.value("asm.contig_n50", nx(contigs, 0.5)[0], "bp")
    result.value("asm.n_run_count", sum(s.n_runs for s in stats), "runs")

    acgt = sum(s.a + s.c + s.g + s.t for s in stats)
    result.ratio("asm.gc_fraction", sum(s.g + s.c for s in stats), acgt)
    result.ratio("asm.n_fraction", sum(s.n for s in stats), total)
    result.ratio("asm.ambiguous_fraction", sum(s.ambiguous for s in stats), total)
    result.value("asm.invalid_characters", sum(s.invalid for s in stats), "characters")
    lower = sum(s.lower for s in stats)
    if lower:
        result.ratio("asm.soft_masked_fraction", lower, total)
    else:
        result.unavailable(
            "asm.soft_masked_fraction",
            contract.NOT_APPLICABLE,
            "no_lower_case_bases:masking_not_represented",
            "fraction",
        )
    for s in stats:
        if s.invalid:
            result.diagnostic(
                "fasta_invalid_characters",
                "warning",
                seqid=s.name,
                value=s.invalid,
                detail="characters outside IUPAC nucleotide codes",
            )
    result.tables["sequences"] = pd.DataFrame(
        [
            {
                "seqid": s.name,
                "length": s.length,
                "gc_bases": s.g + s.c,
                "acgt_bases": s.a + s.c + s.g + s.t,
                "n_bases": s.n,
                "ambiguous_bases": s.ambiguous,
                "invalid_characters": s.invalid,
                "lower_case_bases": s.lower,
                "n_runs": s.n_runs,
                "n_run_bases": s.n_run_bases,
                "contigs": len(s.contig_lengths),
            }
            for s in stats
        ]
    )
    result.summary = {"contig_break_min_n": contig_break_min_n}
    return result
