"""
Per-transcript structure derived from the shared model (no metric values here).

Used by composition (G02), validity (G03) and gap diagnostics (G06) so that they
agree on what an exon gap, a CDS gap and a UTR interval are:

    exon gaps     consecutive exons of one transcript in genomic order with
                  next.Start > previous furthest End (a positive gap)
    exon overlaps next.Start < previous furthest End; adjacency: equal
    CDS gaps      the same over CDS segments
    coding span   CDS segments plus GTF start_codon / stop_codon features, so
                  a stop codon outside the CDS is never counted as UTR
    UTRs          annotated UTR features when a transcript has any; otherwise
                  exon parts outside the coding span (inferred); none for
                  transcripts without exon records (CDS-only)
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ensembl.genes.annotation_qc.assessment.model import AnnotationModel


def intervals_gaps(intervals: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    (gaps, contacts) between consecutive intervals of each transcript.

    gaps:     transcript_id, seqid, Strand, gap_start, gap_end (zero-based half-open),
              upstream_end_rank (0-based index of the interval before the gap)
    contacts: transcript_id, seqid, Start, End, kind ("overlap" | "adjacent")
    """
    if intervals.empty:
        empty = pd.DataFrame(
            columns=["transcript_id", "seqid", "Strand", "gap_start", "gap_end", "upstream_end_rank"]
        )
        return empty, pd.DataFrame(columns=["transcript_id", "seqid", "Start", "End", "kind"])
    df = intervals[["transcript_id", "seqid", "Strand", "Start", "End"]].sort_values(
        ["transcript_id", "Start", "End"], kind="stable"
    )
    df = df.reset_index(drop=True)
    df["furthest"] = df.groupby("transcript_id")["End"].cummax()
    df["previous"] = df.groupby("transcript_id")["furthest"].shift(1)
    df["rank"] = df.groupby("transcript_id").cumcount()
    has_prev = df["previous"].notna()
    gap = has_prev & (df["Start"] > df["previous"])
    gaps = pd.DataFrame(
        {
            "transcript_id": df.loc[gap, "transcript_id"],
            "seqid": df.loc[gap, "seqid"],
            "Strand": df.loc[gap, "Strand"],
            "gap_start": df.loc[gap, "previous"].astype("int64"),
            "gap_end": df.loc[gap, "Start"].astype("int64"),
            "upstream_end_rank": df.loc[gap, "rank"] - 1,
        }
    ).reset_index(drop=True)
    overlap = has_prev & (df["Start"] < df["previous"])
    adjacent = has_prev & (df["Start"] == df["previous"])
    contacts = pd.concat(
        [
            df.loc[overlap, ["transcript_id", "seqid", "Start", "End"]].assign(kind="overlap"),
            df.loc[adjacent, ["transcript_id", "seqid", "Start", "End"]].assign(kind="adjacent"),
        ]
    ).reset_index(drop=True)
    return gaps, contacts


def coding_spans(model: AnnotationModel) -> pd.DataFrame:
    """transcript_id -> coding_start, coding_end (CDS plus start/stop codon features)."""
    parts = [model.cds[["transcript_id", "Start", "End"]]]
    codons = model.extras[model.extras["kind"].isin(["start_codon", "stop_codon"])]
    if not codons.empty:
        parts.append(codons[["transcript_id", "Start", "End"]])
    both = pd.concat(parts)
    both = both[both["transcript_id"].isin(set(model.cds["transcript_id"]))]
    return both.groupby("transcript_id").agg(coding_start=("Start", "min"), coding_end=("End", "max"))


def utr_intervals(model: AnnotationModel) -> pd.DataFrame:
    """
    UTR intervals of coding transcripts with exon records.

    Columns: transcript_id, seqid, Strand, Start, End, side ("5" | "3"), source
    ("annotated" | "inferred_exon_minus_cds").
    """
    columns = ["transcript_id", "seqid", "Strand", "Start", "End", "side", "source"]
    tx = model.transcripts
    eligible = tx.loc[tx["annotation_type"] == "full", ["transcript_id", "Strand"]]
    if eligible.empty:
        return pd.DataFrame(columns=columns)
    spans = coding_spans(model)
    strand = eligible.set_index("transcript_id")["Strand"]
    extras = model.extras
    annotated = extras[
        extras["kind"].isin(["utr5", "utr3", "utr"]) & extras["transcript_id"].isin(strand.index)
    ].copy()
    with_annotated = set(annotated["transcript_id"])
    frames = []
    if not annotated.empty:
        span = spans.reindex(annotated["transcript_id"])
        left = annotated["End"].to_numpy() <= span["coding_start"].to_numpy()
        plus = annotated["Strand"].to_numpy() == "+"
        side_from_position = np.where(left == plus, "5", "3")
        annotated["side"] = np.select(
            [annotated["kind"] == "utr5", annotated["kind"] == "utr3"],
            ["5", "3"],
            default=side_from_position,
        )
        annotated["source"] = "annotated"
        frames.append(annotated[columns])
    exons = model.exons[
        model.exons["transcript_id"].isin(strand.index)
        & ~model.exons["transcript_id"].isin(with_annotated)
        & ~model.exons["inferred"]
    ]
    if not exons.empty:
        span = spans.reindex(exons["transcript_id"])
        cs, ce = span["coding_start"].to_numpy(), span["coding_end"].to_numpy()
        s, e = exons["Start"].to_numpy(), exons["End"].to_numpy()
        plus = exons["Strand"].to_numpy() == "+"
        for side_left, start, end in (
            (True, s, np.minimum(e, cs)),
            (False, np.maximum(s, ce), e),
        ):
            keep = end > start
            side = np.where(plus == side_left, "5", "3")
            frames.append(
                pd.DataFrame(
                    {
                        "transcript_id": exons["transcript_id"].to_numpy()[keep],
                        "seqid": exons["seqid"].to_numpy()[keep],
                        "Strand": exons["Strand"].to_numpy()[keep],
                        "Start": start[keep],
                        "End": end[keep],
                        "side": side[keep],
                        "source": "inferred_exon_minus_cds",
                    }
                )
            )
    if not frames:
        return pd.DataFrame(columns=columns)
    return pd.concat(frames, ignore_index=True)


def per_transcript(model: AnnotationModel) -> pd.DataFrame:
    """Counts and spliced lengths per transcript (index transcript_id)."""
    tx = model.transcripts.set_index("transcript_id")
    out = pd.DataFrame(index=tx.index)
    exons = model.exons.assign(length=model.exons["End"] - model.exons["Start"])
    cds = model.cds.assign(length=model.cds["End"] - model.cds["Start"])
    out["exon_count"] = exons.groupby("transcript_id").size().reindex(out.index).fillna(0).astype("int64")
    out["spliced_length"] = exons.groupby("transcript_id")["length"].sum().reindex(out.index).fillna(0).astype("int64")
    out["cds_segment_count"] = cds.groupby("transcript_id").size().reindex(out.index).fillna(0).astype("int64")
    out["cds_length"] = cds.groupby("transcript_id")["length"].sum().reindex(out.index).fillna(0).astype("int64")
    return out
