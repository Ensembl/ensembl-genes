"""
G06 gaps and splice motifs: what lies between exons and between CDS segments.

No universal length threshold decides what a gap is. A gap is classified by the
annotation structure alone; its length, motif and excised sequence are
observations reported beside the category:

    annotated_intron                gap between two annotated exon records
    suspected_sequence_correction   CDS gap inside one annotated exon, in a
                                    transcript without a documented exception
                                    (e.g. a frameshift correction of the assembly)
    documented_sequence_correction  such a gap in a transcript carrying a
                                    documented exception
    cds_gap_spanning_intron         CDS gap containing an annotated intron and
                                    exonic sequence (untranslated exon parts
                                    between CDS segments)
    unresolved_cds_gap              CDS gap of a CDS-only model: an intron and a
                                    correction cannot be told apart

A CDS gap with the same coordinates as an exon gap is that annotated intron
(separates_cds = true); it is not counted twice.

Per gap (features/gaps.tsv.gz, one row per transcript-level gap): length,
length mod 3, whether it separates exons / CDS segments, whether its ends
coincide with exon junctions, frame relation of CDS gaps (codon_boundary when
the upstream CDS length after the first phase is a multiple of 3), donor and
acceptor dinucleotides in transcript orientation, motif (GT-AG, GC-AG, AT-AC,
other, too_short below 4 bp, unknown for ambiguous bases or no sequence), the
excised sequence (up to 60 bp) and, for 3 bp CDS gaps at a codon boundary
(annotated coding introns included), whether the excised bases are a stop codon
of the sequence's table.

Annotated introns, plausible splice introns and potential sequence corrections.
Several annotations (Ensembl mammals) encode assembly corrections, such as a
skipped base or a skipped in-frame stop codon, as introns between exon records
without any attribute. Structure alone cannot tell these from introns, so they
stay annotated_intron; the observations separate them: an annotated coding
intron with a canonical motif (GT-AG, GC-AG, AT-AC) is a plausible splice
intron, one without (too_short, other) is reported in the diagnostics as
coding_intron_without_splice_motif with its length, frame relation, excised
bases and excised_is_stop. No length threshold is involved.

Short-gap thresholds (default 4, 10, 25, 30, 60 bp) are reporting cut-offs for
gap.short_gap_transcripts only.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.definitions import bins
from ensembl.genes.annotation_qc.assessment.genome import Sequence
from ensembl.genes.annotation_qc.assessment.model import AnnotationModel
from ensembl.genes.annotation_qc.assessment.structure import intervals_gaps
from ensembl.genes.annotation_qc.assessment.validity import ordered_cds
from ensembl.genes.annotation_qc.metrics.pairwise.stop_codons import (
    GENETIC_CODE_STOPS,
    GeneticCodePolicy,
)

MODULE = "gaps"
CATEGORIES = (
    "annotated_intron",
    "suspected_sequence_correction",
    "documented_sequence_correction",
    "cds_gap_spanning_intron",
    "unresolved_cds_gap",
)
NON_INTRON = ("suspected_sequence_correction", "documented_sequence_correction", "unresolved_cds_gap")
MOTIFS = ("GT-AG", "GC-AG", "AT-AC", "other", "too_short", "unknown")
DEFAULT_SHORT_GAP_THRESHOLDS = (4, 10, 25, 30, 60)
EXCISED_MAX = 60
_ACGT = frozenset("ACGT")


def motif(donor: str, acceptor: str, length: int) -> str:
    if length < 4:
        return "too_short"
    if len(donor) < 2 or len(acceptor) < 2 or set(donor + acceptor) - _ACGT:
        return "unknown"
    pair = f"{donor}-{acceptor}"
    return pair if pair in ("GT-AG", "GC-AG", "AT-AC") else "other"


def cds_gaps(cds: pd.DataFrame) -> pd.DataFrame:
    """CDS gaps in transcript order with the upstream CDS length (overlaps skipped)."""
    columns = ["transcript_id", "seqid", "Strand", "gap_start", "gap_end", "upstream_cds", "first_phase"]
    if cds.empty:
        return pd.DataFrame(columns=columns)
    df = ordered_cds(cds)
    nxt = df.groupby("transcript_id").shift(-1)
    has_next = nxt["Start"].notna()
    plus = df["Strand"] != "-"
    start = np.where(plus, df["End"], nxt["End"])
    end = np.where(plus, nxt["Start"], df["Start"])
    first = df.groupby("transcript_id")["phase"].transform("first").astype(str)
    out = pd.DataFrame(
        {
            "transcript_id": df["transcript_id"],
            "seqid": df["seqid"],
            "Strand": df["Strand"],
            "gap_start": start,
            "gap_end": end,
            "upstream_cds": df["upstream"] + df["length"],
            "first_phase": first,
        }
    )[has_next.to_numpy()]
    out = out[out["gap_end"] > out["gap_start"]]
    out["gap_start"] = out["gap_start"].astype("int64")
    out["gap_end"] = out["gap_end"].astype("int64")
    return out.reset_index(drop=True)


def classify(model: AnnotationModel) -> pd.DataFrame:
    """Transcript-level gap table without sequence observations."""
    tx = model.transcripts.set_index("transcript_id")
    explicit = model.exons[~model.exons["inferred"]]
    exon_gaps, _ = intervals_gaps(explicit)
    exon_gaps = exon_gaps.drop(columns="upstream_end_rank")
    cg = cds_gaps(model.cds)

    key = ["transcript_id", "gap_start", "gap_end"]
    coding_introns = exon_gaps.merge(cg, on=key + ["seqid", "Strand"], how="left", indicator=True)
    coding_introns["separates_cds"] = coding_introns["_merge"] == "both"
    introns = coding_introns.drop(columns="_merge").assign(
        category="annotated_intron", separates_exons=True, at_exon_junction=True
    )

    rest = cg.merge(exon_gaps[key], on=key, how="left", indicator=True)
    rest = rest[rest["_merge"] == "left_only"].drop(columns="_merge")
    cds_only = rest["transcript_id"].map(tx["annotation_type"]) == "cds_only"
    documented = rest["transcript_id"].map(tx["documented_exception"]).fillna("") != ""
    if len(rest):
        right = explicit[["transcript_id", "Start", "End"]].sort_values(["Start", "End"])
        right = pd.DataFrame(
            {
                "transcript_id": right["transcript_id"],
                "exon_start": right["Start"],
                "max_end": right.groupby("transcript_id")["End"].cummax(),
            }
        )
        left = rest.reset_index().sort_values("gap_start", kind="stable")
        merged = pd.merge_asof(
            left, right, left_on="gap_start", right_on="exon_start", by="transcript_id", direction="backward"
        ).set_index("index").reindex(rest.index)
        inside = (merged["max_end"].notna() & (merged["gap_end"] <= merged["max_end"])).to_numpy()
    else:
        inside = np.zeros(0, dtype=bool)
    rest["category"] = np.select(
        [cds_only.to_numpy(), inside & documented.to_numpy(), inside],
        ["unresolved_cds_gap", "documented_sequence_correction", "suspected_sequence_correction"],
        default="cds_gap_spanning_intron",
    )
    rest["separates_cds"] = True
    rest["separates_exons"] = np.where(rest["category"] == "cds_gap_spanning_intron", True, False)
    rest["at_exon_junction"] = np.where(rest["category"] == "unresolved_cds_gap", None, False)
    gaps = pd.concat([introns, rest], ignore_index=True)
    gaps["gene_id"] = gaps["transcript_id"].map(tx["gene_id"])
    gaps["length"] = gaps["gap_end"] - gaps["gap_start"]
    gaps["length_mod3"] = gaps["length"] % 3
    phase = pd.to_numeric(gaps["first_phase"].where(gaps["first_phase"].isin(["0", "1", "2"])), errors="coerce").fillna(0)
    boundary = ((gaps["upstream_cds"] - phase) % 3 == 0)
    gaps["frame_relation"] = np.where(
        gaps["upstream_cds"].notna(), np.where(boundary, "codon_boundary", "within_codon"), ""
    )
    gaps["documented"] = gaps["transcript_id"].map(tx["documented_exception"]).fillna("") != ""
    gaps = gaps.sort_values(["seqid", "gap_start", "gap_end", "transcript_id"], kind="stable").reset_index(drop=True)
    return gaps


@dataclass
class Gaps:
    model: AnnotationModel
    policy: GeneticCodePolicy = field(default_factory=GeneticCodePolicy)
    thresholds: tuple = DEFAULT_SHORT_GAP_THRESHOLDS

    def __post_init__(self):
        self.table = classify(self.model)
        self.table["donor"] = ""
        self.table["acceptor"] = ""
        self.table["excised"] = ""
        self.table["sequence_available"] = False
        self._by_seq = {s: idx for s, idx in self.table.groupby("seqid").groups.items()}
        self._observed: dict[int, tuple] = {}
        self._done = False

    def visit(self, sequence: Sequence) -> None:
        index = self._by_seq.get(sequence.name)
        if index is None:
            return
        rows = self.table.loc[index, ["gap_start", "gap_end", "Strand"]]
        size = len(sequence)
        for i, start, end, strand in rows.itertuples():
            if end > size or strand not in ("+", "-"):
                continue
            length = end - start
            if length <= EXCISED_MAX:
                excised = sequence.get(start, end, strand)
                donor, acceptor = excised[:2], excised[-2:]
            else:
                excised = ""
                left, right = sequence.get(start, start + 2), sequence.get(end - 2, end)
                if strand == "+":
                    donor, acceptor = left, right
                else:
                    donor = sequence.get(end - 2, end, "-")
                    acceptor = sequence.get(start, start + 2, "-")
            self._observed[i] = (donor, acceptor, excised)

    def observations(self) -> pd.DataFrame:
        """Gap table with sequence observations (computed once, after the scan)."""
        if self._done:
            return self.table
        gaps = self.table
        for i, (donor, acceptor, excised) in self._observed.items():
            gaps.at[i, "donor"] = donor
            gaps.at[i, "acceptor"] = acceptor
            gaps.at[i, "excised"] = excised
            gaps.at[i, "sequence_available"] = True
        gaps["motif"] = [
            motif(d, a, n) if ok else ("too_short" if n < 4 else "unknown")
            for d, a, n, ok in zip(gaps["donor"], gaps["acceptor"], gaps["length"], gaps["sequence_available"])
        ]
        excised_stop = []
        for rec in gaps.itertuples():
            if rec.separates_cds and rec.length == 3 and rec.frame_relation == "codon_boundary":
                table, _ = self.policy.code_for(rec.seqid)
                if table is None or not rec.sequence_available:
                    excised_stop.append(None)
                else:
                    excised_stop.append(rec.excised in GENETIC_CODE_STOPS[table])
            else:
                excised_stop.append(None)
        gaps["excised_is_stop"] = excised_stop
        self._done = True
        return gaps

    def assess(self, gaps: pd.DataFrame | None = None, model: AnnotationModel | None = None) -> contract.ModuleResult:
        """Metrics over ``gaps`` / ``model`` (default: everything; a scope passes subsets)."""
        gaps = self.observations() if gaps is None else gaps
        model = self.model if model is None else model
        result = contract.ModuleResult(MODULE)
        types = model.transcripts["annotation_type"].value_counts()
        has_exons = types.get("full", 0) + types.get("noncoding", 0) > 0
        has_cds_only = types.get("cds_only", 0) > 0
        counts = gaps["category"].value_counts()
        result.categories("gap.category", {c: int(counts.get(c, 0)) for c in CATEGORIES}, unit="gaps")
        for category in CATEGORIES:
            rows = gaps[gaps["category"] == category]
            if rows.empty:
                continue
            result.summary_of("gap.length", rows["length"], "bp", bins("gap"), stratum=f"category={category}")
        if gaps.empty:  # only single-segment models: the population of gaps does not exist
            result.summary_of("gap.length", [], "bp", bins("gap"), not_applicable_reason="no_gaps_in_annotation")
        with_gaps = gaps.groupby("transcript_id")["length"].min()
        for threshold in self.thresholds:
            result.ratio(
                "gap.short_gap_transcripts", int((with_gaps < threshold).sum()), len(with_gaps),
                stratum=f"threshold={threshold}",
            )

        distinct = ["seqid", "gap_start", "gap_end", "Strand"]
        introns = gaps[gaps["category"] == "annotated_intron"].drop_duplicates(distinct)
        if has_exons:
            mc = introns["motif"].value_counts()
            result.categories("spl.annotated_intron_motif", {m: int(mc.get(m, 0)) for m in MOTIFS}, unit="introns")
            all_introns = gaps[gaps["category"] == "annotated_intron"]
            coding = all_introns[all_introns["separates_cds"].astype(bool)].drop_duplicates(distinct)
            mc = coding["motif"].value_counts()
            result.categories("spl.coding_intron_motif", {m: int(mc.get(m, 0)) for m in MOTIFS}, unit="introns")
            coding_three = coding[coding["length"] == 3]
            result.ratio("spl.coding_intron_excised_stop_codons",
                         int(coding_three["excised_is_stop"].eq(True).sum()), len(coding_three))
        else:
            for metric in ("spl.annotated_intron_motif", "spl.coding_intron_motif"):
                result.unavailable(metric, contract.NOT_APPLICABLE, "no_exon_records:cds_only_annotation", "introns")
            result.unavailable("spl.coding_intron_excised_stop_codons", contract.NOT_APPLICABLE,
                               "no_exon_records:cds_only_annotation", "fraction")
        if has_cds_only:
            unresolved = gaps[gaps["category"] == "unresolved_cds_gap"].drop_duplicates(distinct)
            mc = unresolved["motif"].value_counts()
            result.categories("spl.unresolved_gap_motif", {m: int(mc.get(m, 0)) for m in MOTIFS}, unit="gaps")
        else:
            result.unavailable("spl.unresolved_gap_motif", contract.NOT_APPLICABLE, "no_cds_only_models", "gaps")

        non_intron = gaps[gaps["category"].isin(NON_INTRON)]
        result.ratio("gap.frameshifting_cds_gaps", int((non_intron["length_mod3"] != 0).sum()), len(non_intron))
        three = non_intron[non_intron["length"] == 3]
        result.ratio("gap.excised_stop_codons", int(three["excised_is_stop"].eq(True).sum()), len(three))

        for rec in gaps[gaps["category"].isin(["suspected_sequence_correction", "documented_sequence_correction",
                                               "cds_gap_spanning_intron"])].itertuples():
            result.diagnostic(
                "cds_gap_inside_exon" if rec.category != "cds_gap_spanning_intron" else "cds_gap_spanning_intron",
                "info" if rec.category == "documented_sequence_correction" else "warning",
                seqid=rec.seqid, start=int(rec.gap_start) + 1, end=int(rec.gap_end), strand=rec.Strand,
                gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="CDS_gap",
                value=int(rec.length),
                detail=f"{rec.category}; {rec.frame_relation}; excised {rec.excised or '-'}",
            )
        no_motif = gaps[(gaps["category"] == "annotated_intron") & gaps["separates_cds"].astype(bool)
                        & gaps["motif"].isin(["too_short", "other"])]
        for rec in no_motif.itertuples():
            stop = {True: "excised stop codon", False: "excised bases not a stop"}.get(rec.excised_is_stop, "")
            result.diagnostic(
                "coding_intron_without_splice_motif", "info",
                seqid=rec.seqid, start=int(rec.gap_start) + 1, end=int(rec.gap_end), strand=rec.Strand,
                gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="intron",
                value=int(rec.length),
                detail="; ".join(x for x in (f"motif {rec.motif}", f"length mod 3 = {rec.length_mod3}",
                                             rec.frame_relation, f"excised {rec.excised or '-'}", stop) if x),
            )
        out = gaps.assign(start=gaps["gap_start"] + 1, end=gaps["gap_end"])
        result.tables["gaps"] = out[
            ["transcript_id", "gene_id", "seqid", "start", "end", "Strand", "length", "category",
             "separates_exons", "separates_cds", "at_exon_junction", "documented", "length_mod3",
             "frame_relation", "donor", "acceptor", "motif", "excised", "excised_is_stop"]
        ].rename(columns={"Strand": "strand"})
        result.summary = {"short_gap_thresholds": list(self.thresholds), "excised_max_bp": EXCISED_MAX}
        return result
