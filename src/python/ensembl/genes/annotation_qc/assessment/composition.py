"""
G02 gene and transcript composition, with basic UTR and non-coding composition.

Annotation only (no sequence). Every eligible transcript is assessed; the one
metric that needs a single transcript per gene names its policy
(definitions.REPRESENTATIVE_POLICY). Counting units are explicit in the metric
ids: genes, transcripts, transcript-level features (a feature shared by n
transcripts counts n times) and unique features (distinct sequence, start, end,
strand). Lengths: spliced = sum of feature lengths of a transcript; span =
record end - start + 1. CDS length counts CDS records as annotated (stop codon
included or not by the annotation's convention, reported by G03/G04).

Adapted from the feature branch (metrics/features.py: biotype groups, intron
derivation, canonical selection, per-group statistics) onto the shared model;
differences are listed in docs (Milestone 1 parity notes).

Applicability. Introns and UTRs need exon records: for CDS-only models
(exons inferred from CDS) they are not counted, and the metrics are
not_applicable when no transcript has exon records.
"""

from __future__ import annotations

import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.definitions import REPRESENTATIVE_POLICY, bins
from ensembl.genes.annotation_qc.assessment.model import AnnotationModel
from ensembl.genes.annotation_qc.assessment.structure import (
    coding_spans,
    intervals_gaps,
    per_transcript,
    utr_intervals,
)

MODULE = "composition"
NONCODING_CLASSES = ("long_noncoding", "small_noncoding", "misc_noncoding")
DISTINCT = ["seqid", "Start", "End", "Strand"]
NO_EXONS = "no_exon_records:cds_only_annotation"


def _strata(frame: pd.DataFrame, column: str):
    yield "all", frame
    for cls, rows in frame.groupby(column, sort=True):
        yield f"class={cls}", rows


def _count_strata(frame: pd.DataFrame, column: str, classes):
    """As _strata, plus an empty frame for every class of the annotation without such features:
    a feature count of a class present in the annotation is 0, not missing."""
    yield "all", frame
    groups = dict(tuple(frame.groupby(column, sort=True)))
    for cls in sorted(set(classes) | set(groups)):
        yield f"class={cls}", groups.get(cls, frame.iloc[0:0])


def representative(tx: pd.DataFrame) -> pd.DataFrame:
    """
    One coding transcript per gene by representative/canonical_tag_then_longest_cds/1:
    Ensembl_canonical-tagged transcripts if any, else all; then longest CDS,
    longest spliced length, smallest transcript id.
    """
    coding = tx[tx["has_cds"]].copy()
    if coding.empty:
        return coding.assign(representative_reason="")
    tagged = coding.groupby("gene_id")["canonical_tag"].transform("any")
    pool = coding[~tagged | coding["canonical_tag"]]
    pool = pool.sort_values(
        ["gene_id", "cds_length", "spliced_length", "transcript_id"],
        ascending=[True, False, False, True],
        kind="stable",
    )
    chosen = pool.drop_duplicates("gene_id").copy()
    chosen["representative_reason"] = chosen["canonical_tag"].map(
        {True: "canonical_tag", False: "longest_cds"}
    )
    return chosen


def assess(model: AnnotationModel) -> contract.ModuleResult:
    result = contract.ModuleResult(MODULE)
    genes = model.genes
    tx = model.transcripts.merge(per_transcript(model), left_on="transcript_id", right_index=True)
    tx["span"] = tx["End"] - tx["Start"]
    explicit = model.exons[~model.exons["inferred"]]
    with_exons = tx[tx["annotation_type"].isin(["full", "noncoding"])]
    tx_class = tx.set_index("transcript_id")["transcript_class"]

    # -- genes ------------------------------------------------------------
    genes = genes.assign(span=genes["End"] - genes["Start"])
    for stratum, rows in _strata(genes, "gene_class"):
        result.value("ann.gene_count", len(rows), "genes", stratum=stratum)
        result.summary_of("ann.gene_span", rows["span"], "bp", bins("length"), stratum=stratum)
    result.categories("ann.gene_biotype", genes["gene_biotype"].fillna("").value_counts().to_dict(), unit="genes")
    result.categories(
        "ann.gene_class",
        (genes["gene_class"] + ":" + genes["gene_class_source"]).value_counts().to_dict(),
        unit="genes",
    )
    per_gene = tx.groupby("gene_id").size()
    gene_rows = genes.drop_duplicates("gene_id").set_index("gene_id")
    tpg = pd.DataFrame({"n": per_gene, "gene_class": gene_rows["gene_class"].reindex(per_gene.index)})
    for stratum, rows in _strata(tpg.fillna({"gene_class": "unclassified"}), "gene_class"):
        result.summary_of("ann.transcripts_per_gene", rows["n"], "transcripts", bins("count"), stratum=stratum)

    # -- transcripts ------------------------------------------------------
    biotype = tx["transcript_biotype"].where(tx["transcript_biotype"].fillna("") != "", tx["gene_biotype"])
    result.categories("ann.transcript_biotype", biotype.fillna("").value_counts().to_dict(), unit="transcripts")
    for stratum, rows in _strata(tx, "transcript_class"):
        coding = rows[rows["has_cds"]]
        has_exon = rows[rows["exon_count"] > 0]
        result.value("ann.transcript_count", len(rows), "transcripts", stratum=stratum)
        result.value("ann.coding_transcript_count", len(coding), "transcripts", stratum=stratum)
        result.summary_of("ann.exons_per_transcript", rows["exon_count"], "exons", bins("count"), stratum=stratum)
        result.summary_of(
            "ann.cds_segments_per_transcript", coding["cds_segment_count"], "segments", bins("count"),
            stratum=stratum, not_applicable_reason="no_coding_transcripts",
        )
        result.ratio("ann.single_exon_transcripts", int((has_exon["exon_count"] == 1).sum()), len(has_exon),
                      stratum=stratum)
        result.summary_of("ann.transcript_length", has_exon["spliced_length"], "bp", bins("length"), stratum=stratum)
        result.summary_of("ann.transcript_span", rows["span"], "bp", bins("length"), stratum=stratum)
        result.summary_of("ann.cds_length", coding["cds_length"], "bp", bins("length"), stratum=stratum,
                          not_applicable_reason="no_coding_transcripts")

    # -- features: transcript-level and unique -----------------------------
    exons = model.exons.assign(cls=model.exons["transcript_id"].map(tx_class), length=model.exons["End"] - model.exons["Start"])
    cds = model.cds.assign(cls=model.cds["transcript_id"].map(tx_class))
    classes = set(model.transcripts["transcript_class"])
    for name, table in (("exon", exons), ("cds_segment", cds)):
        for stratum, rows in _count_strata(table, "cls", classes):
            result.value(f"ann.{name}_count_transcript_level", len(rows), "features", stratum=stratum)
            result.value(f"ann.{name}_count_unique", len(rows.drop_duplicates(DISTINCT)), "features", stratum=stratum)
    for stratum, rows in _strata(exons, "cls"):
        result.summary_of("ann.exon_length", rows["length"], "bp", bins("length"), stratum=stratum)

    introns, _ = intervals_gaps(explicit)
    introns = introns.assign(
        cls=introns["transcript_id"].map(tx_class), length=introns["gap_end"] - introns["gap_start"]
    )
    if with_exons.empty:
        for metric in ("ann.intron_count_transcript_level", "ann.intron_count_unique"):
            result.unavailable(metric, contract.NOT_APPLICABLE, NO_EXONS, "features")
        result.summary_of("ann.intron_length", [], "bp", bins("length"), not_applicable_reason=NO_EXONS)
    else:
        for stratum, rows in _count_strata(introns, "cls", classes):
            result.value("ann.intron_count_transcript_level", len(rows), "features", stratum=stratum)
            unique = rows.drop_duplicates(["seqid", "gap_start", "gap_end", "Strand"])
            result.value("ann.intron_count_unique", len(unique), "features", stratum=stratum)
            if len(rows) or stratum == "all":
                result.summary_of("ann.intron_length", rows["length"], "bp", bins("length"), stratum=stratum)

    # -- representative transcript per coding gene -------------------------
    chosen = representative(tx)
    result.summary_of(
        "ann.representative_cds_length", chosen["cds_length"], "bp", bins("length"),
        not_applicable_reason="no_coding_transcripts",
    )

    # -- UTRs ---------------------------------------------------------------
    full_coding = tx[(tx["annotation_type"] == "full")]
    utr = utr_intervals(model)
    utr = utr.assign(length=utr["End"] - utr["Start"])
    five = utr[utr["side"] == "5"].groupby("transcript_id")["length"].sum()
    three = utr[utr["side"] == "3"].groupby("transcript_id")["length"].sum()
    source = utr.drop_duplicates("transcript_id").set_index("transcript_id")["source"]
    tx["utr5_length"] = tx["transcript_id"].map(five).fillna(0).astype("int64")
    tx["utr3_length"] = tx["transcript_id"].map(three).fillna(0).astype("int64")
    tx["utr_source"] = tx["transcript_id"].map(source).fillna("")
    if full_coding.empty:
        reason = NO_EXONS if (tx["annotation_type"] == "cds_only").any() else "no_coding_transcripts_with_exons"
        result.unavailable("utr.presence", contract.NOT_APPLICABLE, reason, "transcripts")
        result.summary_of("utr.five_prime_length", [], "bp", bins("length"), not_applicable_reason=reason)
        result.summary_of("utr.three_prime_length", [], "bp", bins("length"), not_applicable_reason=reason)
        result.unavailable("utr.introns", contract.NOT_APPLICABLE, reason, "introns")
    else:
        fc = tx[tx["annotation_type"] == "full"]
        has5, has3 = fc["utr5_length"] > 0, fc["utr3_length"] > 0
        result.categories(
            "utr.presence",
            {
                "both": int((has5 & has3).sum()),
                "five_prime_only": int((has5 & ~has3).sum()),
                "three_prime_only": int((~has5 & has3).sum()),
                "neither": int((~has5 & ~has3).sum()),
            },
            unit="transcripts",
        )
        result.summary_of("utr.five_prime_length", fc.loc[has5, "utr5_length"], "bp", bins("length"))
        result.summary_of("utr.three_prime_length", fc.loc[has3, "utr3_length"], "bp", bins("length"))
        spans = coding_spans(model)
        coding_introns = introns[introns["transcript_id"].isin(set(fc["transcript_id"]))].join(
            spans, on="transcript_id"
        )
        in_utr = (coding_introns["gap_end"] <= coding_introns["coding_start"]) | (
            coding_introns["gap_start"] >= coding_introns["coding_end"]
        )
        result.value("utr.introns", int(in_utr.sum()), "introns")

    # -- non-coding and pseudogenes -----------------------------------------
    noncoding = tx[tx["transcript_class"].isin(NONCODING_CLASSES) & (tx["exon_count"] > 0)]
    if noncoding.empty:
        result.summary_of("nc.transcript_length", [], "bp", bins("length"),
                          not_applicable_reason="no_noncoding_transcripts")
    else:
        result.summary_of("nc.transcript_length", noncoding["spliced_length"], "bp", bins("length"))
        for cls, rows in noncoding.groupby("transcript_class", sort=True):
            result.summary_of("nc.transcript_length", rows["spliced_length"], "bp", bins("length"),
                              stratum=f"class={cls}")
    result.value("nc.pseudogene_transcripts", int((tx["gene_class"] == "pseudogene").sum()), "transcripts")

    # -- feature-level tables -----------------------------------------------
    tx["intron_count"] = tx["transcript_id"].map(introns.groupby("transcript_id").size()).fillna(0).astype("int64")
    tx["representative"] = tx["transcript_id"].isin(set(chosen["transcript_id"]))
    result.tables["transcripts"] = tx.assign(start=tx["Start"] + 1, end=tx["End"], span=tx["span"])[
        ["transcript_id", "original_transcript_id", "gene_id", "seqid", "start", "end", "Strand",
         "source_feature", "transcript_biotype", "gene_biotype", "transcript_class", "transcript_class_source",
         "gene_class", "annotation_type", "exon_source", "exon_count", "spliced_length", "span",
         "cds_segment_count", "cds_length", "intron_count", "utr5_length", "utr3_length", "utr_source",
         "canonical_tag", "representative", "tag_cds_start_nf", "tag_cds_end_nf", "documented_exception", "tags"]
    ].rename(columns={"Strand": "strand"})
    rep = chosen.set_index("gene_id")
    gene_table = genes.assign(
        start=genes["Start"] + 1,
        end=genes["End"],
        transcript_count=genes["gene_id"].map(per_gene).fillna(0).astype("int64"),
        coding_transcript_count=genes["gene_id"].map(tx[tx["has_cds"]].groupby("gene_id").size()).fillna(0).astype("int64"),
        representative_transcript=genes["gene_id"].map(rep["transcript_id"]).fillna(""),
        representative_reason=genes["gene_id"].map(rep["representative_reason"]).fillna(""),
    )
    result.tables["genes"] = gene_table[
        ["gene_id", "original_gene_id", "seqid", "start", "end", "Strand", "source_feature", "gene_biotype",
         "gene_class", "gene_class_source", "span", "transcript_count", "coding_transcript_count",
         "representative_transcript", "representative_reason"]
    ].rename(columns={"Strand": "strand"})
    result.summary = {"representative_policy": REPRESENTATIVE_POLICY}
    return result
