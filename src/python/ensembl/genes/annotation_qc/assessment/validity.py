"""
G03 annotation validity: compatibility with the FASTA, hierarchy, coordinates,
strand, exon and CDS structure, phase, partial and exceptional models.

Assessment only: every finding is a structured diagnostic with the affected
gene/transcript ids and coordinates; nothing is repaired or dropped. Conventions
the other modules rely on are recorded with how they were established:

    declared    stated by the format or by a run parameter
    verified    checked against the annotation or the sequence
    inferred    deduced from how the annotation is represented
    unresolved  could not be established (metrics depending on it say so)

CDS-only annotations (exons inferred from CDS) are a representation, not an
error: they are reported as a limitation, and UTR / intron metrics become
not_applicable elsewhere.

Issue codes (severity; * = counted by val.structure_issues):

    sequence_not_in_fasta     error    records on a sequence absent from the FASTA
    feature_out_of_bounds     error    record ends beyond its sequence
    strand_invalid          * error    transcript strand not + or -
    strand_disagreement     * error    exon/CDS strand differs from its transcript,
                                       or transcript strand from its gene
    transcript_outside_gene * error    transcript extends beyond its gene record
    exon_outside_transcript * error
    cds_outside_transcript  * error
    overlapping_exons       * error    exons of one transcript overlap
    cds_outside_exons       * error    a CDS segment is not inside one exon
    overlapping_cds_segments* error
    cds_phase_invalid         error    phase not 0, 1, 2 or "."
    cds_phase_inconsistent    warning  phase differs from the phase implied by the
                                       first segment (info when the transcript
                                       carries a documented exception)
    adjacent_exons            warning  exons touching with no intron between
    transcript_without_exons  warning
    gene_without_transcripts  warning
    unlinked_extra_features   warning  UTR/codon records whose parent is unknown
    cds_phase_missing         info     transcript CDS without phase values
    parent_synthesised        info     GTF parents built from child records
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.model import AnnotationModel
from ensembl.genes.annotation_qc.assessment.structure import intervals_gaps

MODULE = "validity"
STRUCTURE_ERRORS = (
    "strand_invalid",
    "strand_disagreement",
    "transcript_outside_gene",
    "exon_outside_transcript",
    "cds_outside_transcript",
    "overlapping_exons",
    "cds_outside_exons",
    "overlapping_cds_segments",
)
SEVERITY = {
    "sequence_not_in_fasta": "error",
    "feature_out_of_bounds": "error",
    "cds_phase_invalid": "error",
    "cds_phase_inconsistent": "warning",
    "adjacent_exons": "warning",
    "transcript_without_exons": "warning",
    "gene_without_transcripts": "warning",
    "unlinked_extra_features": "warning",
    "cds_phase_missing": "info",
    "parent_synthesised": "info",
    **{code: "error" for code in STRUCTURE_ERRORS},
}
PHASE_STATES = ("consistent", "inconsistent", "missing", "invalid", "unverifiable")


def ordered_cds(cds: pd.DataFrame) -> pd.DataFrame:
    """CDS segments in transcript order (5'->3') with rank and upstream length."""
    df = cds.copy()
    df["length"] = df["End"] - df["Start"]
    df["_key"] = np.where(df["Strand"] == "-", -df["Start"], df["Start"])
    df = df.sort_values(["transcript_id", "_key"], kind="stable").drop(columns="_key")
    df["rank"] = df.groupby("transcript_id").cumcount()
    df["upstream"] = df.groupby("transcript_id")["length"].cumsum() - df["length"]
    return df.reset_index(drop=True)


def phase_states(cds: pd.DataFrame, exclude: set) -> pd.DataFrame:
    """
    Phase state per CDS segment (transcripts in ``exclude`` are skipped).

    expected phase of segment i = (phase of segment 0 - upstream length) mod 3,
    equivalent to phase_{i+1} = (3 - ((length_i - phase_i) mod 3)) mod 3.
    """
    df = ordered_cds(cds[~cds["transcript_id"].isin(exclude)])
    text = df["phase"].astype(str).str.strip()
    numeric = pd.to_numeric(text.where(text.isin(["0", "1", "2"])), errors="coerce")
    first = numeric.where(df["rank"] == 0).groupby(df["transcript_id"]).transform("max")
    first_ok = first.notna()
    expected = (first - df["upstream"]) % 3
    state = np.select(
        [
            ~text.isin(["0", "1", "2", "."]),
            text == ".",
            ~first_ok,
            numeric == expected,
        ],
        ["invalid", "missing", "unverifiable", "consistent"],
        default="inconsistent",
    )
    df["phase_state"] = state
    df["expected_phase"] = expected.where(first_ok)
    return df


def _issue(result, code, rows: pd.DataFrame, feature: str, detail: str = "", value=None):
    """Diagnostics for every row (one-based inclusive coordinates)."""
    if rows.empty:
        return
    severity = SEVERITY[code]
    for rec in rows.to_dict("records"):
        result.diagnostic(
            code,
            rec.get("_severity", severity),
            seqid=rec.get("seqid", ""),
            start=int(rec["Start"]) + 1 if "Start" in rec and pd.notna(rec["Start"]) else "",
            end=int(rec["End"]) if "End" in rec and pd.notna(rec["End"]) else "",
            strand=rec.get("Strand", ""),
            gene_id=rec.get("gene_id", ""),
            transcript_id=rec.get("transcript_id", ""),
            feature=feature,
            value=rec.get("_value", "" if value is None else value),
            detail=rec.get("_detail", detail),
        )


def _outside(child: pd.DataFrame, parent: pd.DataFrame, key: str) -> pd.DataFrame:
    span = parent.drop_duplicates(key).set_index(key)[["Start", "End"]]
    joined = child.join(span, on=key, rsuffix="_parent")
    known = joined["Start_parent"].notna()
    bad = known & ((joined["Start"] < joined["Start_parent"]) | (joined["End"] > joined["End_parent"]))
    return child[bad.to_numpy()]


def _cds_outside_exons(exons: pd.DataFrame, cds: pd.DataFrame) -> pd.DataFrame:
    """
    CDS segments not contained in a single exon of the same transcript.

    A segment is inside an exon iff the furthest exon end among exons starting at
    or before the segment start reaches the segment end (merge_asof per transcript).
    """
    if cds.empty:
        return cds
    left = cds.reset_index().sort_values("Start", kind="stable")
    right = exons[["transcript_id", "Start", "End"]].sort_values(["Start", "End"], kind="stable")
    right = pd.DataFrame(
        {
            "transcript_id": right["transcript_id"],
            "exon_start": right["Start"],
            "max_end": right.groupby("transcript_id")["End"].cummax(),
        }
    )
    merged = pd.merge_asof(
        left, right, left_on="Start", right_on="exon_start", by="transcript_id", direction="backward"
    )
    inside = merged["max_end"].notna() & (merged["End"] <= merged["max_end"])
    return cds.loc[merged.loc[~inside, "index"]].sort_values(["seqid", "Start"])


def assess(
    model: AnnotationModel,
    sequence_lengths: dict[str, int] | None,
    stop_convention: dict | None = None,
    genetic_code: dict | None = None,
) -> contract.ModuleResult:
    result = contract.ModuleResult(MODULE)
    genes, tx, exons, cds = model.genes, model.transcripts, model.exons, model.cds
    gene_of = tx.set_index("transcript_id")["gene_id"]
    tx_issue: dict[str, set] = {}

    def mark(code, rows):
        for tid in rows.get("transcript_id", pd.Series(dtype=object)):
            tx_issue.setdefault(tid, set()).add(code)

    # -- FASTA compatibility and bounds ---------------------------------
    annotation_seqs = sorted(model.sequences())
    records = pd.concat(
        [
            genes.assign(feature="gene", transcript_id=""),
            tx.assign(feature="transcript"),
            exons[~exons["inferred"]].assign(feature="exon"),
            cds.assign(feature="CDS"),
        ],
        ignore_index=True,
    )[["feature", "seqid", "Start", "End", "Strand", "gene_id", "transcript_id"]]
    if sequence_lengths is None:
        result.unavailable("val.sequences_in_fasta", contract.NOT_AVAILABLE, "missing_input:genome")
        result.unavailable("val.features_within_bounds", contract.NOT_AVAILABLE, "missing_input:genome")
        missing = []
    else:
        missing = [s for s in annotation_seqs if s not in sequence_lengths]
        result.ratio("val.sequences_in_fasta", len(annotation_seqs) - len(missing), len(annotation_seqs))
        per_seq = records.groupby("seqid").size()
        for seqid in missing:
            result.diagnostic(
                "sequence_not_in_fasta",
                "error",
                seqid=seqid,
                value=int(per_seq.get(seqid, 0)),
                detail="annotation records on a sequence absent from the FASTA",
            )
        known = records[records["seqid"].isin(sequence_lengths)]
        length = known["seqid"].map(sequence_lengths)
        beyond = known[(known["End"] > length) | (known["Start"] < 0)]
        result.ratio("val.features_within_bounds", len(known) - len(beyond), len(known))
        for feature, rows in beyond.groupby("feature", sort=True):
            rows = rows.assign(_value=rows["seqid"].map(sequence_lengths), _detail="sequence length in value")
            _issue(result, "feature_out_of_bounds", rows, feature)

    # -- strand -----------------------------------------------------------
    bad_strand = tx[~tx["Strand"].isin(["+", "-"])]
    _issue(result, "strand_invalid", bad_strand, "transcript")
    mark("strand_invalid", bad_strand)
    tx_strand = tx.set_index("transcript_id")["Strand"]
    for feature, table in (("exon", exons), ("CDS", cds)):
        rows = table[table["Strand"].to_numpy() != table["transcript_id"].map(tx_strand).to_numpy()]
        rows = rows.drop_duplicates("transcript_id")
        _issue(result, "strand_disagreement", rows, feature, "strand differs from its transcript")
        mark("strand_disagreement", rows)
    gene_strand = genes.drop_duplicates("gene_id").set_index("gene_id")["Strand"]
    rows = tx[tx["gene_id"].map(gene_strand).notna() & (tx["Strand"] != tx["gene_id"].map(gene_strand))]
    _issue(result, "strand_disagreement", rows, "transcript", "strand differs from its gene")
    mark("strand_disagreement", rows)

    # -- hierarchy --------------------------------------------------------
    rows = _outside(tx, genes, "gene_id")
    _issue(result, "transcript_outside_gene", rows, "transcript")
    mark("transcript_outside_gene", rows)
    for code, table, feature in (
        ("exon_outside_transcript", exons[~exons["inferred"]], "exon"),
        ("cds_outside_transcript", cds, "CDS"),
    ):
        rows = _outside(table, tx, "transcript_id")
        _issue(result, code, rows, feature)
        mark(code, rows)
    no_exons = tx[tx["annotation_type"] == "no_exons"]
    _issue(result, "transcript_without_exons", no_exons, "transcript")
    lonely = genes[~genes["gene_id"].isin(set(tx["gene_id"]))]
    _issue(result, "gene_without_transcripts", lonely.assign(transcript_id=""), "gene")
    unlinked = model.parse_diagnostics.get("extra_feature_rows_unlinked", 0)
    if unlinked:
        result.diagnostic(
            "unlinked_extra_features", "warning", value=unlinked,
            detail="UTR/start_codon/stop_codon/Selenocysteine records whose parent transcript is unknown",
        )
    for key in ("synthesised_transcripts", "synthesised_genes"):
        count = model.parse_diagnostics.get(key, 0)
        if count:
            result.diagnostic(
                "parent_synthesised", "info", feature=key.split("_")[1].rstrip("s"), value=count,
                detail="GTF parent records built from the span of their children",
            )

    # -- exon and CDS structure -------------------------------------------
    explicit = exons[~exons["inferred"]]
    _, contacts = intervals_gaps(explicit)
    overlap = contacts[contacts["kind"] == "overlap"].assign(gene_id=lambda d: d["transcript_id"].map(gene_of))
    _issue(result, "overlapping_exons", overlap, "exon")
    mark("overlapping_exons", overlap)
    adjacent = contacts[contacts["kind"] == "adjacent"].assign(gene_id=lambda d: d["transcript_id"].map(gene_of))
    _issue(result, "adjacent_exons", adjacent, "exon", "exon starts where the previous one ends")
    _, cds_contacts = intervals_gaps(cds)
    cds_overlap = cds_contacts[cds_contacts["kind"] == "overlap"].assign(
        gene_id=lambda d: d["transcript_id"].map(gene_of)
    )
    _issue(result, "overlapping_cds_segments", cds_overlap, "CDS")
    mark("overlapping_cds_segments", cds_overlap)
    with_exons = cds[cds["transcript_id"].isin(set(explicit["transcript_id"]))]
    rows = _cds_outside_exons(explicit, with_exons)
    _issue(result, "cds_outside_exons", rows, "CDS")
    mark("cds_outside_exons", rows)

    n_tx = len(tx)
    flagged = {t for t, codes in tx_issue.items() if codes & set(STRUCTURE_ERRORS)}
    result.ratio("val.structure_issues", len(flagged), n_tx)

    # -- phase --------------------------------------------------------------
    phases = phase_states(cds, set(cds_overlap["transcript_id"]))
    counts = phases["phase_state"].value_counts().reindex(PHASE_STATES, fill_value=0)
    result.categories("val.cds_phase", {k: int(v) for k, v in counts.items()}, unit="segments")
    documented = set(tx.loc[tx["documented_exception"] != "", "transcript_id"])
    bad = phases[phases["phase_state"] == "inconsistent"].copy()
    if not bad.empty:
        bad["_severity"] = np.where(bad["transcript_id"].isin(documented), "info", "warning")
        bad["_value"] = bad["phase"].astype(str)
        bad["_detail"] = "expected phase " + bad["expected_phase"].astype("Int64").astype(str) + np.where(
            bad["transcript_id"].isin(documented), "; transcript has a documented exception", ""
        )
        _issue(result, "cds_phase_inconsistent", bad, "CDS")
    invalid = phases[phases["phase_state"] == "invalid"].assign(_value=lambda d: d["phase"].astype(str))
    _issue(result, "cds_phase_invalid", invalid, "CDS")
    missing_tx = phases[phases["phase_state"] == "missing"].drop_duplicates("transcript_id")
    if len(missing_tx) and len(missing_tx) == phases["transcript_id"].nunique():
        result.diagnostic(
            "cds_phase_missing", "info", value=int(len(missing_tx)),
            detail="no CDS record carries a phase; frame is taken from the first CDS base",
        )
    else:
        _issue(result, "cds_phase_missing", missing_tx, "CDS")

    # -- representation, partial and exceptional models ----------------
    types = tx["annotation_type"].value_counts()
    result.categories(
        "val.annotation_type",
        {k: int(types.get(k, 0)) for k in ("full", "noncoding", "cds_only", "no_exons")},
        unit="transcripts",
    )
    coding = tx[tx["has_cds"]]
    attr_partial = (coding["attr_partial"] != "") | (coding["attr_start_range"] != "") | (
        coding["attr_end_range"] != ""
    )
    five = coding["tag_cds_start_nf"].to_numpy()
    three = coding["tag_cds_end_nf"].to_numpy()
    annotated = np.select(
        [five & three, five, three, attr_partial.to_numpy()],
        ["both", "5_prime", "3_prime", "partial_attribute"],
        default="none",
    )
    result.categories(
        "val.partial_models",
        {k: int((annotated == k).sum()) for k in ("none", "5_prime", "3_prime", "both", "partial_attribute")},
        stratum="source=annotated",
        unit="transcripts",
    )
    first_phase = phases[phases["rank"] == 0].set_index("transcript_id")["phase"].astype(str)
    by_phase = coding["transcript_id"].map(first_phase).fillna("").map(
        lambda p: "first_phase_0" if p == "0" else ("first_phase_1_or_2" if p in ("1", "2") else "first_phase_unknown")
    )
    result.categories(
        "val.partial_models",
        {k: int((by_phase == k).sum()) for k in ("first_phase_0", "first_phase_1_or_2", "first_phase_unknown")},
        stratum="source=first_cds_phase",
        unit="transcripts",
    )
    result.value("val.translation_exceptions", int((coding["documented_exception"] != "").sum()), "transcripts")

    # -- stop-codon convention (established by cds_integrity) -----------
    if stop_convention is None:
        result.unavailable("val.stop_codon_convention", contract.NOT_AVAILABLE, "missing_input:genome")
        result.unavailable("val.stop_codon_convention_minority", contract.NOT_AVAILABLE, "missing_input:genome",
                           "fraction")
    else:
        result.categories(
            "val.stop_codon_convention", stop_convention["counts"], unit="transcripts"
        )
        ev = stop_convention["evidence"]
        result.ratio(
            "val.stop_codon_convention_minority", ev["minority_convention_transcripts"],
            ev["informative_transcripts"],
        )

    # -- conventions and limitations ------------------------------------------
    checkable = int(counts["consistent"] + counts["inconsistent"])
    sources = sorted(set(tx["transcript_class_source"]))
    conventions = [
        {
            "name": "coordinate_system",
            "value": "one_based_inclusive",
            "status": "declared",
            "evidence": f"{model.format.upper()} format",
        },
        {
            "name": "cds_phase",
            "value": "gff_phase" if checkable else "absent",
            "status": "verified" if checkable else "unresolved",
            "evidence": {k: int(v) for k, v in counts.items()},
        },
        {
            "name": "exon_representation",
            "value": "inferred_from_cds" if types.get("cds_only", 0) else "annotated",
            "status": "inferred" if types.get("cds_only", 0) else "declared",
            "evidence": {k: int(v) for k, v in types.items()},
        },
        {
            "name": "biotype_source",
            "value": sources[0] if len(sources) == 1 else "mixed",
            "status": "declared" if sources == ["declared_biotype"] else "inferred",
            "evidence": {k: int(v) for k, v in tx["transcript_class_source"].value_counts().items()},
        },
    ]
    if stop_convention is not None:
        conventions.append(
            {
                "name": "stop_codon_in_cds",
                "value": stop_convention["value"],
                "status": stop_convention["status"],
                "evidence": stop_convention["evidence"],
            }
        )
    if genetic_code is not None:
        conventions.append(genetic_code)
    limitations = []
    if types.get("cds_only", 0):
        limitations.append(
            {
                "code": "cds_only_representation",
                "transcripts": int(types["cds_only"]),
                "detail": "no exon records: UTRs and introns outside the CDS are not represented; "
                "CDS gaps cannot be classed as introns or corrections",
            }
        )
    if missing:
        limitations.append(
            {
                "code": "sequences_not_in_fasta",
                "sequences": missing,
                "detail": "sequence-based checks skip these sequences",
            }
        )
    diag = pd.DataFrame(result.diagnostics, columns=contract.DIAGNOSTIC_COLUMNS)
    issue_counts = diag.groupby("code").size().to_dict() if len(diag) else {}
    # the total is always emitted: an annotation with no structural issue has a true count of zero
    result.value("val.issue_counts", int(len(diag)), unit="issues", statistic="total")
    result.categories("val.issue_counts", {k: int(v) for k, v in issue_counts.items()}, unit="issues")
    result.tables["transcript_issues"] = pd.DataFrame(
        sorted(
            ((tid, gene_of.get(tid, ""), ";".join(sorted(codes))) for tid, codes in tx_issue.items()),
        ),
        columns=["transcript_id", "gene_id", "issues"],
    )
    result.tables["cds_phase"] = phases[
        ["transcript_id", "seqid", "Start", "End", "Strand", "rank", "phase", "expected_phase", "phase_state"]
    ].assign(Start=lambda d: d["Start"] + 1)
    result.summary = {
        "conventions": conventions,
        "limitations": limitations,
        "issue_counts": {k: int(v) for k, v in sorted(issue_counts.items())},
        "severity_counts": diag.groupby("severity").size().to_dict() if len(diag) else {},
        "transcripts_with_structure_errors": len(flagged),
    }
    return result
