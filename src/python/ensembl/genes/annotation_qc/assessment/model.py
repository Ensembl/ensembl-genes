"""
Shared annotation model for the standalone assessment.

Built on the validated comparator parser (parsers/annotation.py and
parsers/annotation_normalise.py), which is used unchanged: format detection,
PyRanges reading, ID/Parent resolution, multi-parent children, GTF parent
synthesis, cross-sequence ID namespacing and CDS-only exon inference all come
from it, so the assessment and the comparator see the same genes, transcripts,
exons and CDS. The comparison schema drops what the comparator does not need;
this module adds it back from the same PyRanges table (no second parser):

    CDS phase              column "Frame" of the record (GFF column 8)
    UTR records            five_prime_UTR / three_prime_UTR / UTR features
    start/stop codons      start_codon / stop_codon features (GTF)
    exceptions             transl_except, exception, ribosomal_slippage,
                           transl_table attributes; Selenocysteine features
    partial markers        tags cds_start_NF, cds_end_NF, mRNA_start_NF,
                           mRNA_end_NF; attributes partial, start_range, end_range
    biotypes               original gene/transcript biotype kept beside the
                           normalised class (definitions.class_of); GFF3 values
                           percent-decoded here (the comparator parser keeps
                           them as written), counted in
                           parse_diagnostics["percent_decoded_biotypes"]

Coordinates stay zero-based half-open internally (Start = GFF start - 1); output
tables convert to one-based inclusive. Nothing is repaired: records that cannot
be linked to a transcript are counted, not guessed.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from urllib.parse import unquote

import numpy as np
import pandas as pd

from ensembl.genes.annotation_qc.assessment.definitions import class_of
from ensembl.genes.annotation_qc.parsers.annotation import (
    _read_raw_columns,
    detect_annotation_format,
    parse_gff3,
    parse_gtf,
)
from ensembl.genes.annotation_qc.parsers.annotation_normalise import (
    normalise_gff3,
    normalise_gtf,
    normalise_tiberius,
)

UTR5_TYPES = frozenset({"five_prime_UTR", "five_prime_utr", "5UTR", "5'UTR"})
UTR3_TYPES = frozenset({"three_prime_UTR", "three_prime_utr", "3UTR", "3'UTR"})
UTR_TYPES = frozenset({"UTR", "utr"}) | UTR5_TYPES | UTR3_TYPES
CODON_TYPES = frozenset({"start_codon", "stop_codon"})
SECYS_TYPES = frozenset(
    {"Selenocysteine", "selenocysteine", "stop_codon_redefined_as_selenocysteine"}
)
EXTRA_TYPES = UTR_TYPES | CODON_TYPES | SECYS_TYPES
EXCEPTION_ATTRIBUTES = ("transl_except", "exception", "ribosomal_slippage", "transl_table")
PARTIAL_ATTRIBUTES = ("partial", "start_range", "end_range")
CDS_START_TAGS = frozenset({"cds_start_NF"})
CDS_END_TAGS = frozenset({"cds_end_NF"})
MRNA_TAGS = frozenset({"mRNA_start_NF", "mRNA_end_NF"})
_PREFIX = re.compile(r"^(?:gene|transcript|chromosome|mRNA):")


@dataclass
class AnnotationModel:
    """Tables of one annotation (zero-based half-open coordinates)."""

    path: str
    format: str
    genes: pd.DataFrame
    transcripts: pd.DataFrame
    exons: pd.DataFrame
    cds: pd.DataFrame
    extras: pd.DataFrame
    parse_diagnostics: dict
    seqname_map_applied: dict = field(default_factory=dict)

    def sequences(self) -> set[str]:
        return set(self.genes["seqid"]) | set(self.transcripts["seqid"])

    def subset(self, seqids: set[str]) -> "AnnotationModel":
        """The same model restricted to records on ``seqids`` (an analysis scope)."""
        keep = lambda t: t[t["seqid"].isin(seqids)].reset_index(drop=True)  # noqa: E731
        return AnnotationModel(
            self.path, self.format, keep(self.genes), keep(self.transcripts), keep(self.exons),
            keep(self.cds), keep(self.extras), dict(self.parse_diagnostics), dict(self.seqname_map_applied),
        )


def _attr(raw: pd.DataFrame, name: str, rows) -> pd.Series:
    if name not in raw.columns:
        return pd.Series("", index=range(len(rows)), dtype=object)
    values = raw[name].iloc[rows].astype(object)
    return values.where(values.notna(), "").astype(str).str.strip().reset_index(drop=True)


def _read(path: str, fmt: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(raw PyRanges table, normalised comparison table) using the comparator parser."""
    if fmt == "gff3":
        raw = pd.DataFrame(parse_gff3(path))
        return raw, normalise_gff3(raw)
    raw = pd.DataFrame(parse_gtf(path, duplicate_attr=True))
    if fmt == "gtf":
        return raw, normalise_gtf(raw)
    raw = raw.reset_index(drop=True)
    return raw, normalise_tiberius(raw, _read_raw_columns(path))


def _split_values(text: str) -> set[str]:
    return {v.strip() for v in re.split(r"[,;]", text or "") if v.strip()}


def load_annotation(
    path: str, format_hint: str = "auto", seqname_map: dict | None = None
) -> AnnotationModel:
    """
    Parse one annotation into the shared model.

    Raises ValueError (from the comparator parser) when parent-child
    relationships cannot be resolved; the caller records it as a failed input.
    """
    fmt = detect_annotation_format(path) if format_hint == "auto" else format_hint
    raw, norm = _read(path, fmt)
    raw = raw.reset_index(drop=True)
    diagnostics = dict(norm.attrs.get("parse_diagnostics", {}))
    diagnostics["format"] = fmt

    genes = norm[norm["Feature"] == "gene"].copy()
    transcripts = norm[norm["Feature"] == "transcript"].copy()
    exons = norm[norm["Feature"] == "exon"].copy()
    cds = norm[norm["Feature"] == "CDS"].copy()
    if fmt == "gff3":
        diagnostics["percent_decoded_biotypes"] = _decode_biotypes(genes, transcripts, exons, cds)

    # CDS phase from the same record (record_index is the row of the PyRanges table).
    frame = raw["Frame"] if "Frame" in raw.columns else pd.Series(".", index=raw.index)
    phase_text = frame.astype(object).where(frame.notna(), ".").astype(str).str.strip()
    cds["phase"] = phase_text.iloc[cds["record_index"].to_numpy()].to_numpy()

    # Attributes of transcripts and their children (exceptions, partial markers).
    transcripts = _transcript_attributes(raw, transcripts, exons, cds, fmt)

    # Extra features (UTR, start/stop codon, selenocysteine), linked to transcripts.
    extras, unlinked = _extra_features(raw, fmt, transcripts)
    diagnostics["extra_feature_rows"] = int(len(extras))
    diagnostics["extra_feature_rows_unlinked"] = unlinked

    model = _assemble(path, fmt, genes, transcripts, exons, cds, extras, diagnostics)
    if seqname_map:
        model = _apply_seqname_map(model, seqname_map)
    return model


def _decode_biotypes(*frames: pd.DataFrame) -> int:
    """
    Percent-decode GFF3 biotype values in place (frames: genes, transcripts, then
    their children); returns the number of gene and transcript records whose own
    biotype changed.

    GFF3 column-9 values are percent-encoded (biotype=protein%5Fcoding means
    protein_coding). The shared comparator parser keeps them as written, and the
    comparator is left unchanged; the assessment decodes them here, as it does for
    the exception attributes, so encoded and plain spellings get the same class.
    """
    changed = 0
    for i, frame in enumerate(frames):
        for column in ("gene_biotype", "transcript_biotype"):
            if column not in frame.columns:
                continue
            values = frame[column].astype(str)
            encoded = values.str.contains("%", regex=False)
            if encoded.any():
                decoded = values[encoded].map(unquote)
                if (i, column) in ((0, "gene_biotype"), (1, "transcript_biotype")):  # own values only
                    changed += int((decoded != values[encoded]).sum())
                frame.loc[encoded, column] = decoded
    return changed


def _transcript_attributes(raw, transcripts, exons, cds, fmt) -> pd.DataFrame:
    tx_rows = transcripts["record_index"].to_numpy()
    child = pd.concat(
        [exons[["transcript_id", "record_index"]], cds[["transcript_id", "record_index"]]]
    )
    child = child[child["record_index"] >= 0]
    transcripts = transcripts.copy()
    valid_tx = tx_rows >= 0
    for name in EXCEPTION_ATTRIBUTES + PARTIAL_ATTRIBUTES:
        own = pd.Series("", index=transcripts.index, dtype=object)
        if name in raw.columns:
            idx = tx_rows[valid_tx]
            own.loc[transcripts.index[valid_tx]] = _attr(raw, name, idx).to_numpy()
            values = _attr(raw, name, child["record_index"].to_numpy())
            values.index = child.index
            from_children = (
                pd.DataFrame({"t": child["transcript_id"], "v": values})
                .query("v != ''")
                .drop_duplicates()
                .groupby("t")["v"]
                .agg(lambda v: ";".join(sorted(set(v))))
            )
            merged = transcripts["transcript_id"].map(from_children).fillna("")
            own = (own + ";" + merged).str.strip(";")
            if fmt == "gff3":  # GFF3 values are percent-encoded (e.g. %2C for a comma)
                own = own.map(unquote)
        transcripts[f"attr_{name}"] = own
    return transcripts


def _extra_features(raw: pd.DataFrame, fmt: str, transcripts: pd.DataFrame):
    rows = np.flatnonzero(raw["Feature"].astype(str).isin(EXTRA_TYPES).to_numpy())
    columns = ["transcript_id", "seqid", "Start", "End", "Strand", "kind", "source_feature"]
    if len(rows) == 0:
        return pd.DataFrame(columns=columns), 0
    sub = raw.iloc[rows].reset_index(drop=True)
    seq = sub["Chromosome"].astype(str)
    if fmt == "gff3":
        parents = _attr(raw, "Parent", rows).str.split(",")
        frame = pd.DataFrame({"row": range(len(sub)), "parent": parents}).explode("parent")
        frame["parent"] = frame["parent"].fillna("").str.strip().str.replace(_PREFIX, "", regex=True)
        key_tx = transcripts.set_index(["Chromosome", "ID"])["transcript_id"]
    else:
        frame = pd.DataFrame(
            {"row": range(len(sub)), "parent": _attr(raw, "transcript_id", rows)}
        )
        key_tx = transcripts.set_index(["Chromosome", "original_transcript_id"])[
            "transcript_id"
        ]
    key_tx = key_tx[~key_tx.index.duplicated()]
    frame["seq"] = seq.iloc[frame["row"].to_numpy()].to_numpy()
    frame["transcript_id"] = key_tx.reindex(
        pd.MultiIndex.from_arrays([frame["seq"], frame["parent"]])
    ).to_numpy()
    unlinked = int(frame["transcript_id"].isna().sum())
    frame = frame.dropna(subset=["transcript_id"])
    feature = sub["Feature"].astype(str).iloc[frame["row"].to_numpy()].to_numpy()
    kind = np.select(
        [
            np.isin(feature, list(UTR5_TYPES)),
            np.isin(feature, list(UTR3_TYPES)),
            np.isin(feature, list(UTR_TYPES)),
            feature == "start_codon",
            feature == "stop_codon",
        ],
        ["utr5", "utr3", "utr", "start_codon", "stop_codon"],
        default="selenocysteine",
    )
    out = pd.DataFrame(
        {
            "transcript_id": frame["transcript_id"].to_numpy(),
            "seqid": frame["seq"].to_numpy(),
            "Start": sub["Start"].iloc[frame["row"].to_numpy()].astype("int64").to_numpy(),
            "End": sub["End"].iloc[frame["row"].to_numpy()].astype("int64").to_numpy(),
            "Strand": sub["Strand"].astype(str).iloc[frame["row"].to_numpy()].to_numpy(),
            "kind": kind,
            "source_feature": feature,
        }
    )
    return out[columns], unlinked


def _assemble(path, fmt, genes, transcripts, exons, cds, extras, diagnostics):
    # Per-transcript structure flags.
    inferred = set(exons.loc[exons["source_feature"] == "inferred_exon_from_CDS", "transcript_id"])
    has_cds = set(cds["transcript_id"])
    has_exon = set(exons["transcript_id"])
    tags = transcripts["tags"].fillna("").map(_split_values)
    t = pd.DataFrame(
        {
            "transcript_id": transcripts["transcript_id"].to_numpy(),
            "original_transcript_id": transcripts["original_transcript_id"].to_numpy(),
            "gene_id": transcripts["gene_id"].to_numpy(),
            "seqid": transcripts["Chromosome"].to_numpy(),
            "Start": transcripts["Start"].to_numpy(),
            "End": transcripts["End"].to_numpy(),
            "Strand": transcripts["Strand"].to_numpy(),
            "source_feature": transcripts["source_feature"].to_numpy(),
            "transcript_biotype": transcripts["transcript_biotype"].to_numpy(),
            "gene_biotype": transcripts["gene_biotype"].to_numpy(),
            "tags": transcripts["tags"].fillna("").to_numpy(),
        }
    )
    for name in EXCEPTION_ATTRIBUTES + PARTIAL_ATTRIBUTES:
        t[f"attr_{name}"] = transcripts[f"attr_{name}"].to_numpy()
    t["has_cds"] = t["transcript_id"].isin(has_cds)
    t["exon_source"] = np.where(
        t["transcript_id"].isin(inferred),
        "inferred_from_cds",
        np.where(t["transcript_id"].isin(has_exon), "annotated", "none"),
    )
    t["annotation_type"] = np.select(
        [
            t["exon_source"] == "inferred_from_cds",
            t["has_cds"] & (t["exon_source"] == "annotated"),
            ~t["has_cds"] & (t["exon_source"] == "annotated"),
        ],
        ["cds_only", "full", "noncoding"],
        default="no_exons",
    )
    tag_sets = list(tags)
    t["tag_cds_start_nf"] = [bool(s & CDS_START_TAGS) for s in tag_sets]
    t["tag_cds_end_nf"] = [bool(s & CDS_END_TAGS) for s in tag_sets]
    t["tag_mrna_nf"] = [";".join(sorted(s & MRNA_TAGS)) for s in tag_sets]
    t["canonical_tag"] = [("Ensembl_canonical" in s) for s in tag_sets]
    secys = set(extras.loc[extras["kind"] == "selenocysteine", "transcript_id"])
    exception_text = t[[f"attr_{n}" for n in EXCEPTION_ATTRIBUTES]].agg(
        lambda r: ";".join(f"{n}={v}" for n, v in zip(EXCEPTION_ATTRIBUTES, r) if v), axis=1
    ) if len(t) else pd.Series([], dtype=object)
    t["documented_exception"] = [
        ";".join(x for x in (text, "Selenocysteine_feature" if tid in secys else "") if x)
        for text, tid in zip(exception_text, t["transcript_id"])
    ]
    tx_class = [
        class_of(bt or gbt, hc)
        for bt, gbt, hc in zip(t["transcript_biotype"], t["gene_biotype"], t["has_cds"])
    ]
    t["transcript_class"] = [c for c, _ in tx_class]
    t["transcript_class_source"] = [s for _, s in tx_class]

    gene_has_cds = set(t.loc[t["has_cds"], "gene_id"])
    g = pd.DataFrame(
        {
            "gene_id": genes["gene_id"].to_numpy(),
            "original_gene_id": genes["original_gene_id"].to_numpy(),
            "seqid": genes["Chromosome"].to_numpy(),
            "Start": genes["Start"].to_numpy(),
            "End": genes["End"].to_numpy(),
            "Strand": genes["Strand"].to_numpy(),
            "source_feature": genes["source_feature"].to_numpy(),
            "gene_biotype": genes["gene_biotype"].to_numpy(),
        }
    )
    gene_class = [class_of(b, gid in gene_has_cds) for b, gid in zip(g["gene_biotype"], g["gene_id"])]
    g["gene_class"] = [c for c, _ in gene_class]
    g["gene_class_source"] = [s for _, s in gene_class]
    t["gene_class"] = t["gene_id"].map(g.set_index("gene_id")["gene_class"]).fillna("unclassified")

    e = pd.DataFrame(
        {
            "transcript_id": exons["transcript_id"].to_numpy(),
            "gene_id": exons["gene_id"].to_numpy(),
            "seqid": exons["Chromosome"].to_numpy(),
            "Start": exons["Start"].to_numpy(),
            "End": exons["End"].to_numpy(),
            "Strand": exons["Strand"].to_numpy(),
            "inferred": (exons["source_feature"] == "inferred_exon_from_CDS").to_numpy(),
        }
    )
    c = pd.DataFrame(
        {
            "transcript_id": cds["transcript_id"].to_numpy(),
            "gene_id": cds["gene_id"].to_numpy(),
            "seqid": cds["Chromosome"].to_numpy(),
            "Start": cds["Start"].to_numpy(),
            "End": cds["End"].to_numpy(),
            "Strand": cds["Strand"].to_numpy(),
            "phase": cds["phase"].to_numpy(),
        }
    )
    return AnnotationModel(path, fmt, g, t, e, c, extras.reset_index(drop=True), diagnostics)


def _apply_seqname_map(model: AnnotationModel, mapping: dict) -> AnnotationModel:
    applied = {}
    for table in (model.genes, model.transcripts, model.exons, model.cds, model.extras):
        if table.empty:
            continue
        renamed = table["seqid"].map(lambda s: mapping.get(s, s))
        for old, new in zip(table["seqid"], renamed):
            if old != new:
                applied[old] = new
        table["seqid"] = renamed
    model.seqname_map_applied = dict(sorted(applied.items()))
    return model


def standardized_view(model: AnnotationModel) -> pd.DataFrame:
    """
    The feature branch's standardised annotation table, as a view of the model.

    Columns: Feature, Chromosome, Start, End, Strand, ID, Parent, gene_id,
    transcript_id, biotype, tag, phase, feature_length (zero-based half-open,
    feature_length = End - Start), one row per gene, transcript, exon, CDS and
    annotated UTR record. Built from the shared model; it does not parse files.
    """
    g = model.genes
    t = model.transcripts
    frames = [
        pd.DataFrame(
            {
                "Feature": g["source_feature"],
                "Chromosome": g["seqid"],
                "Start": g["Start"],
                "End": g["End"],
                "Strand": g["Strand"],
                "ID": g["original_gene_id"],
                "Parent": "",
                "gene_id": g["gene_id"],
                "transcript_id": "",
                "biotype": g["gene_biotype"],
                "tag": "",
                "phase": "",
            }
        ),
        pd.DataFrame(
            {
                "Feature": t["source_feature"].replace({"inferred_transcript": "transcript"}),
                "Chromosome": t["seqid"],
                "Start": t["Start"],
                "End": t["End"],
                "Strand": t["Strand"],
                "ID": t["original_transcript_id"],
                "Parent": t["gene_id"],
                "gene_id": t["gene_id"],
                "transcript_id": t["transcript_id"],
                "biotype": t["transcript_biotype"].where(t["transcript_biotype"] != "", t["gene_biotype"]),
                "tag": t["tags"],
                "phase": "",
            }
        ),
    ]
    for feature, table in (("exon", model.exons), ("CDS", model.cds)):
        frames.append(
            pd.DataFrame(
                {
                    "Feature": feature,
                    "Chromosome": table["seqid"],
                    "Start": table["Start"],
                    "End": table["End"],
                    "Strand": table["Strand"],
                    "ID": "",
                    "Parent": table["transcript_id"],
                    "gene_id": table["gene_id"],
                    "transcript_id": table["transcript_id"],
                    "biotype": "",
                    "tag": "",
                    "phase": table["phase"] if feature == "CDS" else "",
                }
            )
        )
    utr = model.extras[model.extras["kind"].isin(["utr5", "utr3"])]
    if not utr.empty:
        gene_of = t.set_index("transcript_id")["gene_id"]
        frames.append(
            pd.DataFrame(
                {
                    "Feature": utr["kind"].map({"utr5": "five_prime_UTR", "utr3": "three_prime_UTR"}),
                    "Chromosome": utr["seqid"],
                    "Start": utr["Start"],
                    "End": utr["End"],
                    "Strand": utr["Strand"],
                    "ID": "",
                    "Parent": utr["transcript_id"],
                    "gene_id": utr["transcript_id"].map(gene_of),
                    "transcript_id": utr["transcript_id"],
                    "biotype": "",
                    "tag": "",
                    "phase": "",
                }
            )
        )
    view = pd.concat(frames, ignore_index=True)
    view["feature_length"] = view["End"] - view["Start"]
    return view
