"""
STAR junction support assessment (component ev_junction_support, policy star_junction_support/1).

Compares annotated junction features (from the M1 gaps table) with the accepted,
normalised STAR observations of the reading stage. Definitions, policy and
vocabularies: assessment/data/junction_support.json (definition 2026-12.j2).

    features     four populations, distinct by (seqid, start, end, strand), one-based
                 inclusive: transcript_intron, cds_splice_junction (subset),
                 unresolved_cds_gap, other_cds_discontinuity
    per source   observation class at the coordinates (qualifying, unique_below_threshold,
                 multimapping_only, no_reads, strand_undefined, opposite_strand,
                 not_observed) and assessability, decided from the source's eligibility,
                 established search scope, verified assembly identity and declared
                 detection limits only -- never from the observation itself
    strata       every source; pooled_all (a feature is supported when one observation
                 of a source that can itself assess it meets the threshold, reads never
                 summed; support from any usable assembly-verified source is counted
                 separately); pooled_independent; pooled_all_excluding_flagged
    variants     unique-read levels (headline 2; 1 and 5), overhang sensitivity,
                 strict length limits
    transcripts  junction-chain classes; single-exon models are not applicable
    observed     every observed junction by coordinate match (exact strand, opposite
                 strand, undefined strand, novel coordinates); novel ones are located
                 relative to the annotation (candidates for investigation only)

Nothing here changes the reader, the observations or an M1 value. Support is
agreement with observations; no qualifying support is never evidence that a
feature is wrong.
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from ensembl.genes.annotation_qc.assessment import contract

SPEC_FILE = Path(__file__).resolve().parents[2] / "data" / "junction_support.json"
KEY = ["seqid", "start", "end", "strand"]
POPULATIONS = ("transcript_intron", "cds_splice_junction", "unresolved_cds_gap", "other_cds_discontinuity")
OTHER_DISCONTINUITY = ("suspected_sequence_correction", "documented_sequence_correction", "cds_gap_spanning_intron")
CHAINS = {"transcript_introns": "transcript_intron", "unresolved_cds_gaps": "unresolved_cds_gap"}
CLASSES = ("qualifying", "unique_below_threshold", "multimapping_only", "no_reads", "strand_undefined",
           "opposite_strand", "not_observed")  # priority order for pooled strata
TRANSCRIPT_CLASSES = ("fully_supported", "partially_supported", "no_qualifying_support", "incompletely_assessable",
                      "not_applicable")
POOLS = ("pooled_all", "pooled_independent", "pooled_all_excluding_flagged")
UNIQUE_BINS = [(0, 0, "0"), (1, 1, "1"), (2, 4, "2-4"), (5, 9, "5-9"), (10, 99, "10-99"), (100, 999, "100-999"),
               (1000, None, ">=1000")]
MOTIF_CLASS_INDEX = {"non_canonical": 0, "GT-AG": 1, "GC-AG": 2, "AT-AC": 3}  # --outSJfilter* value order

FILE_SCHEMAS = {
    "evidence/junction_support/policy.json": "evidence_junction_support_policy/1.0",
    "evidence/junction_support/sources.tsv": "evidence_junction_support_sources/1.0",
    "evidence/junction_support/summary.tsv": "evidence_junction_support_summary/2.0",
    "evidence/junction_support/distributions.tsv": "evidence_junction_support_distributions/1.0",
    "evidence/junction_support/features.tsv.gz": "evidence_junction_support_features/2.0",
    "evidence/junction_support/transcript_summary.tsv": "evidence_junction_support_transcript_summary/2.0",
    "evidence/junction_support/transcripts.tsv.gz": "evidence_junction_support_transcripts/2.0",
    "evidence/junction_support/observed_junctions.tsv.gz": "evidence_junction_support_observed_junctions/1.0",
}
SUMMARY_COLUMNS = [
    "scope", "stratum", "stratum_kind", "population", "variant", "headline", "min_unique_reads", "min_max_overhang",
    "length_limits_policy", "status", "status_reason", "sources", "eligible_features", "assessable", "not_assessable",
    "supported_assessable", "supported_assessable_fraction", "assessable_fraction", "supported_verified_source",
    "qualifying_non_assessing_only", "qualifying_outside_assessable", "identity_basis", "qualifiers",
]
COUNT_COLUMNS = ["assessable", "not_assessable", "supported_assessable", "supported_assessable_fraction",
                 "assessable_fraction", "supported_verified_source", "qualifying_non_assessing_only",
                 "qualifying_outside_assessable"]
DISTRIBUTION_COLUMNS = ["scope", "stratum", "population", "variable", "value", "count", "denominator"]
SOURCE_COLUMNS = [
    "source_id", "eligible", "eligibility_reason", "usability", "usability_reason", "assembly_compatibility",
    "identity_verified", "search_scope", "search_scope_sequences", "min_intron_bp", "max_intron_bp",
    "length_limits_basis", "noncanonical_filter", "two_pass_mode", "junction_database", "junction_database_membership",
    "sj_output_filters", "accepted_observations", "content_group", "duplicate_of", "material_group", "library_id",
    "biosample", "run_accession", "strain", "generation_independence", "in_pooled_all", "in_pooled_independent",
    "in_pooled_all_excluding_flagged", "qualifiers", "limitations",
]
TRANSCRIPT_SUMMARY_COLUMNS = ["scope", "stratum", "chain", "min_unique_reads", "status", "status_reason", "class",
                              "transcripts", "denominator"]


@lru_cache(maxsize=None)
def spec() -> dict:
    return json.loads(SPEC_FILE.read_text())


def resolve_policy(overrides: dict | None = None) -> dict:
    """The default policy with validated overrides (None values ignored)."""
    policy = json.loads(json.dumps(spec()["policy"]))
    for key, value in (overrides or {}).items():
        if value is None:
            continue
        if key not in policy:
            raise ValueError(f"unknown junction support policy option: {key}")
        policy[key] = value
    head = policy["headline_min_unique_reads"]
    if not isinstance(head, int) or isinstance(head, bool) or head < 1:
        raise ValueError("headline_min_unique_reads must be an integer >= 1")
    levels = policy["unique_read_levels"]
    if not all(isinstance(v, int) and not isinstance(v, bool) and v >= 1 for v in levels):
        raise ValueError("unique_read_levels must be integers >= 1")
    policy["unique_read_levels"] = sorted(set(levels) | {head})
    ovh = policy["overhang_sensitivity_min_bp"]
    if not isinstance(ovh, int) or isinstance(ovh, bool) or ovh < 0:
        raise ValueError("overhang_sensitivity_min_bp must be an integer >= 0")
    if policy["undeclared_length_limits"] not in ("assessable_qualified", "not_assessable"):
        raise ValueError("undeclared_length_limits must be assessable_qualified or not_assessable")
    for key in ("eligible_usability", "verified_assembly_compatibility", "scope_blocking_limitations",
                "sensitivity_excluded_limitations"):
        policy[key] = sorted(set(map(str, policy[key])))
    return policy


def policy_sha256(policy: dict) -> str:
    return hashlib.sha256(json.dumps(policy, sort_keys=True).encode()).hexdigest()


# -- annotated features -------------------------------------------------------------------


def _bool(series: pd.Series) -> pd.Series:
    return series.astype(str).str.lower().isin(["true", "1"])


def _motif_class(motif: pd.Series) -> np.ndarray:
    canonical = set(spec()["assessability"]["canonical_motifs"])
    return np.select([motif.isin(canonical), motif.astype(str) == "unknown"], ["canonical", "unknown"], "non_canonical")


def annotated_features(gaps: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(features, membership): distinct features with population flags; transcript -> feature rows."""
    g = gaps.copy()
    for col in ("start", "end", "length"):
        g[col] = pd.to_numeric(g[col]).astype("int64")
    g["seqid"] = g["seqid"].astype(str)
    cat = g["category"].astype(str)
    parts = [
        g[cat == "annotated_intron"].assign(population="transcript_intron"),
        g[(cat == "annotated_intron") & _bool(g["separates_cds"])].assign(population="cds_splice_junction"),
        g[cat == "unresolved_cds_gap"].assign(population="unresolved_cds_gap"),
        g[cat.isin(OTHER_DISCONTINUITY)].assign(population="other_cds_discontinuity"),
    ]
    rows = pd.concat(parts, ignore_index=True)
    feat = rows.drop_duplicates(KEY).sort_values(KEY, kind="mergesort")[KEY + ["length", "motif"]].reset_index(drop=True)
    feat["motif"] = feat["motif"].fillna("unknown").astype(str)
    feat["motif_class"] = _motif_class(feat["motif"])
    feat["fid"] = np.arange(len(feat))
    rows = rows.merge(feat[KEY + ["fid"]], on=KEY, how="left")
    for pop in POPULATIONS:
        feat[pop] = feat["fid"].isin(set(rows.loc[rows["population"] == pop, "fid"]))
    cats = rows.drop_duplicates(["fid", "category"]).sort_values(["fid", "category"])
    feat["categories"] = feat["fid"].map(cats.groupby("fid")["category"].agg(";".join))
    feat["n_transcripts"] = feat["fid"].map(rows.groupby("fid")["transcript_id"].nunique()).astype("int64")
    membership = rows[["transcript_id", "population", "fid"]].drop_duplicates()
    return feat, membership


# -- sources -------------------------------------------------------------------------------


def _get(record: dict, dotted: str):
    node = record
    for part in dotted.split("."):
        node = node.get(part) if isinstance(node, dict) else None
    return node


def _aux_path(value: str, manifest_dir: str) -> str:
    path = Path(os.path.expanduser(value))
    return os.path.normpath(str(path if path.is_absolute() else Path(manifest_dir) / path))


def _seqname_map(src) -> dict[str, str]:
    value = _get(src.record, "assembly.seqname_map")
    if not value:
        return {}
    mapping = {}
    for line in Path(_aux_path(value, src.declared.manifest_dir)).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.replace(",", "\t").split("\t")
        if len(parts) >= 2:
            mapping[parts[0].strip()] = parts[1].strip()
    return mapping


def _junction_list(src) -> pd.DataFrame:
    """sjdbList.out.tab-style membership list: seqname, first base, last base (one-based), strand."""
    path = _aux_path(_get(src.record, "detection_limits.star.junction_database.junction_list"), src.declared.manifest_dir)
    table = pd.read_csv(path, sep="\t", header=None, comment="#", dtype=str, usecols=[0, 1, 2, 3])
    table.columns = ["seqid", "start", "end", "strand"]
    mapping = _seqname_map(src)
    table["seqid"] = table["seqid"].map(lambda s: mapping.get(s, s))
    table["start"] = table["start"].astype("int64")
    table["end"] = table["end"].astype("int64")
    return table


@dataclass
class SourceAssessment:
    """Per source, arrays aligned with the feature table (fid order)."""
    id: str
    eligible: bool
    eligibility_reason: str
    info: dict
    obs_class: np.ndarray | None = None  # same-strand reads aside: strand class per feature
    unique: np.ndarray | None = None  # unique reads of a same-strand observation (0 otherwise)
    overhang: np.ndarray | None = None
    same_strand: np.ndarray | None = None
    multimapping: np.ndarray | None = None
    assessable: np.ndarray | None = None
    reason: np.ndarray | None = None  # primary non-assessable reason ("" when assessable)
    strict_assessable: np.ndarray | None = None
    strict_reason: np.ndarray | None = None
    qualifiers: list[str] = field(default_factory=list)
    flagged: bool = False


def _eligibility(src, policy) -> tuple[bool, str]:
    if src.registration_status != "registered":
        return False, f"registration_{src.registration_status}"
    if src.processing_state == "read_failed":
        return False, "read_failed"
    if src.processing_state != "compatibility_checked":
        return False, f"processing_state:{src.processing_state}"
    if src.usability not in policy["eligible_usability"]:
        return False, f"usability:{src.usability}" + (f" ({src.usability_reason})" if src.usability_reason else "")
    return True, ""


def _content_groups(sources) -> dict[str, str]:
    groups, out = {}, {}
    for src in sorted(sources, key=lambda s: s.id):
        key = src.content_sha256 or src.sha256 or src.id
        out[src.id] = groups.setdefault(key, src.id)
    return out


def _assess_source(src, sread, feat: pd.DataFrame, policy: dict, annotation_sha256: str, independence: str,
                   content_group: str) -> SourceAssessment:
    eligible, why = _eligibility(src, policy)
    rec = src.record
    limits = rec.get("detection_limits") or {}
    star = limits.get("star") or {}
    db = star.get("junction_database") or {}
    sample = rec.get("sample") or {}
    limitations = set(rec.get("limitations") or []) | set(src.limitations_derived or [])
    info = {
        "source_id": src.id, "eligible": eligible, "eligibility_reason": why, "usability": src.usability,
        "usability_reason": src.usability_reason, "assembly_compatibility": src.assembly_compatibility,
        "min_intron_bp": limits.get("min_intron_bp"), "max_intron_bp": limits.get("max_intron_bp"),
        "length_limits_basis": ";".join(f"{k}={v}" for k, v in sorted((limits.get("limits_basis") or {}).items())),
        "noncanonical_filter": star.get("noncanonical_filter", "not_declared"),
        "two_pass_mode": star.get("two_pass_mode", "not_declared"),
        "junction_database": db.get("status", "not_declared"),
        "sj_output_filters": json.dumps(star["sj_output_filters"], sort_keys=True) if star.get("sj_output_filters") else "",
        "content_group": content_group, "duplicate_of": src.duplicate_of, "material_group": src.material_group,
        "library_id": sample.get("library_id"), "biosample": sample.get("biosample"),
        "run_accession": sample.get("run_accession"), "strain": sample.get("strain"),
        "generation_independence": independence,
        "limitations": ";".join(sorted(limitations)),
    }
    out = SourceAssessment(src.id, eligible, why, info)
    out.flagged = bool(limitations & set(policy["sensitivity_excluded_limitations"]))
    n = len(feat)
    obs = sread.observations if sread is not None else None
    accepted = 0
    if obs is not None and len(obs):
        obs = obs[obs["record_status"] == "accepted"]
        accepted = len(obs)
    info["accepted_observations"] = accepted
    if not eligible:
        info.update(identity_verified=False, search_scope="not_applicable", search_scope_sequences="",
                    junction_database_membership="not_applicable")
        out.assessable = np.zeros(n, bool)
        out.strict_assessable = out.assessable
        out.reason = np.full(n, f"source_not_eligible:{why}", object)
        out.strict_reason = out.reason
        for name in ("unique", "overhang", "multimapping"):
            setattr(out, name, np.zeros(n, "int64"))
        out.same_strand = np.zeros(n, bool)
        out.obs_class = np.full(n, "not_observed", object)
        return out

    # observations at the feature coordinates (at most one accepted record per coordinate pair)
    unique = np.zeros(n, "int64")
    multi = np.zeros(n, "int64")
    overhang = np.zeros(n, "int64")
    strand_cls = np.full(n, "not_observed", object)
    if accepted:
        o = obs[["seqid", "start", "end", "strand", "unique_reads", "multimapping_reads", "max_overhang"]].copy()
        o["seqid"] = o["seqid"].astype(str)
        for col in ("start", "end", "unique_reads", "multimapping_reads", "max_overhang"):
            o[col] = pd.to_numeric(o[col]).astype("int64")
        m = feat[["fid", "seqid", "start", "end", "strand"]].merge(
            o.rename(columns={"strand": "obs_strand"}), on=["seqid", "start", "end"], how="inner")
        if m["fid"].duplicated().any():  # the reader guarantees one accepted record per coordinate pair
            raise ValueError(f"{src.id}: more than one accepted observation at a coordinate pair")
        fid = m["fid"].to_numpy()
        same = (m["obs_strand"] == m["strand"]).to_numpy()
        undefined = (m["obs_strand"] == ".").to_numpy()
        strand_cls[fid] = np.where(same, "same", np.where(undefined, "strand_undefined", "opposite_strand"))
        unique[fid[same]] = m["unique_reads"].to_numpy()[same]
        multi[fid[same]] = m["multimapping_reads"].to_numpy()[same]
        overhang[fid[same]] = m["max_overhang"].to_numpy()[same]
    out.same_strand = strand_cls == "same"
    out.unique, out.multimapping, out.overhang = unique, multi, overhang
    out.obs_class = strand_cls

    # -- assessability (independent of the observations above) --------------------------
    verified = src.assembly_compatibility in policy["verified_assembly_compatibility"]
    info["identity_verified"] = verified
    seq_ok = np.zeros(n, bool)
    seq_reason = np.full(n, "", object)
    searched = limits.get("sequences_searched")
    seqs = sread.sequences if sread is not None and sread.sequences is not None else pd.DataFrame(
        columns=["seqid", "in_assembly", "declared_md5", "search_status"])
    in_fasta = seqs[seqs["in_assembly"] == "yes"]
    if not verified:
        scope, scope_set, global_reason = "none", set(), "assembly_identity_not_verified"
    elif searched is not None:
        scope_set = set(in_fasta.loc[in_fasta["search_status"] != "not_searched", "seqid"].astype(str))
        scope, global_reason = "declared_sequences_searched", "sequence_not_searched"
    elif limitations & set(policy["scope_blocking_limitations"]):
        scope, scope_set, global_reason = "none", set(), "search_scope_provenance_unverified"
    elif src.assembly_compatibility == "fasta_identity_verified":
        scope_set = set(in_fasta["seqid"].astype(str))
        scope, global_reason = "fasta_identity", "sequence_not_searched"
    else:
        scope_set = set(in_fasta.loc[in_fasta["declared_md5"] == "match", "seqid"].astype(str))
        scope, global_reason = "sequence_digests", "sequence_identity_not_verified"
    info["search_scope"] = scope
    info["search_scope_sequences"] = len(scope_set)
    seq_ok[:] = feat["seqid"].isin(scope_set).to_numpy()
    seq_reason[~seq_ok] = global_reason

    length = feat["length"].to_numpy()
    lo, hi = limits.get("min_intron_bp"), limits.get("max_intron_bp")
    len_ok = np.ones(n, bool)
    if lo is not None:
        len_ok &= length >= lo
    if hi is not None:
        len_ok &= length <= hi
    undeclared = lo is None or hi is None
    if undeclared:
        out.qualifiers.append("length_limits_not_declared")

    mclass = feat["motif_class"].to_numpy()
    nc_filter = star.get("noncanonical_filter", "unknown")
    nc_reason = np.full(n, "", object)
    noncanon, unknown_motif = mclass == "non_canonical", mclass == "unknown"
    membership = "not_needed"
    if nc_filter == "None":
        membership = "not_needed (no non-canonical filtering)"
    elif nc_filter == "RemoveNoncanonical":
        nc_reason[noncanon] = "noncanonical_filtered"
    elif nc_filter == "RemoveNoncanonicalUnannotated":
        status = db.get("status", "unknown")
        member = np.zeros(n, bool)
        known = np.zeros(n, bool)  # membership known (member or not)
        if db.get("junction_list"):
            jl = _junction_list(src)
            hit = feat[["fid", "seqid", "start", "end", "strand"]].merge(jl, on=["seqid", "start", "end"],
                                                                        suffixes=("", "_db"))
            hit = hit[(hit["strand_db"] == hit["strand"]) | (hit["strand_db"] == ".")]
            member[hit["fid"].to_numpy()] = True
            known[:] = status == "junction_list"
            known |= member
            membership = "junction_list"
        if status in ("annotation", "annotation_and_pass1") and db.get("annotation_sha256") == annotation_sha256:
            member[:] = True
            known[:] = True
            membership = "assessed_annotation"
        elif status == "none":
            known[:] = True
            membership = "empty (no junction database)"
        elif membership == "not_needed":
            membership = "unknown"
        nc_reason[noncanon & known & ~member] = "noncanonical_unannotated_filtered"
        nc_reason[noncanon & ~known] = "noncanonical_detectability_unknown"
    else:
        nc_reason[noncanon] = "noncanonical_filter_unknown"
    if nc_filter != "None":
        nc_reason[unknown_motif] = "annotated_motif_unknown"
    info["junction_database_membership"] = membership

    # STAR writes a junction outside its database if unique >= CountUniqueMin OR total >= CountTotalMin:
    # a junction below the lowest level may be missing only when both minima are above it
    filters = star.get("sj_output_filters") or {}
    unique_min, total_min = filters.get("outSJfilterCountUniqueMin"), filters.get("outSJfilterCountTotalMin")
    if unique_min or total_min:
        low = min(policy["unique_read_levels"])
        for motif, index in MOTIF_CLASS_INDEX.items():
            u = unique_min[index] if unique_min and index < len(unique_min) else None
            t = total_min[index] if total_min and index < len(total_min) else None
            if (u is None or u > low) and (t is None or t > low) and (u is not None or t is not None):
                out.qualifiers.append(f"output_filter_above_threshold:{motif}:unique>={u if u is not None else 'unknown'}"
                                      f"|total>={t if t is not None else 'unknown'}")

    def combine(strict: bool):
        reason = seq_reason.copy()
        free = reason == ""
        reason[free & ~len_ok] = "outside_declared_intron_length"
        free = reason == ""
        if undeclared and (strict or policy["undeclared_length_limits"] == "not_assessable"):
            reason[free] = "intron_length_limits_not_declared"
            free = reason == ""
        reason[free] = nc_reason[free]
        return reason == "", reason

    out.assessable, out.reason = combine(False)
    out.strict_assessable, out.strict_reason = combine(True)
    return out


# -- strata ---------------------------------------------------------------------------------


@dataclass
class Stratum:
    name: str
    kind: str  # source | pool
    members: list[SourceAssessment]
    status: str = "ok"
    status_reason: str = ""


def _classes(sa_list: list[SourceAssessment], threshold: int, n: int) -> np.ndarray:
    """Best observation class over the members (CLASSES priority)."""
    rank = np.full(n, len(CLASSES) - 1)
    for sa in sa_list:
        cls = np.where(sa.same_strand,
                       np.where(sa.unique >= threshold, "qualifying",
                                np.where(sa.unique >= 1, "unique_below_threshold",
                                         np.where(sa.multimapping >= 1, "multimapping_only", "no_reads"))),
                       sa.obs_class)
        r = pd.Series(cls).map({c: i for i, c in enumerate(CLASSES)}).to_numpy()
        rank = np.minimum(rank, r)
    return np.asarray(CLASSES, dtype=object)[rank]


@dataclass
class Pool:
    """Per feature over the member sources of a stratum."""
    assess: np.ndarray  # assessable by at least one member
    qual: np.ndarray  # a qualifying observation from any member
    qual_assessing: np.ndarray  # ... from a member that can itself assess the feature (primary support)
    qual_verified: np.ndarray  # ... from a member with verified assembly identity (informative)

    @property
    def supported(self) -> np.ndarray:
        return self.assess & self.qual_assessing


def _pool_arrays(members, threshold, overhang_min, strict, n) -> Pool:
    p = Pool(*(np.zeros(n, bool) for _ in range(4)))
    for sa in members:
        a = sa.strict_assessable if strict else sa.assessable
        q = sa.same_strand & (sa.unique >= threshold)
        if overhang_min is not None:
            q &= sa.overhang >= overhang_min
        p.assess |= a
        p.qual |= q
        p.qual_assessing |= a & q
        if sa.info.get("identity_verified"):
            p.qual_verified |= q
    return p


def _reasons(members, strict, n) -> np.ndarray:
    """Sorted distinct non-assessable reasons over the members ("" where none), via bit flags."""
    arrays = [(sa.strict_reason if strict else sa.reason) for sa in members]
    if not arrays:
        return np.full(n, "", object)
    if len(arrays) == 1:
        return arrays[0].astype(object)
    vocab = sorted({v for arr in arrays for v in pd.unique(arr) if v})
    bits = np.zeros(n, "int64")
    for arr in arrays:
        codes = pd.Series(arr).map({v: 1 << i for i, v in enumerate(vocab)}).fillna(0).astype("int64").to_numpy()
        bits |= codes
    labels = {b: ";".join(v for i, v in enumerate(vocab) if b >> i & 1) for b in pd.unique(bits)}
    return pd.Series(bits).map(labels).to_numpy(object)


def _identity_basis(members, policy) -> str:
    levels = {sa.info["assembly_compatibility"] for sa in members}
    if not levels:
        return ""
    return "verified" if levels <= set(policy["verified_assembly_compatibility"]) else (
        "unverified" if not levels & set(policy["verified_assembly_compatibility"]) else "mixed")


def _bin(values: np.ndarray) -> np.ndarray:
    out = np.full(len(values), "", object)
    for low, high, label in UNIQUE_BINS:
        mask = values >= low if high is None else (values >= low) & (values <= high)
        out[mask] = label
    return out


# -- assessment -----------------------------------------------------------------------------


@dataclass
class Result:
    policy: dict
    sources: pd.DataFrame
    summary: pd.DataFrame
    distributions: pd.DataFrame
    features: pd.DataFrame
    transcript_summary: pd.DataFrame
    transcripts: pd.DataFrame
    observed: pd.DataFrame
    record: dict


def assess(reg, reading, relations: pd.DataFrame, gaps: pd.DataFrame, transcripts: pd.DataFrame,
           genes: pd.DataFrame, annotation_sha256: str, scopes: dict[str, set[str] | None],
           policy: dict) -> Result:
    """scopes: {"all": None, scope_id: sequences}; policy: resolve_policy(...)."""
    feat, membership = annotated_features(gaps)
    n = len(feat)
    star = [s for s in reg.sources if s.declared.format == "star_sj"]
    independence = dict(zip(relations["source_id"], relations["generation_independence"])) if len(relations) else {}
    groups = _content_groups(star)
    assessments = [
        _assess_source(src, reading.by_source.get(src.id) if reading is not None else None, feat, policy,
                       annotation_sha256, independence.get(src.id, "unknown"), groups[src.id])
        for src in sorted(star, key=lambda s: s.id)
    ]
    eligible = [sa for sa in assessments if sa.eligible]
    strata = [Stratum(sa.id, "source", [sa], "ok" if sa.eligible else "not_eligible", sa.eligibility_reason)
              for sa in assessments]
    pooled_all = Stratum("pooled_all", "pool", eligible)
    indep = [sa for sa in eligible if sa.info["generation_independence"] == "independent"]
    pooled_ind = Stratum("pooled_independent", "pool", indep)
    unflagged = [sa for sa in eligible if not sa.flagged]
    excl = Stratum("pooled_all_excluding_flagged", "pool", unflagged)
    if not eligible:
        for st in (pooled_all, pooled_ind, excl):
            st.status, st.status_reason = "not_available", "no_eligible_source"
    else:
        if not indep:
            counts = pd.Series([sa.info["generation_independence"] for sa in eligible]).value_counts().sort_index()
            pooled_ind.status = "not_available"
            pooled_ind.status_reason = "no_independent_source (" + ";".join(f"{k}:{v}" for k, v in counts.items()) + ")"
        flagged = [sa.id for sa in eligible if sa.flagged]
        if not unflagged:
            excl.status, excl.status_reason = "not_available", "every eligible source is flagged"
        elif not flagged:
            excl.status_reason = "no flagged source: identical to pooled_all"
        else:
            excl.status_reason = "excluded: " + ";".join(flagged)
    strata += [pooled_all, pooled_ind, excl]
    for sa in assessments:
        sa.info["in_pooled_all"] = sa in eligible
        sa.info["in_pooled_independent"] = sa in indep
        sa.info["in_pooled_all_excluding_flagged"] = sa in unflagged
        sa.info["qualifiers"] = ";".join(sa.qualifiers)

    head = policy["headline_min_unique_reads"]
    ovh = policy["overhang_sensitivity_min_bp"]
    variants = [(f"unique_reads>={t}", t, None, False, t == head) for t in policy["unique_read_levels"]]
    variants += [(f"overhang>={ovh}", head, ovh, False, False), ("strict_length", head, None, True, False)]
    pop_masks = {pop: feat[pop].to_numpy() for pop in POPULATIONS}
    scope_masks = {scope: (np.ones(n, bool) if seqs is None else feat["seqid"].isin(seqs).to_numpy())
                   for scope, seqs in scopes.items()}

    summary, dist = [], []
    cache, reason_cache = {}, {}
    for st in strata:
        ids = ";".join(sa.id for sa in st.members)
        qualifiers = ";".join(sorted({q for sa in st.members for q in sa.qualifiers}))
        basis = _identity_basis(st.members, policy) if st.status == "ok" else ""
        for scope, smask in scope_masks.items():
            for pop in POPULATIONS:
                mask = smask & pop_masks[pop]
                total = int(mask.sum())
                for vname, t, omin, strict, is_head in variants:
                    row = {"scope": scope, "stratum": st.name, "stratum_kind": st.kind, "population": pop,
                           "variant": vname, "headline": is_head, "min_unique_reads": t,
                           "min_max_overhang": omin if omin is not None else "",
                           "length_limits_policy": "strict" if strict else policy["undeclared_length_limits"],
                           "status": st.status, "status_reason": st.status_reason, "sources": ids,
                           "eligible_features": total, "identity_basis": basis, "qualifiers": qualifiers}
                    if st.status == "ok":
                        key = (st.name, t, omin, strict)
                        if key not in cache:
                            cache[key] = _pool_arrays(st.members, t, omin, strict, n)
                        p = cache[key]
                        a = p.assess
                        assessable = int((a & mask).sum())
                        supported = int((p.supported & mask).sum())
                        row.update(
                            assessable=assessable, not_assessable=total - assessable, supported_assessable=supported,
                            supported_assessable_fraction=round(supported / assessable, 6) if assessable else "",
                            assessable_fraction=round(assessable / total, 6) if total else "",
                            supported_verified_source=int((a & p.qual_verified & mask).sum()),
                            qualifying_non_assessing_only=int((a & p.qual & ~p.qual_assessing & mask).sum()),
                            qualifying_outside_assessable=int((~a & p.qual & mask).sum()),
                        )
                    else:  # explicit missing state: no counts for an unavailable stratum
                        row.update({k: "" for k in COUNT_COLUMNS})
                    summary.append(row)
                if st.status != "ok" or not total:
                    continue
                a = cache[(st.name, head, None, False)].assess
                if st.name not in reason_cache:
                    reason_cache[st.name] = (_reasons(st.members, False, n), _classes(st.members, head, n))
                reasons, cls = reason_cache[st.name]
                values = np.where(a, "assessable", reasons)[mask]
                dist += _counts(scope, st.name, pop, "assessability", values, total)
                dist += _counts(scope, st.name, pop, "observation_class", cls[mask], total)
                amask = mask & a
                dist += _counts(scope, st.name, pop, "observation_class_assessable", cls[amask], int(amask.sum()))
                best = np.max(np.vstack([np.where(sa.same_strand, sa.unique, -1) for sa in st.members]), axis=0)
                seen = mask & (best >= 0)
                dist += _counts(scope, st.name, pop, "max_unique_reads_same_strand", _bin(best[seen]), int(seen.sum()))

    features_out = _feature_table(feat, assessments, strata, policy)
    tsum, tx = _transcripts(feat, membership, transcripts, strata, scopes, policy, cache)
    observed, odist = _observed(feat, eligible, genes, reading, policy, scopes)
    dist += odist
    sources_table = pd.DataFrame([sa.info for sa in assessments], columns=SOURCE_COLUMNS)
    summary_df = pd.DataFrame(summary, columns=SUMMARY_COLUMNS)
    record = _record(policy, summary_df, strata, assessments)
    return Result(policy, sources_table, summary_df, pd.DataFrame(dist, columns=DISTRIBUTION_COLUMNS), features_out,
                  tsum, tx, observed, record)


def _counts(scope, stratum, pop, variable, values, denominator) -> list[dict]:
    counts = pd.Series(values, dtype=object).value_counts()
    return [{"scope": scope, "stratum": stratum, "population": pop, "variable": variable, "value": v,
             "count": int(c), "denominator": denominator} for v, c in sorted(counts.items())]


def _feature_table(feat, assessments, strata, policy) -> pd.DataFrame:
    head = policy["headline_min_unique_reads"]
    ovh = policy["overhang_sensitivity_min_bp"]
    n = len(feat)
    out = feat[KEY + ["length", "motif", "motif_class", "categories", "n_transcripts"]].copy()
    pops = pd.DataFrame({p: np.where(feat[p], p, "") for p in POPULATIONS})
    out["populations"] = pops.apply(lambda r: ";".join(v for v in r if v), axis=1) if n else pd.Series(dtype=str)
    by_name = {st.name: st for st in strata}
    pool = by_name["pooled_all"]
    for st_name, prefix in (("pooled_all", "pooled_all"), ("pooled_independent", "pooled_independent"),
                            ("pooled_all_excluding_flagged", "excluding_flagged")):
        st = by_name[st_name]
        if st.status != "ok":
            out[f"{prefix}_status"] = "not_available"
            continue
        p = _pool_arrays(st.members, head, None, False, n)
        out[f"{prefix}_status"] = np.select(
            [p.supported, p.assess & p.qual, p.assess, p.qual],
            ["supported", "qualifying_non_assessing_only", "no_qualifying_support", "qualifying_outside_assessable"],
            "not_assessable")
    if pool.status == "ok":
        members = pool.members
        out["pooled_all_class"] = _classes(members, head, n)
        reasons = _reasons(members, False, n)
        a = _pool_arrays(members, head, None, False, n).assess
        out["pooled_all_not_assessable_reasons"] = np.where(a, "", reasons)
        out["max_unique_reads_same_strand"] = np.max(np.vstack([np.where(sa.same_strand, sa.unique, 0)
                                                               for sa in members]), axis=0)
        for t in policy["unique_read_levels"]:  # primary: a source that can assess the feature
            out[f"supported_unique>={t}"] = _pool_arrays(members, t, None, False, n).supported
        out[f"supported_overhang>={ovh}"] = _pool_arrays(members, head, ovh, False, n).supported
        for t in policy["unique_read_levels"]:  # any eligible source (observation-level, informative)
            out[f"qualifies_unique>={t}"] = _pool_arrays(members, t, None, False, n).qual
        quals = {sa.id: sa.same_strand & (sa.unique >= head) for sa in members}
        out["qualifying_sources"] = _join_ids(quals, n)
        out["qualifying_assessing_sources"] = _join_ids({sa.id: quals[sa.id] & sa.assessable for sa in members}, n)
        for label, attr in (("content_groups", "content_group"), ("material_groups", "material_group"),
                            ("libraries", "library_id"), ("biosamples", "biosample")):
            out[f"n_{label}"] = _distinct(members, quals, attr, n)
        out["n_sources_library_unknown"] = _unknown(members, quals, "library_id", n)
        out["n_sources_biosample_unknown"] = _unknown(members, quals, "biosample", n)
    per = []
    for sa in assessments:
        if not sa.eligible:
            continue
        cls = _classes([sa], head, n)
        per.append(pd.Series(sa.id + ":" + cls.astype(str) + ":" + sa.unique.astype(str) + ":"
                             + np.where(sa.assessable, "A", sa.reason.astype(str))))
    out["per_source"] = pd.concat(per, axis=1).apply(";".join, axis=1) if per and n else ""
    return out


def _join_ids(flags: dict[str, np.ndarray], n: int) -> np.ndarray:
    out = np.full(n, "", object)
    for sid, flag in flags.items():
        out = np.where(flag, np.where(out == "", sid, out + ";" + sid), out)
    return out


def _by_content_group(members, quals, n) -> list[tuple[dict, np.ndarray]]:
    """(representative info, qualifies) per content group: identical files and identical normalised
    content count once, with the metadata of the group's first source (by id)."""
    groups: dict[str, tuple[dict, np.ndarray]] = {}
    for sa in sorted(members, key=lambda m: m.id):
        g = sa.info["content_group"]
        info, flag = groups.get(g, (sa.info, np.zeros(n, bool)))
        groups[g] = (info, flag | quals[sa.id])
    return list(groups.values())


def _distinct(members, quals, attr, n) -> np.ndarray:
    """Distinct declared values of attr over qualifying content groups (undeclared values not counted)."""
    values: dict[str, np.ndarray] = {}
    for info, flag in _by_content_group(members, quals, n):
        key = info.get(attr) if attr != "content_group" else info["content_group"]
        if key:
            values[key] = values.get(key, np.zeros(n, bool)) | flag
    return np.sum(np.vstack(list(values.values())), axis=0) if values else np.zeros(n, "int64")


def _unknown(members, quals, attr, n) -> np.ndarray:
    """Qualifying content groups whose representative does not declare attr."""
    flags = [flag for info, flag in _by_content_group(members, quals, n) if not info.get(attr)]
    return np.sum(np.vstack(flags), axis=0) if flags else np.zeros(n, "int64")


def _transcript_class(n_feat, n_assess, n_supp) -> np.ndarray:
    return np.select(
        [n_feat == 0, n_assess < n_feat, n_supp == n_feat, n_supp > 0],
        ["not_applicable", "incompletely_assessable", "fully_supported", "partially_supported"],
        "no_qualifying_support",
    )


def _transcripts(feat, membership, transcripts, strata, scopes, policy, cache):
    head = policy["headline_min_unique_reads"]
    n = len(feat)
    tx = transcripts[["transcript_id", "gene_id", "seqid", "strand", "annotation_type"]].copy()
    tx["seqid"] = tx["seqid"].astype(str)
    rows, tables = [], []
    for chain, pop in CHAINS.items():
        domain = tx if chain == "transcript_introns" else tx[tx["annotation_type"] == "cds_only"]
        mem = membership[membership["population"] == pop]
        fid = mem["fid"].to_numpy()
        base = domain[["transcript_id", "gene_id", "seqid", "strand"]].copy()
        base["chain"] = chain
        base["features"] = base["transcript_id"].map(mem.groupby("transcript_id").size()).fillna(0).astype("int64")
        per_stratum = {}
        for st in strata:
            if st.status != "ok":
                continue
            key = (st.name, head, None, False)
            p = cache.get(key) or _pool_arrays(st.members, head, None, False, n)
            frame = pd.DataFrame({"transcript_id": mem["transcript_id"].to_numpy(), "a": p.assess[fid],
                                  "s": p.supported[fid], "o": (~p.assess & p.qual)[fid]})
            agg = frame.groupby("transcript_id")[["a", "s", "o"]].sum()
            n_a = base["transcript_id"].map(agg["a"]).fillna(0).astype("int64").to_numpy()
            n_s = base["transcript_id"].map(agg["s"]).fillna(0).astype("int64").to_numpy()
            n_o = base["transcript_id"].map(agg["o"]).fillna(0).astype("int64").to_numpy()
            per_stratum[st.name] = (n_a, n_s, n_o, _transcript_class(base["features"].to_numpy(), n_a, n_s))
        for scope, seqs in scopes.items():
            smask = np.ones(len(base), bool) if seqs is None else base["seqid"].isin(seqs).to_numpy()
            for st in strata:
                common = {"scope": scope, "stratum": st.name, "chain": chain, "min_unique_reads": head}
                if st.status != "ok":
                    rows.append({**common, "status": st.status, "status_reason": st.status_reason, "class": "",
                                 "transcripts": "", "denominator": int(smask.sum())})
                    continue
                cls = per_stratum[st.name][3][smask]
                applicable = int((cls != "not_applicable").sum())
                for c in TRANSCRIPT_CLASSES:
                    rows.append({**common, "status": "ok", "status_reason": "", "class": c,
                                 "transcripts": int((cls == c).sum()),
                                 "denominator": int(smask.sum()) if c == "not_applicable" else applicable})
        for st_name, prefix in (("pooled_all", "pooled_all"), ("pooled_independent", "pooled_independent"),
                                ("pooled_all_excluding_flagged", "excluding_flagged")):
            if st_name in per_stratum:
                n_a, n_s, n_o, cls = per_stratum[st_name]
                if st_name == "pooled_all":
                    base["pooled_all_assessable"] = n_a
                    base["pooled_all_supported"] = n_s
                    base["pooled_all_qualifying_outside_assessable"] = n_o
                base[f"{prefix}_class"] = cls
            else:
                if st_name == "pooled_all":
                    base["pooled_all_assessable"] = base["pooled_all_supported"] = ""
                    base["pooled_all_qualifying_outside_assessable"] = ""
                base[f"{prefix}_class"] = "not_available"
        tables.append(base)
    table = pd.concat(tables, ignore_index=True).sort_values(["chain", "seqid", "transcript_id"], kind="mergesort")
    return pd.DataFrame(rows, columns=TRANSCRIPT_SUMMARY_COLUMNS), table.reset_index(drop=True)


OBSERVED_COLUMNS = ["seqid", "start", "end", "strand", "motif", "coordinate_match", "annotated_strands",
                    "location_class", "n_content_groups", "n_qualifying_content_groups", "qualifies_headline",
                    "max_unique_reads", "max_multimapping_reads", "max_overhang", "star_annotated_any", "sources",
                    "only_flagged_sources"]
COORDINATE_MATCHES = ("exact_strand_match", "opposite_strand_coordinate_match", "undefined_strand_coordinate_match",
                      "novel_coordinates")


def _observed(feat, eligible, genes, reading, policy, scopes):
    """Every distinct accepted observation of an eligible source, classed by its coordinate relation to the
    annotated features (exact strand / opposite strand / undefined strand / novel coordinates)."""
    head = policy["headline_min_unique_reads"]
    frames = []
    for sa in eligible:
        obs = reading.by_source[sa.id].observations
        obs = obs[obs["record_status"] == "accepted"]
        frames.append(obs[["seqid", "start", "end", "strand", "motif", "star_annotated", "unique_reads",
                           "multimapping_reads", "max_overhang"]].assign(source_id=sa.id,
                                                                         content_group=sa.info["content_group"],
                                                                         flagged=sa.flagged))
    if not frames:
        return pd.DataFrame(columns=OBSERVED_COLUMNS), []
    o = pd.concat(frames, ignore_index=True)
    if o.empty:
        return pd.DataFrame(columns=OBSERVED_COLUMNS), []
    o["seqid"] = o["seqid"].astype(str)
    for col in ("start", "end", "unique_reads", "multimapping_reads", "max_overhang", "star_annotated"):
        o[col] = pd.to_numeric(o[col]).astype("int64")
    o["qual"] = o["unique_reads"] >= head
    key = ["seqid", "start", "end", "strand"]
    agg = o.groupby(key, sort=True).agg(
        motif=("motif", "first"), max_unique_reads=("unique_reads", "max"),
        max_multimapping_reads=("multimapping_reads", "max"), max_overhang=("max_overhang", "max"),
        star_annotated_any=("star_annotated", "max"), n_content_groups=("content_group", "nunique"),
        only_flagged_sources=("flagged", "all"),
    ).reset_index()
    qualified = o[o["qual"]].groupby(key)["content_group"].nunique()
    agg = agg.merge(qualified.rename("n_qualifying_content_groups").reset_index(), on=key, how="left")
    agg["n_qualifying_content_groups"] = agg["n_qualifying_content_groups"].fillna(0).astype("int64")
    agg["qualifies_headline"] = agg["n_qualifying_content_groups"] > 0
    srcs = o.drop_duplicates(key + ["source_id"]).sort_values(key + ["source_id"])
    agg = agg.merge(srcs.groupby(key)["source_id"].agg(";".join).rename("sources").reset_index(), on=key)
    agg["star_annotated_any"] = agg["star_annotated_any"].astype(bool)

    strands = (feat.groupby(["seqid", "start", "end"])["strand"].agg(lambda v: "".join(sorted(set(v))))
               .rename("annotated_strands").reset_index())
    agg = agg.merge(strands, on=["seqid", "start", "end"], how="left")
    agg["annotated_strands"] = agg["annotated_strands"].fillna("")
    ann = agg["annotated_strands"].to_numpy(object)
    strand = agg["strand"].to_numpy(object)
    has = ann != ""
    exact = has & np.array([st != "." and st in a for st, a in zip(strand, ann)], bool)
    agg["coordinate_match"] = np.select(
        [exact, has & (strand == "."), has], ["exact_strand_match", "undefined_strand_coordinate_match",
                                              "opposite_strand_coordinate_match"], "novel_coordinates")
    novel = ~has
    location = np.full(len(agg), "", object)
    if novel.any():
        location[novel] = _location_class(agg[novel].reset_index(drop=True), feat, genes)
    agg["location_class"] = location
    agg = agg[OBSERVED_COLUMNS]
    dist = []
    for scope, seqs in scopes.items():
        m = np.ones(len(agg), bool) if seqs is None else agg["seqid"].isin(seqs).to_numpy()
        mq = m & agg["qualifies_headline"].to_numpy()
        for suffix, sel in (("", m), (f"_unique_reads>={head}", mq)):
            dist += _counts(scope, "pooled_all", "observed_junction", "coordinate_match" + suffix,
                            agg.loc[sel, "coordinate_match"].to_numpy(), int(sel.sum()))
            nov = sel & novel
            dist += _counts(scope, "pooled_all", "observed_junction", "location_class" + suffix,
                            agg.loc[nov, "location_class"].to_numpy(), int(nov.sum()))
    return agg, dist


def _location_class(j: pd.DataFrame, feat: pd.DataFrame, genes: pd.DataFrame) -> np.ndarray:
    introns = feat[feat["transcript_intron"]]
    starts = set(zip(introns["seqid"], introns["strand"], introns["start"]))
    ends = set(zip(introns["seqid"], introns["strand"], introns["end"]))

    def shares(strand_values):
        hit = np.zeros(len(j), bool)
        for strand in strand_values:
            s = pd.Series(list(zip(j["seqid"], strand, j["start"]))).isin(starts).to_numpy()
            e = pd.Series(list(zip(j["seqid"], strand, j["end"]))).isin(ends).to_numpy()
            hit |= s | e
        return hit

    strand = j["strand"].to_numpy()
    undefined = strand == "."
    share = np.where(undefined, shares([np.full(len(j), "+"), np.full(len(j), "-")]), shares([strand]))
    g = genes[["seqid", "start", "end", "strand"]].copy()
    g["seqid"] = g["seqid"].astype(str)
    g["start"] = pd.to_numeric(g["start"]).astype("int64")
    g["end"] = pd.to_numeric(g["end"]).astype("int64")
    within = {"+": np.zeros(len(j), bool), "-": np.zeros(len(j), bool)}
    for (seqid, gstrand), grp in g.groupby(["seqid", "strand"]):
        if gstrand not in within:
            continue
        grp = grp.sort_values("start")
        gs = grp["start"].to_numpy()
        ge = np.maximum.accumulate(grp["end"].to_numpy())
        sel = (j["seqid"] == seqid).to_numpy()
        if not sel.any():
            continue
        idx = np.searchsorted(gs, j.loc[sel, "start"].to_numpy(), side="right") - 1
        ok = idx >= 0
        res = np.zeros(sel.sum(), bool)
        res[ok] = ge[idx[ok]] >= j.loc[sel, "end"].to_numpy()[ok]
        within[gstrand][sel] = res
    same = np.where(strand == "+", within["+"], np.where(strand == "-", within["-"], within["+"] | within["-"]))
    other = np.where(strand == "+", within["-"], np.where(strand == "-", within["+"], False))
    return np.select([share, same, other], ["shares_splice_site", "within_annotated_gene", "within_gene_other_strand"],
                     "outside_annotated_genes")


def _record(policy, summary: pd.DataFrame, strata, assessments) -> dict:
    head = summary[(summary["scope"] == "all") & (summary["headline"] == True)  # noqa: E712
                   & (summary["stratum_kind"] == "pool")]
    headline = {}
    for r in head.itertuples():
        entry = {"status": r.status}
        if r.status == "ok":
            entry.update(eligible_features=r.eligible_features, assessable=r.assessable,
                         supported_assessable=r.supported_assessable,
                         supported_assessable_fraction=r.supported_assessable_fraction,
                         supported_verified_source=r.supported_verified_source,
                         qualifying_non_assessing_only=r.qualifying_non_assessing_only,
                         qualifying_outside_assessable=r.qualifying_outside_assessable)
        else:
            entry["reason"] = r.status_reason
        headline.setdefault(r.stratum, {})[r.population] = entry
    return {
        "performed": True,
        "definition_version": spec()["definition_version"],
        "policy_id": spec()["policy_id"],
        "policy": policy,
        "policy_sha256": policy_sha256(policy),
        "sources": {sa.id: ("eligible" if sa.eligible else f"not_eligible: {sa.eligibility_reason}") for sa in assessments},
        "strata": {st.name: {"status": st.status, "reason": st.status_reason, "sources": [m.id for m in st.members]}
                   for st in strata if st.kind == "pool"},
        "headline": headline,
        "note": ("agreement with qualifying observations in the supplied filtered STAR output; primary support comes "
                 "from a source that can assess the feature; no qualifying support is never evidence that a feature "
                 "is wrong"),
    }


def write(result: Result, directory: Path) -> dict[str, str]:
    """Write evidence/junction_support/ (directory = the bundle's evidence/ directory)."""
    out = directory / "junction_support"
    out.mkdir(parents=True, exist_ok=True)
    (out / "policy.json").write_text(json.dumps(
        {"spec_id": spec()["spec_id"], "definition_version": spec()["definition_version"],
         "policy_id": spec()["policy_id"], "policy": result.policy, "policy_sha256": policy_sha256(result.policy),
         "definitions": {k: spec()[k] for k in ("matching", "populations", "observation_classes", "assessability",
                                                 "strata", "counting", "transcript_classes", "observed_junctions",
                                                 "decisions", "interpretation")}},
        indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    contract.write_tsv(out / "sources.tsv", result.sources, SOURCE_COLUMNS)
    contract.write_tsv(out / "summary.tsv", result.summary, SUMMARY_COLUMNS)
    contract.write_tsv(out / "distributions.tsv", result.distributions, DISTRIBUTION_COLUMNS)
    contract.write_tsv(out / "features.tsv.gz", result.features)
    contract.write_tsv(out / "transcript_summary.tsv", result.transcript_summary, TRANSCRIPT_SUMMARY_COLUMNS)
    contract.write_tsv(out / "transcripts.tsv.gz", result.transcripts)
    contract.write_tsv(out / "observed_junctions.tsv.gz", result.observed, OBSERVED_COLUMNS)
    return dict(FILE_SCHEMAS)


def not_performed(reason: str) -> dict:
    return {"performed": False, "reason": reason, "definition_version": spec()["definition_version"],
            "policy_id": spec()["policy_id"]}
