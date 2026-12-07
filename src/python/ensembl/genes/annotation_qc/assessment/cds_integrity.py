"""
G04 CDS integrity: start and stop codons, frame, internal stops, partial and
exceptional models, ambiguous bases and protein length, from the genome sequence.

Frame. Codons are read from the first CDS base plus the annotated phase of the
first segment (p0), so a 5'-partial model is read in its own frame instead of
being shifted. When the phase is missing, p0 = 0 is assumed and recorded
(frame_source = assumed_0_missing_phase).

Genetic code. Each sequence gets a table from the comparator's
GeneticCodePolicy (metrics/pairwise/stop_codons.py): the default table, a
per-sequence override, or none for organelle-named sequences without an
override (no mitochondrial table is assumed). Start codons of a table are the
NCBI-listed initiators (Biopython CodonTable); stop codons are the comparator's
GENETIC_CODE_STOPS.

Per transcript (features/cds.tsv.gz):

    start_class     canonical_ATG | alternative_initiator (listed for the table)
                    | near_cognate (one base from ATG, not listed) | other
                    | ambiguous | not_assessable
    terminal_stop   stop_in_cds (last in-frame codon is a stop)
                    | stop_after_cds (next codon after the CDS, through the exon
                      structure, is a stop) | no_stop | not_assessable
    internal_stop   none | documented (every internal stop lies at a
                    transl_except position or a Selenocysteine feature)
                    | undocumented | not_assessable
    protein_length  complete codons from p0, terminal stop excluded
    orf_eligible    false for immunoglobulin / T-cell receptor gene segments
                    (IG_/TR_ C, D, J, V genes): they are coding by biotype class
                    (biotype-classes/1, coding composition) but are not standalone
                    ORFs, so they are not assessed for ORF completeness and are not
                    stop-convention evidence (orf_ineligible_reason gene_segment);
                    their start, stop and internal-stop observations are kept

Start codons. Only ATG and the initiators NCBI lists for the table are valid
starts (cds.orf_complete, stop-convention evidence). A near-cognate codon (one
base from ATG, not listed) is a candidate reported for review, never treated as
a valid initiation codon. fb_start_status keeps the feature branch's fixed-list
classification for historical comparison only.

Stop-codon convention. Decidable transcripts: ORF-eligible, sequence and table
available, p0 = 0, start codon of the table, in-frame length, no ambiguous base,
not annotated 3' partial. Of these, the informative ones have a stop at one of the
two positions; the share with the stop inside the CDS and the share with the
stop adjacent after it are taken over the informative transcripts (a model with
no stop at either position is 3'-incomplete and says nothing about where the
annotation places stops; it is counted and reported, not used as evidence). A
share of at least ``threshold`` (default 0.95) verifies the convention;
otherwise it is unresolved. The populations stay explicit: decidable,
informative, uninformative (no stop at either position) and minority-convention
transcripts (informative ones placing the stop the other way). A declared
convention is recorded as declared, with the observed agreement. CDS
coordinates are never adjusted.

Legacy parity. events.compute_cds_metrics (historical translation validity) is
evaluated on the same CDS string and kept as legacy_* columns. It reads codons
from the first CDS base (phase ignored), so 5'-partial models differ by design.
fb_start_status reproduces the feature branch's start classification
(canonical / near_cognate from a fixed list CTG, GTG, TTG, ACG / non_cognate /
missing) for comparison with start_class (table-aware, spec definition).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import pandas as pd
from Bio.Data import CodonTable

from ensembl.genes.annotation_qc.assessment import contract
from ensembl.genes.annotation_qc.assessment.definitions import bins
from ensembl.genes.annotation_qc.assessment.genome import Sequence
from ensembl.genes.annotation_qc.assessment.model import AnnotationModel
from ensembl.genes.annotation_qc.assessment.validity import ordered_cds
from ensembl.genes.annotation_qc.metrics.events import compute_cds_metrics, get_genetic_code
from ensembl.genes.annotation_qc.metrics.pairwise.stop_codons import (
    GENETIC_CODE_STOPS,
    GeneticCodePolicy,
)

MODULE = "cds_integrity"
DEFAULT_STOP_THRESHOLD = 0.95
START_CLASSES = ("canonical_ATG", "alternative_initiator", "near_cognate", "other", "ambiguous", "not_assessable")
TERMINAL_CLASSES = ("stop_in_cds", "stop_after_cds", "no_stop", "not_assessable")
INTERNAL_CLASSES = ("none", "documented", "undocumented", "not_assessable")
_ACGT = frozenset("ACGT")
# Feature-branch definition (metrics/events.py NEAR_COGNATE_STARTS on
# origin/feature/annotation-qc-features): kept for comparison only, see fb_start_status.
FB_NEAR_COGNATE_STARTS = frozenset({"CTG", "GTG", "TTG", "ACG"})
_RANGE = re.compile(r"(\d+)\.\.(\d+)")
# Coding by biotype class but not standalone ORFs (assembled by V(D)J recombination).
GENE_SEGMENT_BIOTYPES = frozenset(
    f"{locus}_{segment}_gene" for locus in ("IG", "TR") for segment in ("C", "D", "J", "V")
)
ORF_ELIGIBILITY = ("eligible", "gene_segment")


def start_codons(table: int) -> frozenset:
    return frozenset(CodonTable.unambiguous_dna_by_id[table].start_codons)


def near_cognate(codon: str) -> bool:
    return sum(a != b for a, b in zip(codon, "ATG")) == 1


def classify_start(codon: str, table: int) -> str:
    if len(codon) < 3:
        return "not_assessable"
    if set(codon) - _ACGT:
        return "ambiguous"
    if codon == "ATG":
        return "canonical_ATG"
    if codon in start_codons(table):
        return "alternative_initiator"
    if near_cognate(codon):
        return "near_cognate"
    return "other"


def fb_start_status(cds_seq: str) -> str:
    """Feature-branch start classification of the first three CDS bases."""
    if len(cds_seq) < 3:
        return "missing"
    codon = cds_seq[:3]
    if codon == "ATG":
        return "canonical"
    return "near_cognate" if codon in FB_NEAR_COGNATE_STARTS else "non_cognate"


def documented_positions(transl_except: str) -> list[tuple[int, int]]:
    """Zero-based half-open genomic ranges named by transl_except values."""
    out = []
    for item in re.findall(r"pos:[^)]*\)?[^,]*", transl_except or ""):
        ranges = _RANGE.findall(item)
        if ranges:
            out.extend((int(a) - 1, int(b)) for a, b in ranges)
        else:
            single = re.search(r"pos:(?:complement\()?(\d+)", item)
            if single:
                out.append((int(single.group(1)) - 1, int(single.group(1))))
    return out


@dataclass
class _Transcript:
    tid: str
    gid: str
    seqid: str
    strand: str
    segments: list  # (start, end) transcript order
    phase: str
    exons: list  # explicit exons sorted by Start, [] for CDS-only
    tx_class: str
    end_nf: bool
    start_nf: bool
    documented: list  # zero-based genomic ranges
    exception: str
    biotype: str = ""


@dataclass
class CdsIntegrity:
    """Collects per-transcript CDS observations during the genome scan."""

    model: AnnotationModel
    policy: GeneticCodePolicy = field(default_factory=GeneticCodePolicy)
    declared_convention: str | None = None  # "included" | "excluded"
    threshold: float = DEFAULT_STOP_THRESHOLD
    records: list = field(default_factory=list)

    def __post_init__(self):
        tx = self.model.transcripts.set_index("transcript_id")
        cds = ordered_cds(self.model.cds)
        overlapping = set()
        if not cds.empty:
            prev_end = cds.groupby("transcript_id")["End"].shift(1)
            prev_start = cds.groupby("transcript_id")["Start"].shift(1)
            plus = cds["Strand"] != "-"
            overlap = (plus & (cds["Start"] < prev_end)) | (~plus & (cds["End"] > prev_start))
            overlapping = set(cds.loc[overlap.fillna(False), "transcript_id"])
        exons = self.model.exons[~self.model.exons["inferred"]].sort_values("Start")
        exons_by_tx = {t: list(zip(g["Start"], g["End"])) for t, g in exons.groupby("transcript_id", sort=False)}
        secys = self.model.extras[self.model.extras["kind"] == "selenocysteine"]
        secys_by_tx = {t: list(zip(g["Start"], g["End"])) for t, g in secys.groupby("transcript_id", sort=False)}
        self._by_seq: dict[str, list[_Transcript]] = {}
        self._overlapping = overlapping
        for tid, g in cds.groupby("transcript_id", sort=True):
            row = tx.loc[tid]
            item = _Transcript(
                tid=tid,
                gid=row["gene_id"],
                seqid=row["seqid"],
                strand=row["Strand"],
                segments=list(zip(g["Start"], g["End"])),
                phase=str(g["phase"].iloc[0]).strip(),
                exons=exons_by_tx.get(tid, []),
                tx_class=row["transcript_class"],
                end_nf=bool(row["tag_cds_end_nf"]),
                start_nf=bool(row["tag_cds_start_nf"]),
                documented=documented_positions(row["attr_transl_except"]) + secys_by_tx.get(tid, []),
                exception=row["documented_exception"],
                biotype=row["transcript_biotype"] or row["gene_biotype"],
            )
            self._by_seq.setdefault(item.seqid, []).append(item)
        self._visited: set[str] = set()
        self._table: pd.DataFrame | None = None

    # -- scan -------------------------------------------------------------
    def visit(self, sequence: Sequence) -> None:
        self._visited.add(sequence.name)
        for item in self._by_seq.get(sequence.name, []):
            self.records.append(self._observe(item, sequence))

    def _base(self, item: _Transcript, **values) -> dict:
        table, source = self.policy.code_for(item.seqid)
        record = {
            "transcript_id": item.tid,
            "gene_id": item.gid,
            "seqid": item.seqid,
            "strand": item.strand,
            "transcript_class": item.tx_class,
            "biotype": item.biotype,
            "orf_eligible": item.biotype not in GENE_SEGMENT_BIOTYPES,
            "orf_ineligible_reason": "" if item.biotype not in GENE_SEGMENT_BIOTYPES else "gene_segment",
            "cds_length": sum(e - s for s, e in item.segments),
            "cds_segments": len(item.segments),
            "first_phase": item.phase,
            "genetic_code": table if table is not None else "",
            "genetic_code_source": source,
            "annotated_start_nf": item.start_nf,
            "annotated_end_nf": item.end_nf,
            "documented_exception": item.exception,
            "assessable": False,
            "not_assessable_reason": "",
            "frame_source": "",
            "p0": None,
            "length_in_frame": None,
            "start_codon": "",
            "start_class": "not_assessable",
            "start_reason": "",
            "terminal_codon": "",
            "next_codon": "",
            "terminal_stop": "not_assessable",
            "terminal_reason": "",
            "internal_stop": "not_assessable",
            "internal_stop_count": None,
            "internal_stop_positions": "",
            "ambiguous_bases": None,
            "protein_length": None,
            "orf_complete": None,
            "legacy_start_status": "",
            "legacy_stop_status": "",
            "legacy_frame_ok": None,
            "legacy_has_internal_stop": None,
            "fb_start_status": "",
        }
        if item.phase in ("0", "1", "2"):
            record["p0"], record["frame_source"] = int(item.phase), "phase_attribute"
        else:
            record["p0"], record["frame_source"] = 0, "assumed_0_missing_phase"
        record["length_in_frame"] = (record["cds_length"] - record["p0"]) % 3 == 0
        record.update(values)
        return record

    def _next_bases(self, item: _Transcript, sequence: Sequence, n: int = 3) -> str | None:
        """
        n bases after the CDS end in transcript orientation: through the exon holding
        the last CDS base and the following exons, then genomically past the last
        exon (or directly, for CDS-only models). None when the sequence ends first.
        """
        out, need = [], n
        if item.strand == "+":
            cursor = item.segments[-1][1]
            host = next((iv for iv in item.exons if iv[0] < cursor <= iv[1]), None)
            pieces = [] if host is None else [(cursor, host[1])] + sorted(
                iv for iv in item.exons if iv[0] >= host[1]
            )
            for start, end in pieces:
                if not need:
                    break
                stop = min(end, start + need)
                if stop > len(sequence):
                    return None
                out.append(sequence.get(start, stop, "+"))
                need -= stop - start
                cursor = stop
            if need:
                if cursor + need > len(sequence):
                    return None
                out.append(sequence.get(cursor, cursor + need, "+"))
        else:
            cursor = item.segments[-1][0]
            host = next((iv for iv in item.exons if iv[0] <= cursor < iv[1]), None)
            pieces = [] if host is None else [(host[0], cursor)] + sorted(
                (iv for iv in item.exons if iv[1] <= host[0]), reverse=True
            )
            for start, end in pieces:
                if not need:
                    break
                begin = max(start, end - need)
                out.append(sequence.get(begin, end, "-"))
                need -= end - begin
                cursor = begin
            if need:
                if cursor - need < 0:
                    return None
                out.append(sequence.get(cursor - need, cursor, "-"))
        return "".join(out)

    def _genomic(self, item: _Transcript, offset: int) -> int:
        """Genomic zero-based position of a CDS offset (transcript orientation)."""
        for s, e in item.segments:
            length = e - s
            if offset < length:
                return s + offset if item.strand == "+" else e - 1 - offset
            offset -= length
        raise IndexError(offset)

    def _observe(self, item: _Transcript, sequence: Sequence) -> dict:
        if item.strand not in ("+", "-"):
            return self._base(item, not_assessable_reason="strand_not_defined")
        if item.tid in self._overlapping:
            return self._base(item, not_assessable_reason="overlapping_cds_segments")
        if any(e > len(sequence) or s < 0 for s, e in item.segments):
            return self._base(item, not_assessable_reason="cds_outside_sequence")
        table, _ = self.policy.code_for(item.seqid)
        if table is None:
            return self._base(item, not_assessable_reason="genetic_code_not_specified")
        record = self._base(item, assessable=True)
        stops = frozenset(GENETIC_CODE_STOPS[table])
        cds_seq = "".join(sequence.get(s, e, item.strand) for s, e in item.segments)
        p0 = record["p0"]
        coding = cds_seq[p0:]
        n_codons = len(coding) // 3
        codons = [coding[i : i + 3] for i in range(0, n_codons * 3, 3)]
        record["ambiguous_bases"] = sum(1 for b in cds_seq if b not in _ACGT)

        if p0 != 0:
            record["start_class"] = "not_assessable"
            record["start_reason"] = "5_prime_partial_frame"
        elif codons:
            record["start_codon"] = codons[0]
            record["start_class"] = classify_start(codons[0], table)

        in_frame = len(coding) % 3 == 0
        last = codons[-1] if codons and in_frame else ""
        stop_in = last in stops
        record["terminal_codon"] = last
        if item.end_nf:
            record["terminal_stop"] = "not_assessable"
            record["terminal_reason"] = "annotated_3_prime_partial"
        elif not in_frame or not codons:
            record["terminal_stop"] = "not_assessable"
            record["terminal_reason"] = "length_not_in_frame"
        elif stop_in:
            record["terminal_stop"] = "stop_in_cds"
        else:
            following = self._next_bases(item, sequence)
            record["next_codon"] = following or ""
            if following is None:
                record["terminal_stop"] = "not_assessable"
                record["terminal_reason"] = "sequence_end_after_cds"
            else:
                record["terminal_stop"] = "stop_after_cds" if following in stops else "no_stop"

        body = codons[:-1] if stop_in else codons
        internal = [i for i, c in enumerate(body) if c in stops]
        record["internal_stop_count"] = len(internal)
        record["internal_stop_positions"] = ";".join(str(i + 1) for i in internal[:20])
        if not internal:
            record["internal_stop"] = "none"
        else:
            documented = all(
                any(
                    lo <= self._genomic(item, p0 + 3 * i + k) < hi
                    for k in range(3)
                    for lo, hi in item.documented
                )
                for i in internal
            )
            record["internal_stop"] = "documented" if documented else "undocumented"
        record["protein_length"] = n_codons - (1 if stop_in else 0)
        both_ends = record["start_class"] != "not_assessable" and record["terminal_stop"] != "not_assessable"
        if both_ends and record["orf_eligible"]:
            record["orf_complete"] = (
                record["start_class"] in ("canonical_ATG", "alternative_initiator")
                and record["terminal_stop"] in ("stop_in_cds", "stop_after_cds")
                and record["internal_stop"] in ("none", "documented")
                and record["ambiguous_bases"] == 0
            )
        legacy = compute_cds_metrics(cds_seq, get_genetic_code(table))
        record.update(
            legacy_start_status=legacy.start_status,
            legacy_stop_status=legacy.stop_status,
            legacy_frame_ok=legacy.frame_ok,
            legacy_has_internal_stop=legacy.has_internal_stop,
            fb_start_status=fb_start_status(cds_seq),
        )
        return record

    def finish(self) -> pd.DataFrame:
        """Per-transcript observations after the scan (computed once)."""
        if self._table is None:
            for seqid, items in self._by_seq.items():
                if seqid not in self._visited:
                    for item in items:
                        self.records.append(self._base(item, not_assessable_reason="sequence_not_available"))
            frame = pd.DataFrame(self.records)
            self._table = frame.sort_values("transcript_id").reset_index(drop=True) if len(frame) else frame
        return self._table

    # -- stop-codon convention ------------------------------------------------
    def convention(self, table: pd.DataFrame) -> dict:
        if table.empty:
            decidable = table
        else:
            decidable = table[
                table["assessable"]
                & table["orf_eligible"].astype(bool)
                & (table["p0"] == 0)
                & table["start_class"].isin(["canonical_ATG", "alternative_initiator"])
                & table["length_in_frame"].astype(bool)
                & (table["ambiguous_bases"] == 0)
                & ~table["annotated_end_nf"]
                & (table["terminal_stop"] != "not_assessable")
            ]
        counts = {k: int((decidable["terminal_stop"] == k).sum()) if len(decidable) else 0
                  for k in ("stop_in_cds", "stop_after_cds", "no_stop")}
        decidable_n = sum(counts.values())
        n = counts["stop_in_cds"] + counts["stop_after_cds"]  # informative: a stop at one of the two positions
        share_in = counts["stop_in_cds"] / n if n else None
        share_after = counts["stop_after_cds"] / n if n else None
        if self.declared_convention:
            majority = "stop_in_cds" if self.declared_convention == "included" else "stop_after_cds"
        else:
            majority = "stop_in_cds" if counts["stop_in_cds"] >= counts["stop_after_cds"] else "stop_after_cds"
        minority = "stop_after_cds" if majority == "stop_in_cds" else "stop_in_cds"
        evidence = {
            "decidable_transcripts": decidable_n,
            "informative_transcripts": n,
            "uninformative_transcripts": counts["no_stop"],
            "minority_convention": minority,
            "minority_convention_transcripts": counts[minority],
            "share_minority_of_informative": counts[minority] / n if n else None,
            "not_orf_eligible_excluded": int((~table["orf_eligible"].astype(bool)).sum()) if len(table) else 0,
            **counts,
            "share_stop_in_cds": share_in,
            "share_stop_after_cds": share_after,
            "share_no_stop_of_decidable": counts["no_stop"] / decidable_n if decidable_n else None,
            "threshold": self.threshold,
        }
        if self.declared_convention:
            agree = share_in if self.declared_convention == "included" else share_after
            evidence["share_agreeing_with_declared"] = agree
            return {"value": self.declared_convention, "status": "declared", "evidence": evidence, "counts": counts}
        if not n:
            value, status = "unknown", "unresolved"
        elif share_in >= self.threshold:
            value, status = "included", "verified"
        elif share_after >= self.threshold:
            value, status = "excluded", "verified"
        else:
            value, status = "mixed", "unresolved"
        return {"value": value, "status": status, "evidence": evidence, "counts": counts}

    # -- metrics -----------------------------------------------------------
    def assess(self, table: pd.DataFrame | None = None) -> tuple[contract.ModuleResult, dict]:
        """Metrics over ``table`` (default: every observed transcript; a scope passes a subset)."""
        table = self.finish() if table is None else table
        result = contract.ModuleResult(MODULE)
        convention = self.convention(table)
        if table.empty:
            for metric in ("cds.start_codon", "cds.terminal_stop", "cds.internal_stop", "cds.genetic_code",
                           "cds.orf_eligibility"):
                result.unavailable(metric, contract.NOT_APPLICABLE, "no_coding_transcripts", "transcripts")
            for metric in ("cds.length_multiple_of_three", "cds.ambiguous_bases", "cds.orf_complete"):
                result.unavailable(metric, contract.NOT_APPLICABLE, "no_coding_transcripts", "fraction")
            result.summary_of("ann.protein_length", [], "aa", bins("aa"),
                              not_applicable_reason="no_coding_transcripts")
            result.summary = {"stop_codon_convention": convention, "not_assessable_reasons": {}}
            return result, convention
        assessable = table[table["assessable"]]
        result.summary_of("ann.protein_length", assessable["protein_length"], "aa", bins("aa"))
        for cls, rows in assessable.groupby("transcript_class", sort=True):
            result.summary_of("ann.protein_length", rows["protein_length"], "aa", bins("aa"), stratum=f"class={cls}")
        for metric, column, classes in (
            ("cds.start_codon", "start_class", START_CLASSES),
            ("cds.terminal_stop", "terminal_stop", TERMINAL_CLASSES),
            ("cds.internal_stop", "internal_stop", INTERNAL_CLASSES),
        ):
            counts = table[column].value_counts()
            result.categories(metric, {k: int(counts.get(k, 0)) for k in classes}, unit="transcripts")
        complete_3 = table[~table["annotated_end_nf"]]
        result.ratio("cds.length_multiple_of_three", int(complete_3["length_in_frame"].sum()), len(complete_3))
        result.ratio("cds.ambiguous_bases", int((assessable["ambiguous_bases"] > 0).sum()), len(assessable))
        both = table[table["orf_complete"].notna()]
        result.ratio("cds.orf_complete", int(both["orf_complete"].astype(bool).sum()), len(both))
        eligibility = table["orf_ineligible_reason"].replace("", "eligible").value_counts()
        result.categories("cds.orf_eligibility", {k: int(eligibility.get(k, 0)) for k in ORF_ELIGIBILITY},
                          unit="transcripts")
        codes = (table["genetic_code"].astype(str).replace("", "none") + ":" + table["genetic_code_source"])
        result.categories("cds.genetic_code", codes.value_counts().to_dict(), unit="transcripts")

        for rec in table.itertuples():
            if rec.internal_stop == "undocumented":
                result.diagnostic(
                    "internal_stop_codon", "warning", seqid=rec.seqid, strand=rec.strand,
                    gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="CDS",
                    value=rec.internal_stop_count, detail=f"codon positions {rec.internal_stop_positions}",
                )
            if rec.assessable and rec.length_in_frame is False and not rec.annotated_end_nf:
                result.diagnostic(
                    "cds_length_not_in_frame", "warning", seqid=rec.seqid, strand=rec.strand,
                    gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="CDS",
                    value=(rec.cds_length - rec.p0) % 3, detail="(CDS length - first phase) mod 3",
                )
            if rec.start_class in ("near_cognate", "other", "ambiguous"):
                result.diagnostic(
                    "start_codon_not_in_table", "info", seqid=rec.seqid, strand=rec.strand,
                    gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="CDS",
                    value=rec.start_codon,
                    detail=f"{rec.start_class}; table {rec.genetic_code}"
                    + ("" if rec.orf_eligible else "; gene segment, not assessed as an ORF"),
                )
            if rec.terminal_stop == "no_stop":
                result.diagnostic(
                    "no_terminal_stop", "info", seqid=rec.seqid, strand=rec.strand,
                    gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="CDS",
                    value=rec.terminal_codon, detail=f"next codon {rec.next_codon}",
                )
            if rec.assessable and rec.ambiguous_bases:
                result.diagnostic(
                    "ambiguous_bases_in_cds", "info", seqid=rec.seqid, strand=rec.strand,
                    gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="CDS",
                    value=rec.ambiguous_bases,
                )
            if not rec.assessable:
                result.diagnostic(
                    "cds_not_assessable", "info", seqid=rec.seqid, strand=rec.strand,
                    gene_id=rec.gene_id, transcript_id=rec.transcript_id, feature="CDS",
                    detail=rec.not_assessable_reason,
                )
        result.tables["cds"] = table
        def reasons(column):
            counts = table.loc[table[column] != "", column].value_counts()
            return {k: int(v) for k, v in counts.items()}

        result.summary = {
            "stop_codon_convention": convention,
            "genetic_code_policy": self.policy.describe(),
            "not_assessable_reasons": reasons("not_assessable_reason"),
            "start_not_assessable_reasons": reasons("start_reason"),
            "terminal_not_assessable_reasons": reasons("terminal_reason"),
        }
        return result, convention

    def genetic_code_convention(self) -> dict:
        overrides = self.policy.overrides
        return {
            "name": "genetic_code",
            "value": {"default": self.policy.default, "overrides": dict(overrides)},
            "status": "declared",
            "evidence": "run parameter (--genetic-code, --genetic-code-override); organelle sequences "
            "without an override are not assessed",
        }
