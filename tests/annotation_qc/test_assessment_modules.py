"""G02 composition, G04 CDS integrity and G06 gaps on the synthetic D0 annotations."""

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.assessment import composition, contract, genome
from ensembl.genes.annotation_qc.assessment.cds_integrity import (
    CdsIntegrity,
    classify_start,
    documented_positions,
)
from ensembl.genes.annotation_qc.assessment.gaps import Gaps, motif
from ensembl.genes.annotation_qc.assessment.model import load_annotation
from ensembl.genes.annotation_qc.metrics.events import compute_cds_metrics, get_genetic_code
from ensembl.genes.annotation_qc.metrics.pairwise.stop_codons import parse_genetic_code_policy

from .synthetic_d0 import write_d0


@pytest.fixture(scope="module")
def d0(tmp_path_factory):
    return write_d0(tmp_path_factory.mktemp("d0"))


@pytest.fixture(scope="module")
def models(d0):
    return {
        "gff3": load_annotation(str(d0.gff3)),
        "gtf": load_annotation(str(d0.gtf)),
        "cds_only": load_annotation(str(d0.cds_only_gtf)),
    }


def _metrics(result):
    return pd.DataFrame(result.metrics).set_index(["metric_id", "stratum", "statistic"])


def _cds(d0, model, overrides=None, declared=None):
    collector = CdsIntegrity(model, parse_genetic_code_policy(1, overrides), declared_convention=declared)
    genome.scan(d0.fasta, [collector.visit])
    result, convention = collector.assess()
    return result, convention, result.tables["cds"].set_index("transcript_id")


def _gaps(d0, model):
    collector = Gaps(model)
    genome.scan(d0.fasta, [collector.visit])
    return collector.assess()


# -- G02 ----------------------------------------------------------------------


def test_composition_counts_by_construction(models):
    m = _metrics(composition.assess(models["gff3"]))
    value = lambda mid, stratum="all", stat="value": m.loc[(mid, stratum, stat), "value"]  # noqa: E731
    assert value("ann.gene_count") == 26
    assert value("ann.transcript_count") == 27
    assert value("ann.coding_transcript_count") == 22
    # t_alt shares two exons and two CDS segments with t_full
    assert value("ann.exon_count_transcript_level") == 42
    assert value("ann.exon_count_unique") == 40
    assert value("ann.cds_segment_count_transcript_level") == 38
    assert value("ann.cds_segment_count_unique") == 36
    assert value("ann.intron_count_transcript_level") == 14
    assert value("ann.gene_count", "class=pseudogene") == 1
    assert value("nc.pseudogene_transcripts") == 1
    assert m.loc[("ann.transcripts_per_gene", "all", "max"), "value"] == 2
    assert m.loc[("ann.intron_length", "all", "min"), "value"] == 3


def test_representative_policy_prefers_canonical_tag(models):
    result = composition.assess(models["gff3"])
    genes = result.tables["genes"].set_index("gene_id")
    assert genes.loc["g_full", "representative_transcript"] == "t_full"
    assert genes.loc["g_full", "representative_reason"] == "canonical_tag"
    assert genes.loc["g_single", "representative_reason"] == "longest_cds"
    assert genes.loc["g_lnc", "representative_transcript"] == ""
    assert result.summary["representative_policy"] == "representative/canonical_tag_then_longest_cds/1"


def test_composition_gff3_equals_gtf_except_cds_length(d0, models):
    a = pd.DataFrame(composition.assess(models["gff3"]).metrics)
    b = pd.DataFrame(composition.assess(models["gtf"]).metrics)
    key = ["metric_id", "stratum", "statistic"]
    joined = a.merge(b, on=key, suffixes=("_gff3", "_gtf"))
    assert len(joined) == len(a) == len(b)
    differs = joined[joined["value_gff3"].fillna(-1) != joined["value_gtf"].fillna(-1)]
    assert set(differs["metric_id"]) == {"ann.cds_length", "ann.representative_cds_length"}
    ta = composition.assess(models["gff3"]).tables["transcripts"].set_index("transcript_id")
    tb = composition.assess(models["gtf"]).tables["transcripts"].set_index("transcript_id")
    for t in d0.txs:
        if t.cds:
            assert ta.loc[t.tid, "cds_length"] - tb.loc[t.tid, "cds_length"] == (3 if t.has_stop else 0)
    pd.testing.assert_series_equal(ta["utr5_length"], tb["utr5_length"])
    pd.testing.assert_series_equal(ta["utr3_length"], tb["utr3_length"])


def test_composition_utr_and_cds_only_applicability(models):
    m = _metrics(composition.assess(models["gff3"]))
    assert m.loc[("utr.presence", "category=both", "fraction"), "numerator"] == 13
    cds_only = _metrics(composition.assess(models["cds_only"]))
    for mid in ("utr.presence", "utr.introns", "ann.intron_count_unique"):
        assert cds_only.loc[(mid, "all", "value"), "status"] == contract.NOT_APPLICABLE
    assert cds_only.loc[("utr.five_prime_length", "all", "mean"), "reason"] == "no_exon_records:cds_only_annotation"
    assert cds_only.loc[("ann.cds_length", "all", "max"), "value"] == 123


# -- G04 ----------------------------------------------------------------------


def test_start_codon_classes():
    assert classify_start("ATG", 1) == "canonical_ATG"
    assert classify_start("CTG", 1) == "alternative_initiator"
    assert classify_start("ACG", 1) == "near_cognate"
    assert classify_start("GTG", 1) == "near_cognate"
    assert classify_start("GTG", 11) == "alternative_initiator"
    assert classify_start("ATA", 2) == "alternative_initiator"
    assert classify_start("CCC", 1) == "other"
    assert classify_start("ANG", 1) == "ambiguous"


def test_documented_positions():
    assert documented_positions("(pos:complement(2339..2341),aa:Sec)") == [(2338, 2341)]
    assert documented_positions("(pos:10..12,aa:Sec);(pos:30..32,aa:Pyl)") == [(9, 12), (29, 32)]
    assert documented_positions("") == []


@pytest.mark.parametrize("fmt,expected", [("gff3", "included"), ("gtf", "excluded"), ("cds_only", "excluded")])
def test_stop_convention_verified_from_sequence(d0, models, fmt, expected):
    _, convention, _ = _cds(d0, models[fmt])
    assert convention["value"] == expected and convention["status"] == "verified"
    assert convention["evidence"]["decidable_transcripts"] > 0


def test_declared_convention_is_recorded_with_agreement(d0, models):
    _, convention, _ = _cds(d0, models["gtf"], declared="included")
    assert convention["status"] == "declared" and convention["value"] == "included"
    assert convention["evidence"]["share_agreeing_with_declared"] == 0.0


def test_cds_classes_by_construction(d0, models):
    _, _, t = _cds(d0, models["gff3"], overrides=["chrM=2"])
    assert t.loc["t_full", "orf_complete"] and t.loc["t_full", "terminal_stop"] == "stop_in_cds"
    assert t.loc["t_alt_start", "start_class"] == "alternative_initiator"
    assert t.loc["t_near_start", "start_class"] == "near_cognate"
    assert not t.loc["t_near_start", "orf_complete"]
    assert t.loc["t_internal_stop", "internal_stop"] == "undocumented"
    assert t.loc["t_internal_stop", "internal_stop_positions"] == "22"
    assert t.loc["t_selenoprotein", "internal_stop"] == "documented"
    assert t.loc["t_selenoprotein", "orf_complete"]
    assert t.loc["t_partial5", "start_class"] == "not_assessable"
    assert t.loc["t_partial5", "start_reason"] == "5_prime_partial_frame"
    assert t.loc["t_partial5", "internal_stop"] == "none"
    assert t.loc["t_partial3", "terminal_reason"] == "annotated_3_prime_partial"
    assert pd.isna(t.loc["t_partial3", "orf_complete"])
    assert t.loc["t_no_phase", "frame_source"] == "assumed_0_missing_phase"
    assert t.loc["t_ambiguous", "ambiguous_bases"] == 1 and not t.loc["t_ambiguous", "orf_complete"]
    # Table 2 on chrM: ATA start, TGA = Trp (not a stop), AGA stop.
    assert t.loc["t_mito", "start_class"] == "alternative_initiator"
    assert t.loc["t_mito", "terminal_codon"] == "AGA" and t.loc["t_mito", "orf_complete"]
    assert t.loc["t_mito", "genetic_code"] == 2


def test_organelle_without_table_is_not_assessed(d0, models):
    result, _, t = _cds(d0, models["gff3"])
    assert not t.loc["t_mito", "assessable"]
    assert t.loc["t_mito", "not_assessable_reason"] == "genetic_code_not_specified"
    codes = _metrics(result)
    assert codes.loc[("cds.genetic_code", "category=none:organelle_sequence_without_override", "fraction"),
                     "numerator"] == 1


def test_protein_length_independent_of_stop_convention(d0, models):
    _, _, a = _cds(d0, models["gff3"], overrides=["chrM=2"])
    _, _, b = _cds(d0, models["gtf"], overrides=["chrM=2"])
    both = a.index.intersection(b.index)
    assert len(both) == 22
    pd.testing.assert_series_equal(a.loc[both, "protein_length"], b.loc[both, "protein_length"])
    pd.testing.assert_series_equal(a.loc[both, "orf_complete"], b.loc[both, "orf_complete"])
    pd.testing.assert_series_equal(a.loc[both, "internal_stop"], b.loc[both, "internal_stop"])


def test_legacy_events_parity(d0, models):
    """Under the legacy policy (frame from the first base), the new fields agree with events.py."""
    for fmt in ("gff3", "gtf"):
        _, _, t = _cds(d0, models[fmt], overrides=["chrM=2"])
        legacy = t[t["assessable"] & (t["p0"] == 0)]
        assert len(legacy) >= 20
        assert ((legacy["legacy_start_status"] == "canonical") == (legacy["start_codon"] == "ATG")).all()
        assert (legacy["legacy_frame_ok"] == legacy["length_in_frame"]).all()
        assert (legacy["legacy_has_internal_stop"] == (legacy["internal_stop_count"] > 0)).all()
        in_frame = legacy[legacy["length_in_frame"]]
        assert ((in_frame["legacy_stop_status"] == "canonical")
                == (in_frame["terminal_stop"] == "stop_in_cds")).all()
    # Intentional difference: events.py ignores phase, so a 5'-partial model read
    # from its first base shows a spurious internal stop.
    _, _, t = _cds(d0, models["gff3"])
    assert t.loc["t_partial5", "legacy_has_internal_stop"]
    assert t.loc["t_partial5", "internal_stop"] == "none"


def test_events_compute_cds_metrics_direct():
    seq = "ATG" + "GCT" * 5 + "TAA"
    legacy = compute_cds_metrics(seq, get_genetic_code(1))
    assert legacy.start_status == "canonical" and legacy.stop_status == "canonical"
    assert classify_start(seq[:3], 1) == "canonical_ATG"


# -- G06 ----------------------------------------------------------------------


def test_motif():
    assert motif("GT", "AG", 30) == "GT-AG"
    assert motif("GC", "AG", 30) == "GC-AG"
    assert motif("AT", "AC", 30) == "AT-AC"
    assert motif("CT", "AC", 30) == "other"
    assert motif("GN", "AG", 30) == "unknown"
    assert motif("GT", "AG", 3) == "too_short"


def test_gap_categories_by_construction(d0, models):
    result = _gaps(d0, models["gff3"])
    gaps = result.tables["gaps"]
    by_tx = gaps.groupby("transcript_id")
    for t in d0.txs:
        if "gap" not in t.expect:
            continue
        category, length = t.expect["gap"]
        rows = by_tx.get_group(t.tid)
        match = rows[rows["length"] == length]
        assert list(match["category"]) == [category], t.tid
        if "motif" in t.expect and length >= 4:
            donor, acceptor = t.expect["motif"]
            assert (match["donor"].iloc[0], match["acceptor"].iloc[0]) == (donor, acceptor)
    stop = gaps.set_index("transcript_id").loc["t_gap3_stop"]
    assert stop["excised"] == "TGA" and stop["excised_is_stop"] and stop["frame_relation"] == "codon_boundary"
    gap1 = gaps.set_index("transcript_id").loc["t_gap1"]
    assert gap1["frame_relation"] == "within_codon" and gap1["length_mod3"] == 1
    m = _metrics(result)
    assert m.loc[("gap.frameshifting_cds_gaps", "all", "fraction"), "numerator"] == 2
    assert m.loc[("gap.excised_stop_codons", "all", "fraction"), "value"] == 1.0
    assert m.loc[("spl.unresolved_gap_motif", "all", "value"), "status"] == contract.NOT_APPLICABLE
    for threshold, expected in ((4, 4), (25, 5), (60, 6)):
        assert m.loc[("gap.short_gap_transcripts", f"threshold={threshold}", "fraction"), "numerator"] == expected


def test_gaps_gff3_equals_gtf(d0, models):
    a = _gaps(d0, models["gff3"]).tables["gaps"].reset_index(drop=True)
    b = _gaps(d0, models["gtf"]).tables["gaps"].reset_index(drop=True)
    pd.testing.assert_frame_equal(a, b)


def test_cds_only_gaps_are_unresolved(d0, models):
    result = _gaps(d0, models["cds_only"])
    gaps = result.tables["gaps"].set_index("transcript_id")
    assert set(gaps["category"]) == {"unresolved_cds_gap"}
    assert gaps.loc["c_intron", "motif"] == "GT-AG"
    assert gaps.loc["c_gap1", "length"] == 1
    m = _metrics(result)
    assert m.loc[("spl.annotated_intron_motif", "all", "value"), "status"] == contract.NOT_APPLICABLE
    assert m.loc[("spl.unresolved_gap_motif", "category=GT-AG", "fraction"), "numerator"] == 1
    assert m.loc[("gap.excised_stop_codons", "all", "fraction"), "status"] == contract.UNDEFINED


def test_stop_convention_uses_informative_transcripts_only():
    """3'-incomplete models (no stop at either position) are counted but are not evidence for a convention."""
    from types import SimpleNamespace

    import pandas as pd

    from ensembl.genes.annotation_qc.assessment.cds_integrity import CdsIntegrity

    def table(in_cds, after, none, segments_after=0):
        rows = ["stop_in_cds"] * in_cds + ["stop_after_cds"] * after + ["no_stop"] * none
        rows += ["stop_after_cds"] * segments_after
        return pd.DataFrame({
            "assessable": True, "p0": 0, "start_class": "canonical_ATG", "length_in_frame": True,
            "ambiguous_bases": 0, "annotated_end_nf": False, "terminal_stop": rows,
            "orf_eligible": [True] * (len(rows) - segments_after) + [False] * segments_after,
        })

    me = SimpleNamespace(threshold=0.95, declared_convention=None)
    verified = CdsIntegrity.convention(me, table(940, 2, 58))
    assert (verified["value"], verified["status"]) == ("included", "verified")
    assert verified["evidence"]["informative_transcripts"] == 942
    assert verified["evidence"]["decidable_transcripts"] == 1000 and verified["counts"]["no_stop"] == 58
    # Populations stay explicit (Q2): uninformative and minority-convention transcripts.
    ev = verified["evidence"]
    assert ev["uninformative_transcripts"] == 58
    assert (ev["minority_convention"], ev["minority_convention_transcripts"]) == ("stop_after_cds", 2)
    assert ev["share_minority_of_informative"] == 2 / 942
    # Gene segments (not ORF-eligible, Q4) are not evidence for either convention.
    with_segments = CdsIntegrity.convention(me, table(940, 2, 58, segments_after=500))
    assert with_segments["evidence"]["decidable_transcripts"] == 1000
    assert with_segments["evidence"]["not_orf_eligible_excluded"] == 500
    assert (with_segments["value"], with_segments["status"]) == ("included", "verified")
    mixed = CdsIntegrity.convention(me, table(900, 100, 0))
    assert (mixed["value"], mixed["status"]) == ("mixed", "unresolved")
    nothing = CdsIntegrity.convention(me, table(0, 0, 10))
    assert (nothing["value"], nothing["status"]) == ("unknown", "unresolved")
    assert nothing["evidence"]["share_stop_in_cds"] is None


def _corrections_example(tmp_path):
    """
    Ensembl-mammal style: t1 has two 'introns' between exon records that are sequence
    corrections (a skipped in-frame TAA, 3 bp; a skipped single base); t2 has a 60 bp
    GT-AG intron. Every gap is structurally an annotated intron.
    """
    seq = ("ATG" + "GCC" * 9) + "TAA" + ("GCC" * 10) + "G" + ("GCC" * 9 + "TAA") + "CCCCCC"
    seq += ("ATG" + "GCC" * 9) + ("GT" + "C" * 56 + "AG") + ("GCC" * 9 + "TAA")
    assert len(seq) == 220
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chrT\n" + seq + "\n")
    rows = [("gene", 1, 94, "ID=gene:g1;gene_id=g1;biotype=protein_coding"),
            ("mRNA", 1, 94, "ID=transcript:t1;Parent=gene:g1;transcript_id=t1;biotype=protein_coding")]
    for s, e in ((1, 30), (34, 63), (65, 94)):
        rows += [("exon", s, e, "Parent=transcript:t1"), ("CDS", s, e, "Parent=transcript:t1")]
    rows += [("gene", 101, 220, "ID=gene:g2;gene_id=g2;biotype=protein_coding"),
             ("mRNA", 101, 220, "ID=transcript:t2;Parent=gene:g2;transcript_id=t2;biotype=protein_coding")]
    for s, e in ((101, 130), (191, 220)):
        rows += [("exon", s, e, "Parent=transcript:t2"), ("CDS", s, e, "Parent=transcript:t2")]
    gff3 = tmp_path / "annotation.gff3"
    gff3.write_text("##gff-version 3\n" + "".join(
        f"chrT\tt\t{f}\t{s}\t{e}\t.\t+\t{'0' if f == 'CDS' else '.'}\t{a}\n" for f, s, e, a in rows))
    return fasta, gff3


def test_corrections_encoded_as_introns_stay_distinguishable(tmp_path):
    """No length threshold: category by structure, observations and diagnostics tell corrections apart."""
    fasta, gff3 = _corrections_example(tmp_path)
    collector = Gaps(load_annotation(str(gff3)))
    genome.scan(str(fasta), [collector.visit])
    result = collector.assess()
    gaps = result.tables["gaps"].set_index(["transcript_id", "start"])
    assert set(gaps["category"]) == {"annotated_intron"}
    stop_skip, base_skip, intron = gaps.loc[("t1", 31)], gaps.loc[("t1", 64)], gaps.loc[("t2", 131)]
    assert (stop_skip["length"], stop_skip["motif"], stop_skip["excised"]) == (3, "too_short", "TAA")
    assert stop_skip["frame_relation"] == "codon_boundary" and stop_skip["excised_is_stop"] is True
    assert (base_skip["length"], base_skip["motif"], base_skip["excised"]) == (1, "too_short", "G")
    assert pd.isna(base_skip["excised_is_stop"])
    assert (intron["length"], intron["motif"]) == (60, "GT-AG")
    m = _metrics(result)
    row = m.loc[("spl.coding_intron_excised_stop_codons", "all", "fraction")]
    assert (row["numerator"], row["denominator"]) == (1, 1)
    # The existing metric is unchanged: non-intron gaps only, none here.
    assert m.loc[("gap.excised_stop_codons", "all", "fraction"), "status"] == contract.UNDEFINED
    flagged = [d for d in result.diagnostics if d["code"] == "coding_intron_without_splice_motif"]
    assert sorted((d["transcript_id"], d["start"], d["value"]) for d in flagged) == [("t1", 31, 3), ("t1", 64, 1)]
    assert "excised stop codon" in next(d["detail"] for d in flagged if d["start"] == 31)
    assert all(d["severity"] == "info" for d in flagged)


def test_gene_segments_are_coding_but_not_orf_assessed(tmp_path):
    """Q4: IG/TR gene segments count as coding composition but are not ORF-eligible."""
    fasta, gff3 = _corrections_example(tmp_path)
    gff3.write_text(gff3.read_text().replace("transcript_id=t2;biotype=protein_coding",
                                             "transcript_id=t2;biotype=IG_V_gene")
                    .replace("gene_id=g2;biotype=protein_coding", "gene_id=g2;biotype=IG_V_gene"))
    model = load_annotation(str(gff3))
    assert set(model.transcripts["transcript_class"]) == {"coding"}
    assert composition.assess(model)
    collector = CdsIntegrity(model, parse_genetic_code_policy(1, None))
    genome.scan(str(fasta), [collector.visit])
    result, convention = collector.assess()
    cds = result.tables["cds"].set_index("transcript_id")
    assert not cds.loc["t2", "orf_eligible"] and cds.loc["t2", "orf_ineligible_reason"] == "gene_segment"
    assert pd.isna(cds.loc["t2", "orf_complete"])
    assert cds.loc["t2", "start_class"] == "canonical_ATG" and cds.loc["t2", "terminal_stop"] == "stop_in_cds"
    m = _metrics(result)
    assert m.loc[("cds.orf_eligibility", "category=gene_segment", "fraction"), "numerator"] == 1
    assert m.loc[("cds.orf_complete", "all", "fraction"), "denominator"] == 1  # t1 only
    assert convention["evidence"]["not_orf_eligible_excluded"] == 1


def test_near_cognate_start_is_never_a_valid_start(d0, models):
    """Q1: a near-cognate start never makes an ORF complete and is not stop-convention evidence."""
    _, _, cds = _cds(d0, models["gff3"])
    near = cds[cds["start_class"] == "near_cognate"]
    assert len(near)
    assert not near["orf_complete"].dropna().astype(bool).any()
    assert set(near["fb_start_status"]) <= {"near_cognate", "non_cognate"}


def test_feature_counts_are_zero_not_missing_for_classes_without_them(models):
    """A class present in the annotation with no CDS segments has a CDS segment count of 0 (a row), not no row."""
    m = _metrics(composition.assess(models["gff3"]))
    for cls in ("long_noncoding", "pseudogene"):
        for metric in ("ann.cds_segment_count_transcript_level", "ann.cds_segment_count_unique"):
            row = m.loc[(metric, f"class={cls}", "value")]
            assert row["status"] == contract.OK and row["value"] == 0, (metric, cls)
    classes = set(models["gff3"].transcripts["transcript_class"])
    strata = set(m.loc["ann.exon_count_transcript_level"].index.get_level_values("stratum"))
    assert strata == {"all"} | {f"class={c}" for c in classes}
