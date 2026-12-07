"""
Feature-branch tests for metrics.events, ported to the historical events.py.

Source: origin/feature/annotation-qc-features tests/annotation_qc/test_events.py.
events.py is kept at its historical behaviour (G04 reuses it for legacy parity),
so the port is:

    retained   genetic code, start codon identity, stop codon, missing codons,
               frame, internal stops (verbatim)
    adapted    start-codon status: the historical events.py reports canonical /
               non_ATG; the feature branch's near_cognate / non_cognate classes are
               reproduced by assessment.cds_integrity.fb_start_status, and the
               table-aware spec classes by classify_start
    adapted    splice junctions: assess_splice_junction exists only on the feature
               branch; the same cases run against assessment.gaps.motif, except that
               gaps shorter than 4 bp are classed too_short (not "unknown")
"""

import pytest

from ensembl.genes.annotation_qc.assessment.cds_integrity import classify_start, fb_start_status
from ensembl.genes.annotation_qc.assessment.gaps import motif
from ensembl.genes.annotation_qc.metrics.events import (
    compute_cds_metrics,
    get_genetic_code,
    STANDARD_CODE,
)


# ---------------------------------------------------------------------------
# get_genetic_code
# ---------------------------------------------------------------------------


def test_get_genetic_code_standard():
    gc = get_genetic_code(1)
    assert gc.table_id == 1
    assert "TAA" in gc.stop_codons
    assert "TAG" in gc.stop_codons
    assert "TGA" in gc.stop_codons


def test_get_genetic_code_vertebrate_mt():
    gc = get_genetic_code(2)
    assert gc.table_id == 2
    # TGA is not a stop in vertebrate mitochondrial code
    assert "TGA" not in gc.stop_codons


def test_get_genetic_code_invalid():
    with pytest.raises(ValueError, match="Unknown NCBI genetic code"):
        get_genetic_code(999)


# ---------------------------------------------------------------------------
# compute_cds_metrics — start codon
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "seq, historical, feature_branch, spec_table_1",
    [
        ("ATGAAATAA", "canonical", "canonical", "canonical_ATG"),
        ("CTGAAATAA", "non_ATG", "near_cognate", "alternative_initiator"),  # position-1 variant
        ("GTGAAATAA", "non_ATG", "near_cognate", "near_cognate"),
        ("TTGAAATAA", "non_ATG", "near_cognate", "alternative_initiator"),
        ("ACGAAATAA", "non_ATG", "near_cognate", "near_cognate"),  # position-2 variant
        ("ATAAAATAA", "non_ATG", "non_cognate", "near_cognate"),  # third position: FB list excludes it
        ("CCCAAATAA", "non_ATG", "non_cognate", "other"),
    ],
)
def test_start_codon_status(seq, historical, feature_branch, spec_table_1):
    assert compute_cds_metrics(seq).start_status == historical
    assert fb_start_status(seq) == feature_branch
    assert classify_start(seq[:3], 1) == spec_table_1


def test_start_codon_identity():
    m = compute_cds_metrics("CTGAAATAA")
    assert m.start_codon == "CTG"


# ---------------------------------------------------------------------------
# compute_cds_metrics — stop codon
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "seq, expected_stop_codon, expected_status",
    [
        ("ATGAAATAA", "TAA", "canonical"),
        ("ATGAAATAG", "TAG", "canonical"),
        ("ATGAAATGA", "TGA", "canonical"),
        ("ATGAAAAAA", "AAA", "noncanonical"),
    ],
)
def test_stop_codon(seq, expected_stop_codon, expected_status):
    m = compute_cds_metrics(seq)
    assert m.stop_codon == expected_stop_codon
    assert m.stop_status == expected_status


# ---------------------------------------------------------------------------
# compute_cds_metrics — missing (too short)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("seq", ["", "AT", None])
def test_missing_codons(seq):
    m = compute_cds_metrics(seq)
    assert m.start_status == "missing"
    assert m.stop_status == "missing"
    assert m.start_codon == ""
    assert m.stop_codon == ""


# ---------------------------------------------------------------------------
# compute_cds_metrics — frame
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "seq, frame_ok",
    [
        ("ATGAAATAA", True),  # 9 nt
        ("ATGAAATA", False),  # 8 nt
        ("ATGAA", False),  # 5 nt
        ("", True),  # 0 nt — divisible by 3
    ],
)
def test_frame(seq, frame_ok):
    m = compute_cds_metrics(seq)
    assert m.frame_ok is frame_ok
    assert m.frame_error is not frame_ok


# ---------------------------------------------------------------------------
# compute_cds_metrics — internal stops
# ---------------------------------------------------------------------------


def test_no_internal_stop():
    # ATG AAA TAA — no internal stop
    m = compute_cds_metrics("ATGAAATAA")
    assert m.has_internal_stop is False


def test_internal_stop_present():
    # ATG TAA AAA TAA — TAA at codon 1 is internal
    m = compute_cds_metrics("ATGTAAAAA" + "TAA")
    assert m.has_internal_stop is True


def test_terminal_stop_not_counted_as_internal():
    # Only the last codon is a stop; should not be flagged
    m = compute_cds_metrics("ATGAAATAA")
    assert m.has_internal_stop is False


def test_custom_genetic_code_stop():
    # In vertebrate mt (table 2), TGA is a sense codon, not a stop
    mt = get_genetic_code(2)
    # ATG + TGA (sense in mt) + TAA — no internal stop under mt code
    m = compute_cds_metrics("ATGTGATAA", mt)
    assert m.has_internal_stop is False


# ---------------------------------------------------------------------------
# splice junctions (feature branch: assess_splice_junction; here: gaps.motif)
# ---------------------------------------------------------------------------


def _junction(seq):
    seq = (seq or "").upper()
    return motif(seq[:2], seq[-2:], len(seq))


@pytest.mark.parametrize(
    "seq, expected",
    [
        ("GTNNNNAG", "GT-AG"),  # major U2
        ("GCNNNNAG", "GC-AG"),  # minor U2
        ("ATNNNNAC", "AT-AC"),  # U12
        ("TTNNNNCC", "other"),  # noncanonical (FB: junction_type TT-CC, is_canonical False)
        ("GGNNNNTT", "other"),
    ],
)
def test_splice_junction_classification(seq, expected):
    assert _junction(seq) == expected


@pytest.mark.parametrize("seq", ["", "GT", "GTN", None])
def test_splice_junction_too_short(seq):
    # FB: "unknown"; here a separate too_short class, so short gaps are never mixed with N-containing ones
    assert _junction(seq) == "too_short"


def test_splice_junction_exactly_4_nt():
    assert _junction("GTAG") == "GT-AG"
