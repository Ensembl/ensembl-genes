"""G03 validity on the synthetic D0 annotations (GFF3, GTF, CDS-only) and small edge cases."""

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.assessment import contract, genome, validity
from ensembl.genes.annotation_qc.assessment.model import load_annotation

from .synthetic_d0 import write_d0


@pytest.fixture(scope="module")
def d0(tmp_path_factory):
    return write_d0(tmp_path_factory.mktemp("d0"))


@pytest.fixture(scope="module")
def lengths(d0):
    return {s.name: s.length for s in genome.scan(d0.fasta, [])}


def _run(path, lengths, **kw):
    return validity.assess(load_annotation(str(path)), lengths, **kw)


def _codes(result):
    frame = pd.DataFrame(result.diagnostics, columns=contract.DIAGNOSTIC_COLUMNS)
    return {(r.code, r.transcript_id) for r in frame.itertuples()}


def _metric(result, metric_id, stratum="all"):
    return next(m for m in result.metrics if m["metric_id"] == metric_id and m["stratum"] == stratum)


@pytest.mark.parametrize("fmt", ["gff3", "gtf"])
def test_expected_issues_and_nothing_else(d0, lengths, fmt):
    result = _run(getattr(d0, fmt), lengths)
    codes = _codes(result)
    assert codes == {
        ("sequence_not_in_fasta", ""),
        ("feature_out_of_bounds", "t_out_of_bounds"),
        ("feature_out_of_bounds", ""),  # its gene record
        ("overlapping_exons", "t_overlap"),
        ("cds_outside_exons", "t_cds_outside"),
        ("cds_phase_inconsistent", "t_bad_phase"),
        ("cds_phase_missing", "t_no_phase"),
    }
    # Partial, gapped, exceptional and alternative-start models are not invalid.
    assert _metric(result, "val.structure_issues")["numerator"] == 2
    assert _metric(result, "val.sequences_in_fasta")["numerator"] == 4
    assert _metric(result, "val.translation_exceptions")["value"] == 2


def test_phase_states_and_expected_phase(d0, lengths):
    result = _run(d0.gff3, lengths)
    phases = result.tables["cds_phase"].set_index(["transcript_id", "rank"])
    bad = d0.tx("t_bad_phase")
    assert phases.loc[("t_bad_phase", 1), "phase_state"] == "inconsistent"
    assert phases.loc[("t_bad_phase", 1), "expected_phase"] == bad.expect["expected_phases"][1]
    assert phases.loc[("t_partial5", 0), "phase_state"] == "consistent"
    assert phases.loc[("t_partial5", 1), "phase_state"] == "consistent"
    assert phases.loc[("t_minus", 1), "expected_phase"] == d0.tx("t_minus").phases[1]
    assert phases.loc[("t_no_phase", 0), "phase_state"] == "missing"
    # minus-strand rank 0 is the 5'-most (highest coordinate) segment
    minus = phases.loc["t_minus"]
    assert minus.loc[0, "Start"] > minus.loc[1, "Start"]


def test_phase_inconsistency_with_documented_exception_is_info():
    cds = pd.DataFrame(
        {
            "transcript_id": ["t", "t"], "seqid": ["s", "s"], "Start": [0, 100], "End": [10, 120],
            "Strand": ["+", "+"], "phase": ["0", "0"],
        }
    )
    states = validity.phase_states(cds, set())
    assert states["phase_state"].tolist() == ["consistent", "inconsistent"]
    assert states["expected_phase"].tolist() == [0, 2]
    states = validity.phase_states(cds.assign(phase=["x", "1"]), set())
    assert states["phase_state"].tolist() == ["invalid", "unverifiable"]


def test_partial_models_and_conventions(d0, lengths):
    result = _run(d0.gff3, lengths)
    assert _metric(result, "val.partial_models", "source=annotated|category=5_prime")["numerator"] == 1
    assert _metric(result, "val.partial_models", "source=annotated|category=3_prime")["numerator"] == 1
    assert _metric(result, "val.partial_models", "source=first_cds_phase|category=first_phase_1_or_2")["numerator"] == 1
    conventions = {c["name"]: c for c in result.summary["conventions"]}
    assert conventions["coordinate_system"]["status"] == "declared"
    assert conventions["cds_phase"]["status"] == "verified"
    assert conventions["exon_representation"]["value"] == "annotated"
    assert _metric(result, "val.stop_codon_convention")["status"] == contract.NOT_AVAILABLE


def test_cds_only_is_a_limitation_not_an_error(d0, lengths):
    result = _run(d0.cds_only_gtf, lengths)
    severities = {d["severity"] for d in result.diagnostics}
    assert severities == {"info"}
    assert _metric(result, "val.structure_issues")["numerator"] == 0
    assert _metric(result, "val.annotation_type", "category=cds_only")["value"] == 1.0
    conventions = {c["name"]: c for c in result.summary["conventions"]}
    assert conventions["exon_representation"] == {
        "name": "exon_representation", "value": "inferred_from_cds", "status": "inferred",
        "evidence": {"cds_only": 3},
    }
    assert conventions["cds_phase"]["status"] == "unresolved"
    assert conventions["biotype_source"]["value"] == "inferred_from_cds"
    assert [lim["code"] for lim in result.summary["limitations"]] == ["cds_only_representation"]


def test_without_genome_sequence_checks_are_not_available(d0):
    result = _run(d0.gff3, None)
    assert _metric(result, "val.sequences_in_fasta")["status"] == contract.NOT_AVAILABLE
    assert _metric(result, "val.sequences_in_fasta")["reason"] == "missing_input:genome"
    assert _metric(result, "val.features_within_bounds")["value"] is None


def test_strand_and_hierarchy_errors(tmp_path):
    gff = tmp_path / "bad.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "s\tt\tgene\t100\t200\t.\t+\t.\tID=g1;biotype=protein_coding\n"
        "s\tt\tmRNA\t90\t200\t.\t-\t.\tID=t1;Parent=g1;biotype=protein_coding\n"
        "s\tt\texon\t90\t150\t.\t-\t.\tParent=t1\n"
        "s\tt\texon\t160\t210\t.\t+\t.\tParent=t1\n"
        "s\tt\tCDS\t100\t130\t.\t-\t0\tParent=t1\n"
        "s\tt\tCDS\t125\t140\t.\t-\t1\tParent=t1\n"
    )
    result = validity.assess(load_annotation(str(gff)), {"s": 1000})
    codes = {c for c, _ in _codes(result)}
    assert {"strand_disagreement", "transcript_outside_gene", "exon_outside_transcript",
            "overlapping_cds_segments"} <= codes
    issues = result.tables["transcript_issues"].set_index("transcript_id")["issues"]
    assert "overlapping_cds_segments" in issues["t1"]
    # overlapping CDS segments are excluded from the phase population
    assert result.tables["cds_phase"].empty


def test_issue_total_is_reported_when_there_are_no_issues(tmp_path):
    """A clean annotation has val.issue_counts total = 0 (status ok), not a missing metric."""
    from ensembl.genes.annotation_qc.assessment import contract, runner

    fasta = tmp_path / "g.fa"
    fasta.write_text(">s1\n" + "ATGGCTGCTGCTTAA" + "A" * 100 + "\n")
    gff = tmp_path / "clean.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "s1\tt\tgene\t1\t15\t.\t+\t.\tID=g1;biotype=protein_coding\n"
        "s1\tt\tmRNA\t1\t15\t.\t+\t.\tID=t1;Parent=g1;biotype=protein_coding\n"
        "s1\tt\texon\t1\t15\t.\t+\t.\tParent=t1\n"
        "s1\tt\tCDS\t1\t15\t.\t+\t0\tParent=t1\n"
    )
    out = runner.run(runner.Options(genome=str(fasta), annotation=str(gff), outdir=str(tmp_path / "b")))
    metrics = contract.read_tsv(out / "metrics.tsv")
    rows = metrics[(metrics["metric_id"] == "val.issue_counts") & (metrics["scope"] == "all")]
    assert list(rows["statistic"]) == ["total"]
    assert rows.iloc[0]["status"] == contract.OK and rows.iloc[0]["value"] == "0"
    assert not (metrics["status"] == contract.NOT_IMPLEMENTED).any()
