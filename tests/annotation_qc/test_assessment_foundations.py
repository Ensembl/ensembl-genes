"""Standalone assessment foundations: result contract, metric spec, shared model, FASTA, G01."""

import gzip
import json
import math

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.assessment import assembly, contract, definitions, genome, structure
from ensembl.genes.annotation_qc.assessment.model import load_annotation, standardized_view
from ensembl.genes.annotation_qc.metrics.pairwise import contract as comparator_contract

from .synthetic_d0 import gtf_cds, write_d0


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


# -- result contract ------------------------------------------------------------


def test_ratio_with_zero_denominator_is_undefined_not_zero():
    r = contract.ModuleResult("m")
    r.ratio("x.frac", 0, 0)
    r.ratio("x.frac", 0, 5, stratum="s")
    assert r.metrics[0]["status"] == contract.UNDEFINED
    assert r.metrics[0]["value"] is None
    assert r.metrics[0]["reason"] == "zero_denominator"
    assert r.metrics[1]["status"] == contract.OK and r.metrics[1]["value"] == 0


def test_unavailable_never_ok():
    r = contract.ModuleResult("m")
    with pytest.raises(ValueError):
        r.unavailable("x", contract.OK, "")
    with pytest.raises(ValueError):
        r.unavailable("x", "zero", "")
    r.unavailable("x", contract.NOT_AVAILABLE, "missing_input:reference")
    assert r.metrics[0]["value"] is None


def test_summary_of_empty_population():
    r = contract.ModuleResult("m")
    r.summary_of("a", [], "bp", [0, 10, math.inf], not_applicable_reason="no_utr_records")
    r.summary_of("b", [], "bp", [0, 10, math.inf])
    stats = {(m["metric_id"], m["statistic"]): m for m in r.metrics}
    assert stats[("a", "n")]["value"] == 0 and stats[("a", "n")]["status"] == contract.OK
    assert stats[("a", "mean")]["status"] == contract.NOT_APPLICABLE
    assert stats[("b", "median")]["status"] == contract.UNDEFINED
    assert not r.distributions


def test_bins_are_half_open_and_report_outside_values():
    rows = contract.binned("m", pd.Series([0, 1, 1, 9, 10, 25, -1.0]), [0, 1, 10, 20], "all", "all")
    counts = {row["bin_label"]: row["count"] for row in rows}
    assert counts == {"0": 1, "1-9": 3, "10-19": 1, "outside_bins": 2}
    open_end = contract.binned("m", pd.Series([5, 500]), [0, 10, math.inf], "all", "all")
    assert [r["bin_label"] for r in open_end] == ["0-9", ">=10"]
    assert open_end[1]["bin_end"] is None


def test_categories_give_counts_and_fractions():
    r = contract.ModuleResult("m")
    r.categories("c", {"b": 1, "a": 3})
    assert [d["bin_label"] for d in r.distributions] == ["a", "b"]
    assert [m["stratum"] for m in r.metrics] == ["category=a", "category=b"]
    assert r.metrics[0]["value"] == 0.75


def test_tsv_writer_is_deterministic(tmp_path):
    frame = pd.DataFrame({"a": [1, None, 2.5], "b": ["x\ty", True, ""]})
    contract.write_tsv(tmp_path / "one.tsv.gz", frame)
    contract.write_tsv(tmp_path / "two.tsv.gz", frame)
    assert (tmp_path / "one.tsv.gz").read_bytes() == (tmp_path / "two.tsv.gz").read_bytes()
    text = gzip.decompress((tmp_path / "one.tsv.gz").read_bytes()).decode()
    assert text == "a\tb\n1\tx y\n\ttrue\n2.5\t\n"
    back = contract.read_tsv(tmp_path / "one.tsv.gz")
    assert back["a"].isna().tolist() == [False, True, False]


# -- metric specification -------------------------------------------------------


def test_metric_spec_is_complete_and_versioned():
    spec = definitions.spec()
    assert spec["definition_version"] == definitions.definition_version()
    ids = [m["metric_id"] for m in spec["metrics"]]
    assert len(ids) == len(set(ids))
    modules = {"assembly", "composition", "validity", "cds_integrity", "gaps", "reference"}
    required = {"metric_id", "module", "definition", "unit", "kind", "population",
                "applicability", "definition_status"}
    for metric in spec["metrics"]:
        assert required <= set(metric), metric["metric_id"]
        assert metric["module"] in modules
        if metric["bins"]:
            assert definitions.bins(metric["bins"])
    for topic in ("stop_codon", "phase", "partial", "genetic_code", "start_codons", "gaps",
                  "transcript_population", "representative_policies", "counting_units"):
        assert spec["conventions"][topic]


def test_comparator_definitions_unchanged_and_not_reused():
    spec = definitions.spec()
    assert spec["comparator"]["definition_version"] == comparator_contract.DEFINITION_VERSION
    assert spec["comparator"]["contract"] == comparator_contract.CONTRACT_VERSION
    comparator_ids = set(comparator_contract.metric_definitions())
    assert len(comparator_ids) == 66
    assert not comparator_ids & {m["metric_id"] for m in spec["metrics"]}


@pytest.mark.parametrize(
    "biotype,has_cds,expected",
    [
        ("protein_coding", True, ("coding", "declared_biotype")),
        ("lncRNA", False, ("long_noncoding", "declared_biotype")),
        ("snoRNA", False, ("small_noncoding", "declared_biotype")),
        ("processed_pseudogene", False, ("pseudogene", "declared_biotype")),
        ("polymorphic_pseudogene", True, ("coding", "declared_biotype")),
        ("made_up_type", False, ("misc_noncoding", "unlisted_biotype")),
        ("", True, ("coding", "inferred_from_cds")),
        ("", False, ("unclassified", "no_biotype")),
    ],
)
def test_biotype_classes(biotype, has_cds, expected):
    assert definitions.class_of(biotype, has_cds) == expected


# -- shared annotation model ----------------------------------------------------


def test_gff3_and_gtf_give_the_same_model(d0, models):
    gff3, gtf = models["gff3"], models["gtf"]
    cols = ["transcript_id", "gene_id", "seqid", "Strand", "annotation_type", "transcript_class",
            "canonical_tag", "tag_cds_start_nf", "tag_cds_end_nf", "documented_exception"]
    a = gff3.transcripts[cols].sort_values("transcript_id").reset_index(drop=True)
    b = gtf.transcripts[cols].sort_values("transcript_id").reset_index(drop=True)
    pd.testing.assert_frame_equal(a, b)
    key = ["transcript_id", "Start", "End"]
    assert gff3.exons[key].sort_values(key).values.tolist() == gtf.exons[key].sort_values(key).values.tolist()
    # CDS differ only by the stop codon (Ensembl GTF excludes it from the CDS).
    for t in d0.txs:
        if not t.cds:
            continue
        want, _ = gtf_cds(t)
        got = gtf.cds.loc[gtf.cds["transcript_id"] == t.tid, ["Start", "End"]]
        assert sorted(map(tuple, got.values.tolist())) == sorted(want), t.tid
        got3 = gff3.cds.loc[gff3.cds["transcript_id"] == t.tid, ["Start", "End"]]
        assert sorted(map(tuple, got3.values.tolist())) == sorted(t.cds), t.tid


def test_percent_encoded_gff3_biotypes_equal_plain_ones(d0, models, tmp_path):
    """biotype=protein%5Fcoding is protein_coding (GFF3 percent-encoding); the comparator parser is unchanged."""
    from ensembl.genes.annotation_qc.parsers.annotation import parse_gff3
    from ensembl.genes.annotation_qc.parsers.annotation_normalise import normalise_gff3

    encoded = {"protein_coding": "protein%5Fcoding", "processed_pseudogene": "processed%5Fpseudogene",
               "lncRNA": "lnc%52NA"}
    text = d0.gff3.read_text()
    for plain, enc in encoded.items():
        text = text.replace(f"biotype={plain}\n", f"biotype={enc}\n").replace(f"biotype={plain};", f"biotype={enc};")
    assert "%5F" in text and "%52" in text
    path = tmp_path / "encoded.gff3"
    path.write_text(text)
    plain_model, enc_model = models["gff3"], load_annotation(str(path))
    for table, cols in (("genes", ["gene_id", "gene_biotype", "gene_class"]),
                        ("transcripts", ["transcript_id", "transcript_biotype", "gene_biotype", "transcript_class"])):
        a = getattr(plain_model, table)[cols].sort_values(cols[0]).reset_index(drop=True)
        b = getattr(enc_model, table)[cols].sort_values(cols[0]).reset_index(drop=True)
        pd.testing.assert_frame_equal(a, b)
    n_encoded = sum(1 for line in text.splitlines()
                    if ("\tgene\t" in line or "transcript_id=" in line.split("\t")[-1] and "Parent=gene:" in line)
                    and "%" in line)
    assert enc_model.parse_diagnostics["percent_decoded_biotypes"] == n_encoded > 0
    assert plain_model.parse_diagnostics["percent_decoded_biotypes"] == 0
    # The shared comparator parser still returns the value as written.
    raw_biotypes = set(normalise_gff3(pd.DataFrame(parse_gff3(str(path))))["transcript_biotype"])
    assert "protein%5Fcoding" in raw_biotypes and "protein_coding" not in raw_biotypes


def test_model_keeps_phase_tags_exceptions_and_extras(d0, models):
    gff3, gtf = models["gff3"], models["gtf"]
    tx = gff3.transcripts.set_index("transcript_id")
    assert tx.loc["t_full", "canonical_tag"] and not tx.loc["t_alt", "canonical_tag"]
    assert tx.loc["t_partial5", "tag_cds_start_nf"] and tx.loc["t_partial3", "tag_cds_end_nf"]
    assert tx.loc["t_partial5", "tag_mrna_nf"] == "mRNA_start_NF"
    # percent-encoding decoded (GFF3) and identical to the GTF value
    assert tx.loc["t_selenoprotein", "attr_transl_except"].endswith(",aa:Sec)")
    assert tx.loc["t_selenoprotein", "documented_exception"] == (
        gtf.transcripts.set_index("transcript_id").loc["t_selenoprotein", "documented_exception"]
    )
    assert tx.loc["t_gap1_doc", "documented_exception"].startswith("exception=")
    assert tx.loc["t_pseudo", "transcript_class"] == "pseudogene"
    phases = gff3.cds.set_index("transcript_id")["phase"]
    assert phases.loc["t_partial5"].tolist() == ["2", "0"]
    assert phases.loc["t_no_phase"].tolist() == [".", "."]
    assert phases.loc["t_bad_phase"].tolist() == ["0", "0"]
    assert gff3.parse_diagnostics["multi_parent_children"] == 2
    assert gff3.parse_diagnostics["extra_feature_rows_unlinked"] == 0
    kinds = gtf.extras["kind"].value_counts().to_dict()
    assert kinds["stop_codon"] == sum(1 for t in d0.txs if t.cds and t.has_stop)
    assert set(gff3.extras["kind"]) == {"utr5", "utr3"}


def test_cds_only_model(models):
    m = models["cds_only"]
    assert set(m.transcripts["annotation_type"]) == {"cds_only"}
    assert m.exons["inferred"].all()
    assert set(m.cds["phase"]) == {"."}
    assert (m.transcripts["transcript_class_source"] == "inferred_from_cds").all()


def test_standardized_view(models):
    view = standardized_view(models["gff3"])
    assert list(view.columns[:13]) == ["Feature", "Chromosome", "Start", "End", "Strand", "ID", "Parent",
                                       "gene_id", "transcript_id", "biotype", "tag", "phase", "feature_length"]
    assert (view["feature_length"] == view["End"] - view["Start"]).all()
    counts = view["Feature"].value_counts()
    assert counts["exon"] == 42 and counts["CDS"] == 38


# -- genome and G01 -------------------------------------------------------------


def test_fasta_records_plain_and_gzip(d0, tmp_path):
    plain = dict(genome.records(str(d0.fasta)))
    gz = tmp_path / "genome.fa.gz"
    gz.write_bytes(gzip.compress(d0.fasta.read_bytes()))
    assert dict(genome.records(str(gz))) == plain
    assert plain["chr1"].decode() == d0.sequence("chr1")
    dup = tmp_path / "dup.fa"
    dup.write_text(">a\nACGT\n>a\nACGT\n")
    with pytest.raises(ValueError, match="duplicate"):
        list(genome.records(str(dup)))


def test_sequence_access_reverse_complement():
    seq = genome.Sequence("s", b"AACCGGTTnR")
    assert seq.get(0, 4) == "AACC"
    assert seq.get(0, 4, "-") == "GGTT"
    assert seq.get(8, 10, "-") == "YN"
    with pytest.raises(IndexError):
        seq.get(5, 11)


def test_composition_counts():
    stats = genome.composition("s", b"ACGTacgtNNNNNNNNNNNNRryX-", 10)
    assert (stats.a, stats.c, stats.g, stats.t, stats.n) == (2, 2, 2, 2, 12)
    assert stats.ambiguous == 3 and stats.invalid == 1
    assert stats.lower == 4 + 2  # acgt + ry
    assert stats.n_runs == 1 and stats.contig_lengths == [8, 5]


def test_assembly_module_on_d0(d0):
    stats = genome.scan(d0.fasta, [], contig_break_min_n=10)
    result = assembly.assess(stats, 10)
    values = {(m["metric_id"], m["statistic"]): m for m in result.metrics}
    lengths = {k: len("".join(v)) for k, v in d0.genome.seqs.items()}
    assert values[("asm.sequence_count", "value")]["value"] == 4
    assert values[("asm.total_length", "value")]["value"] == sum(lengths.values())
    assert values[("asm.contig_count", "value")]["value"] == 5
    assert values[("asm.n_run_count", "value")]["value"] == 1
    soft = values[("asm.soft_masked_fraction", "fraction")]
    assert soft["numerator"] == 180 and soft["status"] == contract.OK
    amb = values[("asm.ambiguous_fraction", "fraction")]
    assert amb["numerator"] == 1
    n50, _ = assembly.nx(list(lengths.values()), 0.5)
    assert values[("asm.sequence_n50", "value")]["value"] == n50
    unmasked = assembly.assess([genome.composition("x", b"ACGT", 10)], 10)
    soft = next(m for m in unmasked.metrics if m["metric_id"] == "asm.soft_masked_fraction")
    assert soft["status"] == contract.NOT_APPLICABLE


# -- structure ------------------------------------------------------------------


def test_gaps_and_contacts(models):
    m = models["gff3"]
    gaps, _ = structure.intervals_gaps(m.cds[m.cds["transcript_id"].isin(["t_gap1", "t_gap3_stop"])])
    lengths = dict(zip(gaps["transcript_id"], gaps["gap_end"] - gaps["gap_start"]))
    assert lengths == {"t_gap1": 1, "t_gap3_stop": 3}
    exon_gaps, contacts = structure.intervals_gaps(m.exons)
    assert set(exon_gaps["transcript_id"]) >= {"t_full", "t_intron3"}
    assert "t_gap1" not in set(exon_gaps["transcript_id"])
    assert contacts.set_index("transcript_id").loc["t_overlap", "kind"] == "overlap"


def test_utr_intervals_annotated_and_inferred_agree(models):
    gff3, gtf = models["gff3"], models["gtf"]
    a = structure.utr_intervals(gff3)
    b = structure.utr_intervals(gtf)
    key = ["transcript_id", "Start", "End", "side"]
    assert set(a["source"]) == {"annotated"}
    assert sorted(map(tuple, a[key].values.tolist())) == sorted(map(tuple, b[key].values.tolist()))
    no_utr = gff3.extras.iloc[0:0]
    inferred = structure.utr_intervals(
        type(gff3)(gff3.path, gff3.format, gff3.genes, gff3.transcripts, gff3.exons, gff3.cds,
                   no_utr, gff3.parse_diagnostics)
    )
    assert set(inferred["source"]) == {"inferred_exon_minus_cds"}
    # Inferred from GFF3 CDS (stop inside) equals the annotated UTRs.
    assert sorted(map(tuple, inferred[key].values.tolist())) == sorted(map(tuple, a[key].values.tolist()))
    minus = a[a["transcript_id"] == "t_minus"].set_index("side")
    assert minus.loc["5", "Start"] > minus.loc["3", "Start"]


def test_per_transcript_counts(d0, models):
    per = structure.per_transcript(models["gff3"])
    full = d0.tx("t_full")
    assert per.loc["t_full", "exon_count"] == 3
    assert per.loc["t_full", "cds_length"] == sum(e - s for s, e in full.cds)
    assert per.loc["t_lnc", "cds_segment_count"] == 0
    assert json.loads(json.dumps(int(per.loc["t_alt", "exon_count"]))) == 2
