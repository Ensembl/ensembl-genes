"""
CDS-versus-UTR regression test (tiny SYNTHETIC annotations; no private data).

The same CDS-only predictions are compared with two references whose coding models are
identical: reference A has no UTRs; reference B adds 5' and 3' UTRs (longer exons, UTR-only
exons, wider transcript and gene records). Expectation:

    a metric of coding agreement must not change because UTRs were added to the reference.

UTR_SENSITIVE lists every metric allowed to change, and why. Any other change fails.
"""

import csv
import subprocess
import sys

import pytest

CLI = [sys.executable, "-m", "ensembl.genes.annotation_qc.cli"]
POLICIES = {"A": ("all", "all"), "B": ("longest_cds", "longest_cds"), "C": ("canonical", "longest_cds")}
QUERY_FORMS = ("cds_lines_only", "exon_lines_equal_cds")
GENOME_LENGTH = 90000

# gene id, strand, [one transcript: (CDS segments, exons with UTRs in reference B)]; one-based inclusive
REFERENCE = [
    ("single_exact", "+", [([(1001, 1900)], [(801, 2100)])]),
    ("multi_exact", "+", [([(3001, 3200), (3501, 3700), (4001, 4200)],
                           [(2501, 2600), (2951, 3200), (3501, 3700), (4001, 4400), (4701, 4800)])]),
    ("minus_exact", "-", [([(6001, 6150), (6501, 6700), (7001, 7150)],
                           [(5801, 6150), (6501, 6700), (7001, 7300), (7601, 7700)])]),
    ("long_utr", "+", [([(10001, 10300), (10601, 10900)],
                        [(9001, 9400), (9801, 10300), (10601, 11400), (13001, 14000)])]),
    ("utr_exon_only", "+", [([(16001, 16300), (16601, 16900)], [(15901, 16300), (16601, 17000), (18001, 18600)])]),
    ("utr_intron_only", "+", [([(24001, 24300)], [(22001, 22200), (23901, 24400)])]),
    ("boundary_plus", "+", [([(30001, 30300), (30601, 30900), (31201, 31500)],
                             [(29801, 30300), (30601, 30900), (31201, 31700)])]),
    ("boundary_minus", "-", [([(34001, 34200), (34501, 34800)], [(33801, 34200), (34501, 35000)])]),
    ("not_predicted", "+", [([(38001, 38300)], [(37801, 38500)])]),
    ("diff_splice", "+", [([(42001, 42300), (42601, 42900)], [(41801, 42300), (42601, 43100)])]),
    ("split_gene", "+", [([(46001, 46300), (46601, 46900), (47201, 47500)],
                          [(45801, 46300), (46601, 46900), (47201, 47700)])]),
    ("merge_left", "+", [([(50001, 50300)], [(49801, 50400)])]),
    ("merge_right", "+", [([(50601, 50900)], [(50501, 51100)])]),
    # the 3' UTR of the first gene covers the CDS of the next: pairing gains a candidate
    ("utr_over_neighbour", "+", [([(54001, 54300)], [(53901, 55500)])]),
    ("neighbour", "+", [([(55001, 55300)], [(54901, 55400)])]),
    # a prediction with an opposite-strand CDS overlap gains a same-strand partner through a UTR
    ("minus_under", "-", [([(60001, 60300)], [(59951, 60350)])]),
    ("plus_utr_over", "+", [([(62001, 62300)], [(59901, 60500), (61901, 62400)])]),
    # the reference gene's own UTR reaches a same-strand prediction
    ("ref_strand_masked", "-", [([(64001, 64300)], [(64001, 64300), (65001, 65300)])]),
    # equal CDS lengths: the UTRs must not choose the longest_cds transcript (first in file wins)
    ("iso_tie", "+", [([(70001, 70300), (70601, 70900)], [(69951, 70300), (70601, 70950)]),
                      ([(70001, 70330), (70631, 70900)], [(69601, 70330), (70631, 71500)])]),
    # identical CDS in two genes, one prediction: UTRs may change which gene is paired, never TP
    ("dup_a", "+", [([(74001, 74300)], [(73951, 74350)])]),
    ("dup_b", "+", [([(74001, 74300)], [(73501, 74350)])]),
    ("no_utr_both", "+", [([(78001, 78300)], [(78001, 78300)])]),
]

_CDS = {gene: tx[0][0] for gene, _, tx in REFERENCE}
# predicted gene, strand, CDS segments
PREDICTIONS = [
    *[(f"p_{g}", s, _CDS[g]) for g, s, _ in REFERENCE
      if g in ("single_exact", "multi_exact", "minus_exact", "long_utr", "utr_over_neighbour", "neighbour",
               "plus_utr_over", "iso_tie", "no_utr_both")],
    ("p_dup", "+", _CDS["dup_a"]),
    ("p_long_utr_extra", "+", [(13201, 13500)]),  # inside a UTR exon of long_utr, which has its own exact prediction
    ("p_utr_exon", "+", [(18101, 18400)]),  # inside a UTR exon; shares no CDS with utr_exon_only
    ("p_utr_intron", "+", [(22501, 22800)]),  # inside a UTR intron of utr_intron_only
    # same intron chain, different translation boundaries
    ("p_boundary_plus", "+", [(30031, 30300), (30601, 30900), (31201, 31470)]),
    ("p_boundary_minus", "-", [(34001, 34200), (34501, 34770)]),
    ("p_diff_splice", "+", [(42001, 42280), (42601, 42900)]),
    ("p_split_a", "+", [(46001, 46300), (46601, 46900)]),
    ("p_split_b", "+", [(47201, 47500)]),
    ("p_merge", "+", [(50001, 50300), (50601, 50900)]),
    ("p_opposite", "+", [(60101, 60200)]),
    ("p_ref_opposite", "+", [(64101, 64200)]),
    ("p_ref_utr_minus", "-", [(65101, 65200)]),
]

# Every metric allowed to differ between references A and B.
UTR_SENSITIVE = {
    # exon coordinates, so UTR boundaries and UTR introns count
    "reference_multi_exon_genes": "UTR-only exons change the exon count",
    "exon_coordinate_exact_reference": "requires identical UTR-inclusive exons",
    "exon_structural_exact_match": "exon reciprocal overlap and UTR introns",
    "exon_intron_chain_best_pair": "UTR introns are in the exon chain",
    "exon_intron_chain_any_pair": "UTR introns are in the exon chain",
    "ref_unique_exon_introns_recovered": "reference UTR introns join the denominator",
    # same-strand partner found through the UTR-inclusive pairing span
    "locus_detection_gene_span": "a span overlap through a UTR detects the locus",
    "locus_detection_exonic": "exon overlap may be UTR only",
    "span_only_detection": "a prediction in a UTR intron",
    "detected_without_cds_overlap": "span contact, no CDS",
    "missed_reference_genes": "span contact leaves Missed",
    "strand_mismatch_reference": "a same-strand span partner takes precedence",
    "cds_outcome_missed": "same split as missed_reference_genes (no shared CDS either way)",
    "cds_outcome_span_only": "no shared CDS either way; only the absence is re-labelled",
    "cds_outcome_strand_mismatch": "same-strand span partner takes precedence",
    "query_matched": "a prediction in a UTR gains a partner",
    "query_matched_without_cds_overlap": "as query_matched, reported separately",
    "query_novel": "a prediction in a UTR stops being Novel",
    "query_novel_Novel_no_reference_overlap": "as query_novel",
    "strand_mismatch_query": "a same-strand span partner takes precedence",
}
# Must never change: the coding measures named in the audit.
CDS_MEASURES = (
    "exact_cds_one_to_one_tp", "exact_cds_one_to_one_recall", "exact_cds_one_to_one_precision",
    "exact_cds_one_to_one_f1", "exact_cds_gene_pairs", "exact_cds_reference_with_candidate_unmatched",
    "exact_cds_query_with_candidate_unmatched", "locus_recovery_cds_overlap", "ref_genes_without_cds_overlap",
    "cds_coordinate_exact_reference", "cds_coordinate_exact_query", "cds_coordinate_exact_reference_multi_cds",
    "cds_coordinate_exact_reference_single_cds", "cds_structural_exact_match", "partial_cds",
    "cds_intron_chain_best_pair", "cds_intron_chain_any_pair", "ref_unique_cds_introns_recovered",
    "query_unique_cds_introns_supported", "cds_outcome_exact", "cds_outcome_terminal_diff", "cds_outcome_diff_chain",
    "cds_outcome_partial_lt08", "split_reference_genes", "split_query_genes_involved", "merge_query_genes",
    "merge_reference_genes_involved", "one_counterpart_reference_genes", "reference_genes", "reference_genes_with_cds",
    "reference_multi_cds_genes", "query_genes", "query_genes_with_cds",
)
# Per-gene columns that must agree when the gene shares CDS with a partner.
CDS_COLUMNS = (
    "classification_cds", "cds_matched_id", "best_cds_match_transcript_id", "best_cds_match_own_transcript_id",
    "cds_overlap", "cds_intron_chain_match", "cds_intron_chain_any_pair", "cds_coordinate_exact", "cds_shared_bases",
    "cds_locus_recovered", "cds_start_diff_bp", "cds_stop_diff_bp", "cds_introns_missing", "cds_introns_extra",
    "counterpart_count", "counterpart_ids", "one_to_one_partner", "has_cds", "max_cds_count", "cds_outcome",
)
# Which of two equally good partners is reported depends on gene-record order.
PARTNER_TIE = {"dup_a", "dup_b", "p_dup"}
EXPECTED_OUTCOMES = {
    "single_exact": ("exact", "exact"), "multi_exact": ("exact", "exact"), "minus_exact": ("exact", "exact"),
    "long_utr": ("exact", "exact"), "no_utr_both": ("exact", "exact"), "iso_tie": ("exact", "exact"),
    "utr_over_neighbour": ("exact", "exact"), "neighbour": ("exact", "exact"), "plus_utr_over": ("exact", "exact"),
    "dup_a": ("exact", "exact"), "dup_b": ("exact", "exact"),
    "boundary_plus": ("terminal_diff", "terminal_diff"), "boundary_minus": ("terminal_diff", "terminal_diff"),
    "diff_splice": ("diff_chain", "diff_chain"), "split_gene": ("partial_lt08", "partial_lt08"),
    "merge_left": ("partial_lt08", "partial_lt08"), "merge_right": ("partial_lt08", "partial_lt08"),
    "not_predicted": ("missed", "missed"), "minus_under": ("strand_mismatch", "strand_mismatch"),
    "utr_exon_only": ("missed", "span_only"), "utr_intron_only": ("missed", "span_only"),
    "ref_strand_masked": ("strand_mismatch", "span_only"),
}


def _gff(seqid, kind, start, end, strand, attrs, phase="."):
    return "\t".join((seqid, "synthetic", kind, str(start), str(end), ".", strand, phase, attrs))


def _utr_pieces(exons, cds):
    """Parts of the exons outside the CDS, as (start, end, side) with side 'left' or 'right'."""
    first, last = cds[0][0], cds[-1][1]
    pieces = []
    for start, end in exons:
        if start < first:
            pieces.append((start, min(end, first - 1), "left"))
        if end > last:
            pieces.append((max(start, last + 1), end, "right"))
    return pieces


def _write_reference(path, with_utr):
    lines = ["##gff-version 3"]
    for gene, strand, transcripts in REFERENCE:
        exons_of = [(exons if with_utr else cds) for cds, exons in transcripts]
        start = min(e[0] for exons in exons_of for e in exons)
        end = max(e[1] for exons in exons_of for e in exons)
        lines.append(_gff("1", "gene", start, end, strand, f"ID=gene:{gene};biotype=protein_coding"))
        for i, ((cds, _), exons) in enumerate(zip(transcripts, exons_of), 1):
            tid = f"{gene}.t{i}"
            tag = ";tag=Ensembl_canonical" if i == 1 else ""
            attrs = f"ID=transcript:{tid};Parent=gene:{gene};biotype=protein_coding{tag}"
            lines.append(_gff("1", "mRNA", exons[0][0], exons[-1][1], strand, attrs))
            lines += [_gff("1", "exon", s, e, strand, f"Parent=transcript:{tid}") for s, e in exons]
            for s, e, side in _utr_pieces(exons, cds):
                kind = "five_prime_UTR" if (side == "left") == (strand == "+") else "three_prime_UTR"
                lines.append(_gff("1", kind, s, e, strand, f"Parent=transcript:{tid}"))
            lines += [_gff("1", "CDS", s, e, strand, f"ID=CDS:{tid};Parent=transcript:{tid}", "0") for s, e in cds]
    path.write_text("\n".join(lines) + "\n")


def _write_query(path, form):
    lines = ["##gff-version 3"]
    for gene, strand, cds in PREDICTIONS:
        lines.append(_gff("1", "gene", cds[0][0], cds[-1][1], strand, f"ID={gene}"))
        lines.append(_gff("1", "mRNA", cds[0][0], cds[-1][1], strand, f"ID={gene}.t1;Parent={gene}"))
        if form == "exon_lines_equal_cds":
            lines += [_gff("1", "exon", s, e, strand, f"Parent={gene}.t1") for s, e in cds]
        lines += [_gff("1", "CDS", s, e, strand, f"ID=cds_{gene};Parent={gene}.t1", "0") for s, e in cds]
    path.write_text("\n".join(lines) + "\n")


def _rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.fixture(scope="module")
def comparisons(tmp_path_factory):
    root = tmp_path_factory.mktemp("cds_utr")
    (root / "genome.fa").write_text(">1\n" + "ACGT" * (GENOME_LENGTH // 4) + "\n")
    _write_reference(root / "reference_A.gff3", with_utr=False)
    _write_reference(root / "reference_B.gff3", with_utr=True)
    for form in QUERY_FORMS:
        _write_query(root / f"{form}.gff3", form)
    out = {}
    for ref in "AB":
        for policy, (ref_sel, query_sel) in POLICIES.items():
            for form in QUERY_FORMS:
                outdir = root / f"{ref}_{policy}_{form}"
                argv = CLI + [
                    "pairwise-compare",
                    "--reference", f"reference_{ref}.gff3", "--query", f"{form}.gff3",
                    "--genome", "genome.fa", "--genome-mismatch", "error",
                    "--evaluation-mode", "protein_coding", "--reference-transcript-biotypes", "protein_coding",
                    "--reference-transcript-selection", ref_sel, "--query-transcript-selection", query_sel,
                    "--export-evaluated-models", "ids", "--outdir", outdir.name,
                ]  # fmt: skip
                done = subprocess.run(argv, cwd=root, capture_output=True, text=True, check=False)
                assert done.returncode == 0, done.stderr[-3000:]
                out[(ref, policy, form)] = outdir
    return {"root": root, "out": out}


def _metrics(directory):
    return {r["metric_id"]: r for r in _rows(directory / "metrics.tsv") if r["scope_id"] == "all"}


def _details(directory, side):
    return {r["gene_id"]: r for r in _rows(directory / "comparison_details.tsv") if r["source"] == side}


def _pair_of_runs(comparisons, policy, form):
    return comparisons["out"][("A", policy, form)], comparisons["out"][("B", policy, form)]


CASES = [(p, f) for p in POLICIES for f in QUERY_FORMS]


def test_fixture_coding_annotation_is_identical(comparisons):
    def cds_lines(name):
        return [ln for ln in (comparisons["root"] / name).read_text().splitlines() if "\tCDS\t" in ln]

    a, b = cds_lines("reference_A.gff3"), cds_lines("reference_B.gff3")
    assert a and a == b
    text = (comparisons["root"] / "reference_B.gff3").read_text()
    assert "five_prime_UTR" in text and "three_prime_UTR" in text
    assert "UTR" not in (comparisons["root"] / "reference_A.gff3").read_text()


@pytest.mark.parametrize("policy,form", CASES)
def test_cds_metrics_do_not_change_when_utrs_are_added(comparisons, policy, form):
    a_dir, b_dir = _pair_of_runs(comparisons, policy, form)
    a, b = _metrics(a_dir), _metrics(b_dir)
    assert set(a) == set(b)
    for metric in CDS_MEASURES:
        assert metric not in UTR_SENSITIVE
        for field in ("numerator", "denominator", "value", "status"):
            assert a[metric][field] == b[metric][field], (metric, field)


@pytest.mark.parametrize("policy,form", CASES)
def test_only_documented_metrics_change(comparisons, policy, form):
    a_dir, b_dir = _pair_of_runs(comparisons, policy, form)
    a, b = _metrics(a_dir), _metrics(b_dir)
    fields = ("numerator", "denominator", "value", "status")
    changed = {m for m in a if any(a[m][f] != b[m][f] for f in fields)}
    assert changed <= set(UTR_SENSITIVE), sorted(changed - set(UTR_SENSITIVE))


def test_expected_headline_values(comparisons):
    a = _metrics(comparisons["out"][("A", "B", "cds_lines_only")])
    # 9 exact predictions + p_dup (dup_a and dup_b share one prediction, so one pair)
    assert (a["exact_cds_one_to_one_tp"]["numerator"], a["reference_genes"]["numerator"]) == ("10", "22")
    assert a["query_genes"]["numerator"] == "22"
    # 11 exact (both dup genes), 2 boundary, 1 splice, 1 split, 2 merge; the others share no CDS
    assert a["locus_recovery_cds_overlap"]["numerator"] == "17"
    # multi, minus, long_utr, iso_tie, boundary x 2 of the 9 multi-segment reference genes
    for metric in ("cds_intron_chain_best_pair", "cds_intron_chain_any_pair"):
        assert (a[metric]["numerator"], a[metric]["denominator"]) == ("6", "9")


@pytest.mark.parametrize(
    "metric,change",
    [
        ("locus_detection_gene_span", 3),
        ("locus_detection_exonic", 2),
        ("span_only_detection", 1),
        ("detected_without_cds_overlap", 3),
        ("missed_reference_genes", -2),
        ("cds_outcome_missed", -2),
        ("cds_outcome_span_only", 3),
        ("cds_outcome_strand_mismatch", -1),
        ("strand_mismatch_reference", -1),
        ("query_matched", 5),
        ("query_matched_without_cds_overlap", 5),
        ("query_novel", -4),
        ("query_novel_Novel_no_reference_overlap", -4),
        ("strand_mismatch_query", -1),
        ("exon_coordinate_exact_reference", -10),
    ],
)
def test_utr_sensitive_metrics_change_as_expected(comparisons, metric, change):
    a, b = (_metrics(comparisons["out"][(r, "B", "cds_lines_only")]) for r in "AB")
    assert int(b[metric]["numerator"]) - int(a[metric]["numerator"]) == change


def test_utr_only_prediction_never_recovers_a_locus(comparisons):
    for ref in "AB":
        genes = _details(comparisons["out"][(ref, "B", "cds_lines_only")], "reference")
        for gene in ("utr_exon_only", "utr_intron_only", "ref_strand_masked"):
            assert genes[gene]["cds_shared_bases"] == "0", (ref, gene)
            assert genes[gene]["cds_locus_recovered"].lower() == "false", (ref, gene)


@pytest.mark.parametrize("ref,index", [("A", 0), ("B", 1)])
def test_reference_outcomes(comparisons, ref, index):
    genes = _details(comparisons["out"][(ref, "B", "cds_lines_only")], "reference")
    assert {g: genes[g]["cds_outcome"] for g in EXPECTED_OUTCOMES} == {g: o[index] for g, o in EXPECTED_OUTCOMES.items()}


@pytest.mark.parametrize("policy,form", CASES)
@pytest.mark.parametrize("side", ["reference", "consensus"])
def test_per_gene_cds_columns_agree_where_cds_is_shared(comparisons, policy, form, side):
    a_dir, b_dir = _pair_of_runs(comparisons, policy, form)
    a, b = _details(a_dir, side), _details(b_dir, side)
    assert set(a) == set(b)
    for gene, row in a.items():
        assert row["cds_shared_bases"] == b[gene]["cds_shared_bases"], gene
        if row["cds_shared_bases"] == "0" or gene in PARTNER_TIE:
            continue
        for column in CDS_COLUMNS:
            assert row[column] == b[gene][column], (gene, column)


@pytest.mark.parametrize("policy", POLICIES)
def test_one_to_one_pairs_differ_only_inside_a_tied_component(comparisons, policy):
    a_dir, b_dir = _pair_of_runs(comparisons, policy, "cds_lines_only")
    key = ("query_gene_id", "reference_gene_id", "cds_start", "cds_end", "cds_segments")
    a = {r["query_gene_id"]: tuple(r[k] for k in key) for r in _rows(a_dir / "cds_exact_one_to_one_pairs.tsv")}
    b = {r["query_gene_id"]: tuple(r[k] for k in key) for r in _rows(b_dir / "cds_exact_one_to_one_pairs.tsv")}
    assert set(a) == set(b)
    assert {q for q in a if a[q] != b[q]} == {"p_dup"}
    assert a["p_dup"][1] == "dup_a" and b["p_dup"][1] == "dup_b"
    assert a["p_dup"][2:] == b["p_dup"][2:]


@pytest.mark.parametrize("policy", ["B", "C"])
@pytest.mark.parametrize("table", ["splice_sites_by_position.tsv", "cds_introns_by_length.tsv"])
def test_splice_tables_are_identical(comparisons, policy, table):
    a_dir, b_dir = _pair_of_runs(comparisons, policy, "cds_lines_only")
    assert (a_dir / table).read_bytes() == (b_dir / table).read_bytes()


def test_longest_cds_tie_is_not_decided_by_utrs(comparisons):
    for ref in "AB":
        genes = _details(comparisons["out"][(ref, "B", "cds_lines_only")], "reference")
        assert genes["iso_tie"]["best_cds_match_own_transcript_id"] == "iso_tie.t1", ref
        assert genes["iso_tie"]["cds_coordinate_exact"].lower() == "true", ref
