"""AGAT statistics parser: required versus optional sections (SYNTHETIC report text)."""

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.parsers.parse_agat import (
    optional_ratio,
    parse_agat_txt_to_df,
    require_columns,
    safe_col,
    select_and_rename_metrics,
)

STATS = """\
--------------------------------- mrna ---------------------------------
Number of gene                               10
Number of mrna                               12
Total exon length (bp)                       24000
"""


def _wide(**columns):
    return pd.DataFrame({k: [v] for k, v in columns.items()})


def test_parse_prefixes_metrics_with_their_section(tmp_path):
    path = tmp_path / "stats.txt"
    path.write_text(STATS)
    rows = dict(parse_agat_txt_to_df(path).values)
    assert rows == {
        "mrna_number_of_gene": "10",
        "mrna_number_of_mrna": "12",
        "mrna_total_exon_length_(bp)": "24000",
    }


def test_missing_required_metric_fails_loudly():
    with pytest.raises(ValueError, match="mrna_number_of_gene"):
        require_columns(_wide(mrna_number_of_mrna=1), ["mrna_number_of_mrna", "mrna_number_of_gene"])


def test_report_without_mrna_section_is_rejected(tmp_path):
    path = tmp_path / "stats.txt"
    path.write_text("---- lnc_rna ----\nNumber of ncrna gene 3\n")
    with pytest.raises(ValueError, match="missing required metrics"):
        select_and_rename_metrics(path, None, tmp_path / "out.csv")


def test_optional_section_absent_gives_no_value():
    assert optional_ratio(_wide(x=1), "a_len", "a_count") is None
    assert safe_col(_wide(x=1), "absent").tolist() == [0]


def test_optional_section_half_present_is_malformed():
    with pytest.raises(ValueError, match="incomplete section"):
        optional_ratio(_wide(a_len=10), "a_len", "a_count")


def test_optional_ratio_divides_when_both_present():
    assert optional_ratio(_wide(a_len="30", a_count="3"), "a_len", "a_count").tolist() == [10.0]
