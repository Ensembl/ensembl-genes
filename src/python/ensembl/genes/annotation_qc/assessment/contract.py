"""
Result contract of the standalone assessment (bundle schema 1.0).

Every module returns a ModuleResult: summary metric rows, distributions,
diagnostic records and feature-level tables. ``write_bundle`` (runner.py) writes
them in a fixed, deterministic layout; nothing in this file computes a metric.

Statuses (a zero value never stands in for any of them):

    ok                     value computed
    not_available          an input the metric needs was not supplied or cannot
                           be used (reason names it, e.g. missing_input:reference)
    not_applicable         the metric does not apply to this annotation or
                           population (e.g. UTR length for a CDS-only annotation)
    undefined              a ratio with a zero denominator
    insufficient_evidence  inputs present but too little information to decide
                           (e.g. stop-codon convention with no decidable model)
    failed                 the module raised an error (reason holds the message)
    not_implemented        a catalogue metric of a module not delivered yet

Coordinates in every table are one-based and inclusive (GFF convention).
"""

from __future__ import annotations

import gzip
import io
import math
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

BUNDLE_SCHEMA_VERSION = "1.0"

OK = "ok"
NOT_AVAILABLE = "not_available"
NOT_APPLICABLE = "not_applicable"
UNDEFINED = "undefined"
INSUFFICIENT_EVIDENCE = "insufficient_evidence"
FAILED = "failed"
NOT_IMPLEMENTED = "not_implemented"
STATUSES = (
    OK,
    NOT_AVAILABLE,
    NOT_APPLICABLE,
    UNDEFINED,
    INSUFFICIENT_EVIDENCE,
    FAILED,
    NOT_IMPLEMENTED,
)

METRIC_COLUMNS = [
    "module",
    "metric_id",
    "scope",
    "stratum",
    "statistic",
    "value",
    "numerator",
    "denominator",
    "unit",
    "status",
    "reason",
    "definition_version",
    "implementation",
]
DISTRIBUTION_COLUMNS = [
    "metric_id",
    "scope",
    "stratum",
    "bin_label",
    "bin_start",
    "bin_end",
    "count",
]
DIAGNOSTIC_COLUMNS = [
    "module",
    "code",
    "severity",
    "seqid",
    "start",
    "end",
    "strand",
    "gene_id",
    "transcript_id",
    "feature",
    "value",
    "detail",
]
SEVERITIES = ("error", "warning", "info")


@dataclass
class ModuleResult:
    """Everything one module produced. Tables are pandas DataFrames."""

    module: str
    status: str = OK
    reason: str = ""
    metrics: list[dict] = field(default_factory=list)
    distributions: list[dict] = field(default_factory=list)
    diagnostics: list[dict] = field(default_factory=list)
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    summary: dict = field(default_factory=dict)

    # -- metric rows ------------------------------------------------------
    def value(
        self,
        metric_id: str,
        value,
        unit: str,
        scope: str = "all",
        stratum: str = "all",
        statistic: str = "value",
    ) -> None:
        """A value that is not a ratio (counts, lengths, N50)."""
        self.metrics.append(
            _row(
                self.module,
                metric_id,
                scope,
                stratum,
                statistic,
                value,
                None,
                None,
                unit,
                OK,
                "",
            )
        )

    def ratio(
        self,
        metric_id: str,
        numerator: int,
        denominator: int,
        scope: str = "all",
        stratum: str = "all",
        unit: str = "fraction",
    ) -> None:
        """numerator / denominator, ``undefined`` when the denominator is zero."""
        if denominator:
            self.metrics.append(
                _row(
                    self.module,
                    metric_id,
                    scope,
                    stratum,
                    "fraction",
                    numerator / denominator,
                    numerator,
                    denominator,
                    unit,
                    OK,
                    "",
                )
            )
        else:
            self.metrics.append(
                _row(
                    self.module,
                    metric_id,
                    scope,
                    stratum,
                    "fraction",
                    None,
                    numerator,
                    denominator,
                    unit,
                    UNDEFINED,
                    "zero_denominator",
                )
            )

    def unavailable(
        self,
        metric_id: str,
        status: str,
        reason: str,
        unit: str = "",
        scope: str = "all",
        stratum: str = "all",
        statistic: str = "value",
    ) -> None:
        """A metric that could not be given a value (status is never ok here)."""
        if status == OK or status not in STATUSES:
            raise ValueError(f"not a missing-value status: {status!r}")
        self.metrics.append(
            _row(
                self.module,
                metric_id,
                scope,
                stratum,
                statistic,
                None,
                None,
                None,
                unit,
                status,
                reason,
            )
        )

    def summary_of(
        self,
        metric_id: str,
        values,
        unit: str,
        bins: list[float],
        scope: str = "all",
        stratum: str = "all",
        not_applicable_reason: str = "",
    ) -> None:
        """
        Summary statistics (n, mean, median, min, max) and a binned distribution.

        With no values the statistics are ``not_applicable`` when a reason is
        given (the population does not exist in this annotation), else
        ``undefined`` (an empty population that could have existed).
        """
        series = pd.Series(values, dtype="float64").dropna()
        self.metrics.append(
            _row(
                self.module,
                metric_id,
                scope,
                stratum,
                "n",
                int(len(series)),
                None,
                None,
                "count",
                OK,
                "",
            )
        )
        if series.empty:
            status = NOT_APPLICABLE if not_applicable_reason else UNDEFINED
            reason = not_applicable_reason or "empty_population"
            for stat in ("mean", "median", "min", "max"):
                self.unavailable(metric_id, status, reason, unit, scope, stratum, stat)
            return
        for stat, val in (
            ("mean", float(series.mean())),
            ("median", float(series.median())),
            ("min", float(series.min())),
            ("max", float(series.max())),
        ):
            self.metrics.append(
                _row(
                    self.module,
                    metric_id,
                    scope,
                    stratum,
                    stat,
                    val,
                    None,
                    None,
                    unit,
                    OK,
                    "",
                )
            )
        self.distributions.extend(binned(metric_id, series, bins, scope, stratum))

    def categories(
        self,
        metric_id: str,
        counts: dict,
        scope: str = "all",
        stratum: str = "all",
        unit: str = "count",
    ) -> None:
        """Categorical counts: one distribution row per category, plus fractions."""
        total = int(sum(counts.values()))
        for category in sorted(counts, key=str):
            self.distributions.append(
                {
                    "metric_id": metric_id,
                    "scope": scope,
                    "stratum": stratum,
                    "bin_label": str(category),
                    "bin_start": None,
                    "bin_end": None,
                    "count": int(counts[category]),
                }
            )
            self.ratio(
                metric_id,
                int(counts[category]),
                total,
                scope,
                f"{stratum}|category={category}" if stratum != "all" else f"category={category}",
                unit="fraction",
            )

    def diagnostic(self, code: str, severity: str, **fields) -> None:
        if severity not in SEVERITIES:
            raise ValueError(f"unknown severity {severity!r}")
        record = {column: fields.get(column, "") for column in DIAGNOSTIC_COLUMNS}
        record.update(module=self.module, code=code, severity=severity)
        self.diagnostics.append(record)


def _row(
    module, metric_id, scope, stratum, statistic, value, num, den, unit, status, reason
) -> dict:
    return {
        "module": module,
        "metric_id": metric_id,
        "scope": scope,
        "stratum": stratum,
        "statistic": statistic,
        "value": value,
        "numerator": num,
        "denominator": den,
        "unit": unit,
        "status": status,
        "reason": reason,
    }


def bin_label(start: float, end: float) -> str:
    """Label of the half-open bin [start, end) for integer-valued data."""
    if math.isinf(end):
        return f">={_num(start)}"
    if end - start == 1:
        return _num(start)
    return f"{_num(start)}-{_num(end - 1)}"


def _num(x: float) -> str:
    return str(int(x)) if float(x).is_integer() else repr(float(x))


def binned(
    metric_id: str, series: pd.Series, edges: list[float], scope: str, stratum: str
) -> list[dict]:
    """Counts per half-open bin [edge_i, edge_i+1); every bin written, empty or not."""
    edges = [float(e) for e in edges]
    counts = pd.cut(series, bins=edges, right=False, include_lowest=True)
    per_bin = counts.value_counts(sort=False)
    rows = []
    for interval, count in per_bin.items():
        rows.append(
            {
                "metric_id": metric_id,
                "scope": scope,
                "stratum": stratum,
                "bin_label": bin_label(interval.left, interval.right),
                "bin_start": interval.left,
                "bin_end": None if math.isinf(interval.right) else interval.right,
                "count": int(count),
            }
        )
    outside = int(((series < edges[0]) | (series >= edges[-1])).sum())
    if outside:
        rows.append(
            {
                "metric_id": metric_id,
                "scope": scope,
                "stratum": stratum,
                "bin_label": "outside_bins",
                "bin_start": None,
                "bin_end": None,
                "count": outside,
            }
        )
    return rows


# -- deterministic writers ----------------------------------------------------


def _format(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        if math.isnan(value):
            return ""
        return repr(value) if not value.is_integer() else str(int(value))
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def to_tsv_text(frame: pd.DataFrame, columns: list[str] | None = None) -> str:
    """TSV with fixed column order, "" for missing values, no index, LF endings."""
    columns = list(columns or frame.columns)
    out = io.StringIO()
    out.write("\t".join(columns) + "\n")
    for record in frame.reindex(columns=columns).itertuples(index=False, name=None):
        out.write(
            "\t".join(_format(None if _isna(v) else v).replace("\t", " ") for v in record)
            + "\n"
        )
    return out.getvalue()


def _isna(value) -> bool:
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def write_tsv(path: Path, frame: pd.DataFrame, columns: list[str] | None = None) -> None:
    """Plain TSV, or gzip when the name ends in .gz (header mtime 0: reproducible)."""
    text = to_tsv_text(frame, columns).encode()
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with open(path, "wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
                gz.write(text)
    else:
        path.write_bytes(text)


def read_tsv(path: Path) -> pd.DataFrame:
    """Read a bundle table back (strings kept as written; "" as missing)."""
    return pd.read_csv(
        path, sep="\t", dtype=str, keep_default_na=False, na_values=[""]
    )
