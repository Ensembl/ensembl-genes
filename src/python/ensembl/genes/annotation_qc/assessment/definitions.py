"""
Metric specification and biotype classes (data files under assessment/data/).

``metric_spec.json`` is the single source of metric definitions for Milestone 1
(ids, units, populations, numerators, denominators, applicability, bins and the
conflicts each definition resolves). ``biotype_classes.json`` maps original
biotypes to normalised classes. Both files are part of the scheme-3 identity of
every module that reads them.
"""

from __future__ import annotations

import json
import math
from functools import lru_cache
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"
SPEC_FILE = "assessment/data/metric_spec.json"
CLASSES_FILE = "assessment/data/biotype_classes.json"
REPRESENTATIVE_POLICY = "representative/canonical_tag_then_longest_cds/1"


@lru_cache(maxsize=1)
def spec() -> dict:
    return json.loads((DATA_DIR / "metric_spec.json").read_text())


def definition_version() -> str:
    return spec()["definition_version"]


def bins(name: str) -> list[float]:
    return [math.inf if e == "inf" else float(e) for e in spec()["bins"][name]]


def metrics_for(modules: set[str]) -> list[dict]:
    return [m for m in spec()["metrics"] if m["module"] in modules]


@lru_cache(maxsize=1)
def biotype_classes() -> dict:
    return json.loads((DATA_DIR / "biotype_classes.json").read_text())


@lru_cache(maxsize=4096)
def class_of(biotype: str, has_cds: bool) -> tuple[str, str]:
    """(normalised class, source) of an original biotype ('' when absent)."""
    table = biotype_classes()
    biotype = (biotype or "").strip()
    if not biotype:
        fallback = table["fallback"]
        if has_cds:
            return fallback["with_cds"], fallback["with_cds_source"]
        return fallback["without_cds"], fallback["without_cds_source"]
    for name, members in table["classes"].items():
        if biotype in members:
            return name, "declared_biotype"
    if (
        table["pseudogene_substring"] in biotype.lower()
        and biotype not in table["pseudogene_exceptions"]
    ):
        return "pseudogene", "declared_biotype"
    return table["unlisted_biotype_class"], "unlisted_biotype"
