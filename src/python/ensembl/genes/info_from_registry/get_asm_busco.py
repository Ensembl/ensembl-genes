"""Retrieve and persist assembly BUSCO metrics from the registry."""

import json
import logging
import os
import sys
from pathlib import Path
from typing import Any

from ensembl.genes.mysql_helper import mysql_fetch_data

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

logger = logging.getLogger(__name__)

BUSCO_METRICS = (
    "assembly.busco",
    "assembly.busco_completeness",
    "assembly.busco_dataset",
    "assembly.busco_duplicated",
    "assembly.busco_fragmented",
    "assembly.busco_missing",
    "assembly.busco_single_copy",
    "assembly.busco_total",
    "assembly.busco_version",
    "assembly.busco_erroneus",
    "assembly.busco_mode",
)
OPTIONAL_METRICS = {"assembly.busco_erroneus"}
REQUIRED_METRICS = set(BUSCO_METRICS) - OPTIONAL_METRICS


def get_asm_busco_from_registry(
    server_info: dict[str, Any],
    assembly_accession: str | list[str],
) -> dict[str, Any]:
    """Return validated assembly BUSCO metrics for one or more accessions."""
    assembly_accessions = (
        [assembly_accession]
        if isinstance(assembly_accession, str)
        else assembly_accession
    )
    if not assembly_accessions:
        return {}

    placeholders = ",".join(["%s"] * len(assembly_accessions))
    metric_placeholders = ",".join(["%s"] * len(BUSCO_METRICS))
    registry_query = f"""
        SELECT am.metrics_name, am.metrics_value
        FROM assembly a
        JOIN assembly_metrics am ON a.assembly_id = am.assembly_id
        WHERE CONCAT(a.gca_chain, '.', a.gca_version) IN ({placeholders})
          AND am.metrics_name IN ({metric_placeholders})
    """

    rows = mysql_fetch_data(
        registry_query,
        host=server_info["registry"]["db_host"],
        user=server_info["registry"]["db_user"],
        port=server_info["registry"]["db_port"],
        database=server_info["registry"]["db_name"],
        password="",
        params=[*assembly_accessions, *BUSCO_METRICS],
    )
    if not rows:
        logger.info("No assembly BUSCO was found for %s", assembly_accessions)
        return {}

    metrics: dict[str, Any] = {}
    duplicates: set[str] = set()
    for row in rows:
        metric_name = row["metrics_name"]
        if metric_name in metrics:
            duplicates.add(metric_name)
        metrics[metric_name] = row["metrics_value"]

    if duplicates:
        duplicate_names = ", ".join(sorted(duplicates))
        raise ValueError(
            f"Multiple registry entries found for assembly BUSCO metric(s): {duplicate_names}"
        )

    missing = sorted(REQUIRED_METRICS - metrics.keys())
    if missing:
        raise ValueError(
            f"Assembly BUSCO metrics are incomplete; missing: {', '.join(missing)}"
        )

    empty = sorted(
        name
        for name, value in metrics.items()
        if name not in OPTIONAL_METRICS and value in (None, "")
    )
    if empty:
        raise ValueError(
            f"Assembly BUSCO metric(s) have empty values: {', '.join(empty)}"
        )

    logger.info("Assembly BUSCO query successful for %s", assembly_accessions)
    return metrics


def write_assembly_busco_json(
    output_path: str | Path,
    assembly_busco: dict[str, Any],
) -> Path:
    """Write assembly BUSCO metrics to the GCA output directory."""
    output_file = Path(output_path) / "assembly_busco_from_registry.json"
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open("w") as json_handle:
        json.dump(assembly_busco, json_handle, indent=2, default=str)
        json_handle.write("\n")
    logger.info("Saved assembly BUSCO metrics to %s", output_file)
    return output_file
