"""annotation-qc report: portable HTML report from an assessment result bundle."""

from __future__ import annotations

import sys
from pathlib import Path


def register(subparsers) -> None:
    parser = subparsers.add_parser(
        "report",
        help="Write a portable HTML report from an assessment result bundle.",
        description="Read a result bundle written by 'annotation-qc assess' and write one self-contained "
        "HTML file (works offline). Nothing is recomputed.",
    )
    parser.add_argument("--results", required=True, help="Result bundle directory (contains manifest.json).")
    parser.add_argument("--output", required=True, help="HTML file to write.")
    parser.set_defaults(func=_run)


def _run(args) -> None:
    from ensembl.genes.annotation_qc.report import render

    bundle = Path(args.results)
    if not (bundle / "manifest.json").exists():
        sys.exit(f"ERROR: {bundle} is not an assessment result bundle (no manifest.json)")
    print(f"Report written to {render.write_report(bundle, Path(args.output))}")
