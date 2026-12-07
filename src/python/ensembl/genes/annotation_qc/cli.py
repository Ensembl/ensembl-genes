"""
annotation-qc CLI entry point.

Each command lives in its own module, which registers its subcommand through a
register(subparsers) function. Only the module of the command being run is
imported (lazy dispatch), so a run loads the code it needs and nothing else: a
``pairwise-compare`` run no longer loads the dashboard or benchmark code, and
changes to those do not change the implementation fingerprint recorded by the
comparator (scheme 2 hashes every loaded package file).

To add a command: append (name, module, help) to COMMANDS.

Usage:
        annotation-qc assess --genome genome.fa --annotation annotation.gtf --outdir results/
        annotation-qc report --results results/ --output report.html
"""

import argparse
import importlib
import sys
from pathlib import Path

# (command, module, one-line help). Modules marked with a leading "~" use
# top-level imports ("from parsers.annotation import ...") and are imported with
# the package directory on sys.path, as before.
COMMANDS = (
    (
        "assess",
        "ensembl.genes.annotation_qc.assessment.cli",
        "Assess one structural annotation with its genome FASTA (optionally against a reference).",
    ),
    (
        "report",
        "ensembl.genes.annotation_qc.report.cli",
        "Write a portable HTML report from an assessment result bundle.",
    ),
    (
        "pairwise-compare",
        "ensembl.genes.annotation_qc.runners.pairwise_compare",
        "Compare a completed annotation with a trusted reference annotation.",
    ),
    (
        "translation-validity",
        "~runners.assess_translation_validity",
        "Assess CDS translation validity with optional DIAMOND hits.",
    ),
    (
        "benchmark",
        "ensembl.genes.annotation_qc.benchmark.cli",
        "Import and manage comparator results for the dashboard.",
    ),
    (
        "dashboard",
        "ensembl.genes.annotation_qc.dashboard.cli",
        "Serve the local annotation-QC dashboard (localhost).",
    ),
    (
        "parse-agat",
        "~parsers.parse_agat",
        "Convert an AGAT statistics report into named metrics.",
    ),
    (
        "parse-interpro",
        "~parsers.interpro",
        "Summarise InterProScan output.",
    ),
)


def _load(module: str):
    if module.startswith("~"):
        sys.path.insert(0, str(Path(__file__).parent))
        module = module[1:]
    return importlib.import_module(module)


def _requested(argv: list[str]) -> str | None:
    """The subcommand named on the command line (first non-option word), if any."""
    for word in argv:
        if not word.startswith("-"):
            return word
    return None


def main(argv: list[str] | None = None):
    """Parse arguments, import only the requested command and dispatch to it."""
    argv = sys.argv[1:] if argv is None else argv
    parser = argparse.ArgumentParser(
        prog="annotation-qc",
        description="Run quality checks on genome annotations.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    wanted = _requested(argv)
    for name, module, help_text in COMMANDS:
        if name == wanted:
            _load(module).register(subparsers)
        else:
            subparsers.add_parser(name, help=help_text, add_help=False)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
