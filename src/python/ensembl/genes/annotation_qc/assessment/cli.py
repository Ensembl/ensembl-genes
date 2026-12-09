"""annotation-qc assess: standalone structural assessment of one annotation."""

from __future__ import annotations

import sys

from ensembl.genes.annotation_qc.assessment.cds_integrity import DEFAULT_STOP_THRESHOLD
from ensembl.genes.annotation_qc.assessment.gaps import DEFAULT_SHORT_GAP_THRESHOLDS


def _thresholds(text: str) -> tuple[int, ...]:
    values = tuple(sorted({int(v) for v in text.split(",") if v.strip()}))
    if not values or min(values) < 1:
        raise ValueError("thresholds must be positive integers")
    return values


def _add_args(parser) -> None:
    required = parser.add_argument_group("required arguments")
    required.add_argument("--genome", required=True, help="Genome FASTA (plain, gzip or BGZF).")
    required.add_argument("--annotation", required=True, help="Annotation to assess (GFF3/GTF/Tiberius, may be .gz).")
    required.add_argument("--outdir", required=True, help="New (or empty) output directory for the result bundle.")

    inputs = parser.add_argument_group("optional inputs")
    inputs.add_argument(
        "--reference", default=None,
        help="Reference annotation: runs the pairwise comparator (G07) unchanged. Without it, "
        "reference metrics are reported as not_available (missing_input:reference).",
    )
    inputs.add_argument(
        "--evidence", action="append", default=[], metavar="MANIFEST",
        help="Optional evidence manifest (JSON, evidence_manifest/1.0). Repeatable. Sources are registered "
        "(existence, size, SHA-256, declared metadata) and written to evidence/; sources with a reader (STAR "
        "SJ.out.tab) are read and checked against the genome, and STAR junctions are compared with the "
        "annotated introns and CDS gaps (evidence/junction_support/). Without it the assessment needs no evidence.",
    )
    inputs.add_argument(
        "--annotation-format", choices=("auto", "gff3", "gtf", "tiberius"), default="auto",
        help="Annotation format (default: detect from content).",
    )
    inputs.add_argument(
        "--seqname-map", default=None,
        help="Two-column TSV/CSV: annotation seqname -> FASTA seqname (also passed to the comparator).",
    )

    policy = parser.add_argument_group("scientific policies (all recorded in manifest.json)")
    policy.add_argument("--genetic-code", type=int, default=1, help="Default NCBI translation table (default 1).")
    policy.add_argument(
        "--genetic-code-override", action="append", default=[], metavar="SEQNAME=TABLE",
        help="Translation table for one sequence, e.g. MT=2 (TABLE none: not assessed). Organelle-named "
        "sequences (MT, chrM, Pt, ...) are not assessed without one. Repeatable.",
    )
    policy.add_argument(
        "--stop-codon-convention", choices=("included", "excluded"), default=None,
        help="Declare whether CDS records include the stop codon. Default: verify from the sequence.",
    )
    policy.add_argument(
        "--stop-convention-threshold", type=float, default=DEFAULT_STOP_THRESHOLD,
        help=f"Share of decidable models needed to verify the convention (default {DEFAULT_STOP_THRESHOLD}).",
    )
    policy.add_argument(
        "--short-gap-thresholds", type=_thresholds,
        default=DEFAULT_SHORT_GAP_THRESHOLDS,
        help="Comma-separated reporting cut-offs for short gaps in bp (default 4,10,25,30,60). "
        "They never classify gaps.",
    )
    policy.add_argument(
        "--contig-break-min-n", type=int, default=10,
        help="Minimum run of N that separates contigs for asm.contig_* (default 10).",
    )

    junction = parser.add_argument_group(
        "junction support policy (with --evidence; defaults in assessment/data/junction_support.json, recorded in "
        "manifest.json)")
    junction.add_argument("--junction-min-unique-reads", type=int, default=None,
                          help="Headline: unique reads one observation of one source must reach (default 2).")
    junction.add_argument("--junction-unique-read-levels", default=None, metavar="N,N,...",
                          help="Unique-read threshold sensitivity levels (default 1,2,5).")
    junction.add_argument("--junction-overhang-sensitivity", type=int, default=None,
                          help="Overhang sensitivity: max_overhang of the qualifying observation (default 12).")
    junction.add_argument("--junction-sensitivity-exclude", action="append", default=None, metavar="LIMITATION",
                          help="Limitation code whose sources are left out of pooled_all_excluding_flagged "
                          "(repeatable; default low_content and provenance_unverified).")
    junction.add_argument("--junction-undeclared-length-limits", choices=["assessable_qualified", "not_assessable"],
                          default=None, help="Features of sources without declared intron length limits "
                          "(default assessable_qualified; strict sensitivity always reported).")
    scope = parser.add_argument_group("scope and comparator")
    scope.add_argument(
        "--analysis-scope", action="append", default=[], metavar="ID=SEQ[,SEQ...]",
        help="Named sequence subset reported beside the whole input (scope 'all'); also passed to "
        "the comparator. Repeatable.",
    )
    scope.add_argument(
        "--comparator-arg", action="append", default=[], metavar="ARG",
        help="Argument passed verbatim to pairwise-compare, e.g. --comparator-arg=--evaluation-mode=coding. "
        "Repeatable.",
    )
    scope.add_argument("--no-report", action="store_true", help="Do not write report.html after assessing.")


def register(subparsers) -> None:
    parser = subparsers.add_parser(
        "assess",
        help="Assess one structural annotation with its genome FASTA (optionally against a reference).",
        description="Standalone structural annotation assessment from a genome FASTA and a GFF3/GTF "
        "annotation. Writes a result bundle (metrics.tsv, manifest.json, ...) and report.html.",
    )
    _add_args(parser)
    parser.set_defaults(func=_run)


def _run(args) -> None:
    from ensembl.genes.annotation_qc.assessment import runner

    try:
        options = runner.Options(
            genome=args.genome,
            annotation=args.annotation,
            outdir=args.outdir,
            reference=args.reference,
            annotation_format=args.annotation_format,
            seqname_map=args.seqname_map,
            genetic_code=args.genetic_code,
            genetic_code_overrides=list(args.genetic_code_override),
            stop_codon_convention=args.stop_codon_convention,
            stop_convention_threshold=args.stop_convention_threshold,
            short_gap_thresholds=tuple(args.short_gap_thresholds),
            contig_break_min_n=args.contig_break_min_n,
            analysis_scopes=runner.parse_scopes(args.analysis_scope),
            comparator_args=list(args.comparator_arg),
            evidence_manifests=list(args.evidence),
            junction_policy={
                "headline_min_unique_reads": args.junction_min_unique_reads,
                "unique_read_levels": [int(v) for v in args.junction_unique_read_levels.split(",")]
                if args.junction_unique_read_levels else None,
                "overhang_sensitivity_min_bp": args.junction_overhang_sensitivity,
                "sensitivity_excluded_limitations": args.junction_sensitivity_exclude,
                "undeclared_length_limits": args.junction_undeclared_length_limits,
            },
        )
        outdir = runner.run(options, argv=sys.argv)
    except (FileExistsError, FileNotFoundError, ValueError) as error:
        sys.exit(f"ERROR: {error}")
    print(f"Result bundle written to {outdir}")
    if not args.no_report:
        from ensembl.genes.annotation_qc.report import render

        path = render.write_report(outdir, outdir / "report.html")
        print(f"Report written to {path}")
