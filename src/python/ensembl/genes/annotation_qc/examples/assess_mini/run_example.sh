#!/usr/bin/env bash
# SYNTHETIC assessment example: one annotation, its genome, an optional reference and STAR evidence.
# Usage (from a copy of this folder, with annotation-qc installed in the active environment):
#     bash run_example.sh                # writes results/ (must not exist), then checks the expected values
# Every step runs offline. See README.md for what each output shows.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python}   # the interpreter of the environment where annotation-qc is installed
export PYTHONSAFEPATH=1  # the comparator subprocess must not import code from the current directory
[ -e results ] && { echo "results/ exists: remove it or run from a fresh copy" >&2; exit 1; }
mkdir results

# 1. Validate the evidence manifest and read its sources (nothing is assessed)
$PY -m ensembl.genes.annotation_qc.assessment.evidence.cli check \
    --evidence inputs/evidence.json --genome inputs/genome.fa --outdir results/evidence_check

# 2. Intrinsic assessment: FASTA and GFF3 only
annotation-qc assess --genome inputs/genome.fa --annotation inputs/annotation.gff3 \
    --outdir results/annotation_only

# 3. With a reference annotation (adds the comparator's metrics)
annotation-qc assess --genome inputs/genome.fa --annotation inputs/annotation.gff3 \
    --reference inputs/reference.gff3 --outdir results/with_reference \
    --comparator-arg=--evaluation-mode=protein_coding \
    --comparator-arg=--reference-transcript-biotypes=protein_coding

# 4. With STAR junction evidence (absolute paths work as well as relative ones)
annotation-qc assess --genome "$PWD/inputs/genome.fa" --annotation "$PWD/inputs/annotation.gff3" \
    --evidence "$PWD/inputs/evidence.json" --outdir results/with_star

# 5. Regenerate an HTML report from an existing bundle (reads the bundle only)
annotation-qc report --results results/with_star --output results/with_star_report.html

# 6. Compare key values with expected/
$PY check_outputs.py results
