# Annotation QC — quick start (handover, 2026-12-10)

Every command on this page was run as written on 2026-12-10. The runs used a wheel built
from branch `feature/unified-annotation-qc`, installed into fresh virtual environments on
macOS (arm64), with Python 3.13.11 and Python 3.12.16. Nothing on this page needs network
access after installation.

**What this covers.** The unified annotation assessment is `annotation-qc assess` and
`annotation-qc report`, together with the comparator (`pairwise-compare`), `benchmark` and
`dashboard`. All of these are in this repository, under `src/python/ensembl/genes/annotation_qc`.
The CDS/protein, splice-site and UTR tools of `ensembl-annotation-metrics` (EAM) are a
**separate** package in a separate repository (§9). Nothing here calls them.

| what | version |
|---|---|
| assessment definitions (M1 modules) | `2026-12.2` |
| STAR junction support | `2026-12.j2`, policy `star_junction_support/1` |
| comparator | output contract 1.0, definitions `2026-10.1` |
| result bundle schema | 1.1 |

## 1. Install in a fresh environment

Python 3.12 or newer is required (3.12 and 3.13 are tested). Install from a checkout of this
branch. Do **not** use an editable install, and do not reuse an environment where another
checkout of `ensembl-genes` is installed (see "Running safely" below).

```bash
git clone https://github.com/Ensembl/ensembl-genes.git
```

```bash
cd ensembl-genes && git checkout feature/unified-annotation-qc
```

```bash
python3.13 -m venv ~/venvs/annotation-qc
```

```bash
~/venvs/annotation-qc/bin/python -m pip install --upgrade pip
```

```bash
~/venvs/annotation-qc/bin/python -m pip install .
```

```bash
source ~/venvs/annotation-qc/bin/activate && annotation-qc --help
```

**To reproduce the registered implementation identities** (registry status `verified`
instead of `current_checkout`), install with the pinned versions of the registration
environment. Identities include the Python and package versions, so this needs Python
3.13.13 (for example from conda-forge):

```bash
python3.13 -m venv ~/venvs/annotation-qc-pinned && ~/venvs/annotation-qc-pinned/bin/python -m pip install -c src/python/ensembl/genes/annotation_qc/constraints-unified-m2.txt .
```

With other versions the results are computed by the same code, and `manifest.json` records
which versions were used. The status is then `current_checkout` ("every listed file is
identical"), not `verified`.

The core dependencies are installed automatically: pandas, numpy, pyranges1 ≥ 1.3, pyfaidx
and biopython, plus pymysql, requests, sqlalchemy and xmltodict for other parts of
`ensembl-genes`.

Optional extras:

| extra | install command | needed for |
|---|---|---|
| `plots` | `pip install ".[plots]"` (matplotlib) | `pairwise-compare --plots-per-category` |
| `dashboard` | `pip install ".[dashboard]"` (pyyaml) | YAML experiment configurations; JSON needs nothing extra |

To build a wheel that can be copied to another machine:

```bash
python -m pip install build && python -m build --wheel --outdir dist .
```

```bash
python -m pip install dist/ensembl_genes-0.1.0-py3-none-any.whl
```

**Running safely.** `annotation-qc assess --reference` starts the comparator as
`python -m ensembl.genes.annotation_qc.runners.pairwise_compare` with the same interpreter.
`python -m` puts the *current directory* first on the import path. If you run from a folder
that contains an `ensembl/` package (for example `src/python` of another checkout), the
comparator imports that code instead of the installed one. To avoid this:

- set `export PYTHONSAFEPATH=1` (Python ≥ 3.11; tested), or run from a folder that holds no `ensembl/` directory;
- keep one environment per checkout, and do not mix `PYTHONPATH` with an installed copy of another checkout.

To check which code the comparator ran, look at
`comparisons/pairwise/comparison_manifest.json` in the bundle:
- `code_version.git_commit` is `null` for an installed wheel;
- `implementation.source_files` lists the files the comparator loaded, with their SHA-256 checksums.

## 2. Run the tests

From the checkout root, the tests run against the **installed** package:

```bash
python -m pip install "pytest>=7,<9"
```

```bash
python -m pytest -p no:cacheprovider -q tests/annotation_qc
```

Expected: `526 passed, 6 skipped`. The 6 skipped tests need the private mammalian release
configurations (`ANNOTATION_QC_MAMMAL_CONFIGS`).

To develop against the source tree without installing, use a separate environment that
holds the dependencies only:

```bash
PYTHONPATH=$PWD/src/python python -m pytest -p no:cacheprovider -q tests/annotation_qc
```

## 3–7. The runnable example

`examples/assess_mini` is shipped with the package. It holds a 4 kb synthetic genome, an
annotation, a reference and two STAR files, and has expected values for every step below.

```bash
cp -R "$(python -c 'import ensembl.genes.annotation_qc as a, os; print(os.path.dirname(a.__file__))')/examples/assess_mini" ./assess_mini
```

```bash
cd assess_mini && bash run_example.sh
```

It finishes with four `ok:` lines, one per expected table. The individual commands are below.
Compressed inputs (gzip or BGZF) are accepted under any file name, and paths may be
relative or absolute.

**3. Assessment with FASTA and GTF/GFF3 only**

```bash
annotation-qc assess --genome inputs/genome.fa --annotation inputs/annotation.gff3 --outdir results/annotation_only
```

**4. With an optional reference annotation**

This adds the comparator's metrics (`cmp.*`). Without a reference they are `not_available`
with reason `missing_input:reference`.

```bash
annotation-qc assess --genome inputs/genome.fa --annotation inputs/annotation.gff3 --reference inputs/reference.gff3 --outdir results/with_reference --comparator-arg=--evaluation-mode=protein_coding --comparator-arg=--reference-transcript-biotypes=protein_coding
```

**5. With STAR junction evidence**

The STAR `SJ.out.tab` files are declared in an evidence manifest: see
`inputs/evidence.json`, the schema `assessment/data/evidence_manifest.schema.json`, and
`docs/annotation_qc/assessment_bundle.md`.

```bash
annotation-qc assess --genome inputs/genome.fa --annotation inputs/annotation.gff3 --evidence inputs/evidence.json --outdir results/with_star
```

STAR is the only evidence type that is implemented. Other evidence types can be declared
in a manifest and are registered, but they are not read or assessed.

**6. Validate an evidence manifest**

This command validates the manifest, registers every source and reads STAR files. With
`--genome`, it also checks the sources against that FASTA. Nothing is assessed. It is not
an `annotation-qc` subcommand yet.

```bash
python -m ensembl.genes.annotation_qc.assessment.evidence.cli check --evidence inputs/evidence.json --genome inputs/genome.fa --outdir results/evidence_check
```

Exit status: 0 means valid; 1 means an invalid manifest; 2 means a source failed
registration or reading.

**7. Regenerate an HTML report**

The command reads the bundle only and works offline: the HTML file has no external resources.

```bash
annotation-qc report --results results/with_star --output results/with_star_report.html
```

`assess` writes `report.html` itself unless `--no-report` is given.

## 8. Where the outputs and definitions are

Each `--outdir` is a result bundle (schema 1.1). It is never overwritten.

| path in the bundle | content |
|---|---|
| `report.html` | the portable report |
| `metrics.tsv` | one row per metric × scope × stratum: value, numerator, denominator, unit, status (`ok`, `not_available`, `not_applicable`, `undefined`, …), reason, definition version, implementation |
| `metric_definitions.json` | the definition of every metric in `metrics.tsv` |
| `manifest.json` | inputs (SHA-256), policies, module records and implementation identities, registry status, output checksums |
| `validation.json`, `run_info.json` | input validation; run environment |
| `features/` | per-feature tables, such as `gaps.gaps.tsv.gz`, `cds_integrity.cds.tsv.gz` and `composition.transcripts.tsv.gz` |
| `distributions/`, `diagnostics/` | length and class distributions; listed diagnostics |
| `comparisons/pairwise/` | the comparator's own output bundle (contract 1.0), when `--reference` is given |
| `evidence/` | with `--evidence`: `sources.tsv`, reader outputs, and `junction_support/` (summary, features, transcripts, observed junctions, policy) |

Definitions and schemas are documented in the repository:
- `docs/annotation_qc/assessment_bundle.md`: the bundle, statuses and STAR junction support;
- `src/python/ensembl/genes/annotation_qc/assessment/data/metric_spec.json`: the M1 metric definitions;
- `assessment/data/junction_support.json`: the STAR policy and recorded decisions;
- `assessment/data/evidence_manifest.schema.json`: the evidence manifest schema;
- `src/python/ensembl/genes/annotation_qc/README.md`: the comparator and its output contract.

## 9. Separate tools (not part of the unified assessment)

| tool | where | status |
|---|---|---|
| `annotation-qc pairwise-compare`, `benchmark`, `dashboard` | this package | maintained. They run alone too; see `src/python/ensembl/genes/annotation_qc/README.md`, `dashboard/README.md` and `examples/handover_mini` |
| `annotation-qc translation-validity`, `parse-agat`, `parse-interpro`; `metrics/genome_wide_metrics.py`, `metrics/feature_wide_metrics.py` | this package | earlier standalone tools, kept as they are. They have no tests apart from the translation helpers, and they are not part of the assessment |
| EAM: `eam-cds-qc`, `eam-cds-validation(-batch)`, `eam-splice-site-consistency`, `eam-utr-qc`, `eam-plot-utr-qc`, `prepare_utr_data.py`, `evaluate_utrs.py` (UTR QC and refinement) | repository `ensembl-annotation-metrics`, branch `experimental/utr_refinement` | a separate package; install it in its **own** environment. See its README and `HANDOVER.md` |

The repository ownership, branch status and limitations are in `docs/annotation_qc/HANDOVER.md`.
