# ensembl-genes
Python Ensembl Gene Annotation code source repository

This repository contains Python code supporting Ensembl Genes workflows, including data processing, validation, analysis, and pipeline utilities used across gene build and annotation tasks.

The repository is structured as an installable Python package, enabling code reuse across pipelines, notebooks, and command-line tools.

## Annotation QC (`annotation-qc`)

Structural assessment of genome annotations (`annotation-qc assess`), with an optional reference
comparison and STAR junction evidence, portable HTML reports, and the comparator, benchmark and
dashboard. Code: `src/python/ensembl/genes/annotation_qc`.

| to | start with |
|---|---|
| install and run a first assessment | [`docs/annotation_qc/QUICKSTART.md`](docs/annotation_qc/QUICKSTART.md) (tested installation in a fresh environment, runnable synthetic example) |
| understand the architecture | [`docs/annotation_qc/ARCHITECTURE.md`](docs/annotation_qc/ARCHITECTURE.md) |
| understand the output contract | [`docs/annotation_qc/assessment_bundle.md`](docs/annotation_qc/assessment_bundle.md) |
| develop a new assessment component | [`docs/annotation_qc/DEVELOPMENT_GUIDE.md`](docs/annotation_qc/DEVELOPMENT_GUIDE.md) |
| select a development task | [`docs/annotation_qc/DEVELOPMENT_ROADMAP.md`](docs/annotation_qc/DEVELOPMENT_ROADMAP.md) (recommended first tasks in §4; authoritative backlog in `docs/annotation_qc/catalogues/development_backlog.json`) |
| find input requirements and metric definitions | [`docs/annotation_qc/INPUT_DATA.md`](docs/annotation_qc/INPUT_DATA.md), [`docs/annotation_qc/catalogues/`](docs/annotation_qc/catalogues/README.md) |
| contribute (people and coding agents) | [`AGENTS.md`](AGENTS.md) |
| see repository status and history | [`docs/annotation_qc/HANDOVER.md`](docs/annotation_qc/HANDOVER.md) |

**Running assessments.** Use a non-editable install in its own environment. The editable
install below is for development.

**Project data are not included.** Everything here runs on the synthetic fixtures. Authorised
project developers obtain the internal data inventory separately.

## Installation & Dependency Management

All Python dependencies should be declared in pyproject.toml.
This ensures the repository can be installed consistently and reproducibly.

For development, install the package in editable mode:

pip install -e .


This allows:

Immediate reflection of code changes

Use of the package across scripts and workflows

Cleaner dependency management via pyproject.toml

Please do not manage dependencies via ad-hoc requirements.txt files unless explicitly required for external tooling.

## Repository Structure

Each top-level directory corresponds to a specific functional area or workflow

Each directory contains its own README describing:

Purpose

Inputs / outputs

Usage details

Any workflow-specific assumptions

This top-level README provides context only — detailed documentation can be found in each folder.



## Contributing Guidelines 

When adding or modifying code:

Add dependencies to pyproject.toml

Keep functionality scoped and reusable

Update or add a README in the relevant directory if behavior changes