# Annotation QC — repository handover (2026-12-10)

This page covers where the annotation assessment code lives, what each part is, and what is
known to be incomplete.

**Documentation map:**

| document | for |
|---|---|
| [QUICKSTART.md](QUICKSTART.md) | installing, testing, running the example |
| [assessment_bundle.md](assessment_bundle.md) | every output file, column and definition version |
| [ARCHITECTURE.md](ARCHITECTURE.md) | code layout, extension points, which file changes which implementation identity |
| [INPUT_DATA.md](INPUT_DATA.md) | inputs per capability, development data tiers and dataset classes, release products, generators |
| [DATA_ACCESS.md](DATA_ACCESS.md) | data-root variables, what goes in Git, data-use rules, reproducing results |
| [DEVELOPMENT_GUIDE.md](DEVELOPMENT_GUIDE.md) | how to add an evidence module (STAR as the worked example), registration |
| [DEVELOPMENT_ROADMAP.md](DEVELOPMENT_ROADMAP.md) | recommended first tasks, tasks, decisions, missing inputs, data type → task map |
| [catalogues/](catalogues/README.md) | the same information as TSV/JSON with stable ids, plus a consistency check |
| [AGENTS.md](../../AGENTS.md) | rules for coding agents and contributors |

**Project data are not in this repository.** Named datasets, storage locations and data-use
assignments are in an internal data inventory for authorised project developers
([INPUT_DATA.md §3](INPUT_DATA.md#3-project-data-authorised-developers)).

## 1. Repositories and ownership

| repository | branch | role |
|---|---|---|
| `Ensembl/ensembl-genes` (this one) | **`feature/unified-annotation-qc`** | **Authoritative** for the unified assessment (`annotation-qc assess`/`report`), STAR evidence, the comparator, benchmark and dashboard. Not pushed or merged. |
| `ensembl-annotation-metrics` (EAM; remote `leannehaggerty/ensembl-annotation-metrics`) | **`experimental/utr_refinement`** (`63941af`; `211bcab` and earlier are pushed, `63941af` (handover notes) is local) | **Authoritative** for the CDS/protein QC, splice-site consistency, UTR completeness, UTR assessment and refinement (`utr_qc`), and the dataset split. It is a separate package with no code shared with this repository. `main` is 5 commits behind. |

Where each implemented component lives:

| component | location | status |
|---|---|---|
| G01 assembly, G02 composition, G03 validity, G04 CDS integrity, G06 gaps, G07 reference agreement | `annotation_qc/assessment/` | maintained; definitions `2026-12.2`; registered, scheme 3 |
| Evidence manifest and registration; STAR reader; STAR junction support | `annotation_qc/assessment/evidence/` | maintained; `2026-12.j2`; registered |
| HTML report | `annotation_qc/report/` | maintained |
| Comparator (`pairwise-compare`) | `annotation_qc/runners/pairwise_compare.py`, `metrics/pairwise/`, `parsers/`, `reports/pairwise_*` | maintained; contract 1.0; called **unchanged** by `assess --reference` |
| Benchmark and dashboard | `annotation_qc/benchmark/`, `annotation_qc/dashboard/` | maintained; the mammal dashboard v1.0.1 lineage |
| Implementation registry | `annotation_qc/benchmark/implementation_registry.json` | maintained: verified builds with their evidence |
| `translation-validity`, `metrics/events.py`, `parsers/diamond.py` | this package | earlier standalone tool. Its helpers are tested; it is not used by `assess`. |
| `parse-agat`, `parse-interpro`, `metrics/genome_wide_metrics.py`, `metrics/feature_wide_metrics.py`, `notebooks/Example.ipynb` | this package | earlier standalone scripts, kept as they are; untested; not used by `assess` |
| CDS/protein validation (DIAMOND, SwissProt), splice-site consistency, UTR completeness | EAM `ensembl_annotation_metrics` | separate tools; candidates for future integration (not integrated) |
| UTR assessment and refinement, refined GTF handover | EAM `utr_qc` | separate tool. It **modifies** annotation, so it stays outside the assessment. |
| Gene confidence scripts | EAM `src/ensembl_annotation_gene_confidence/` | separate scripts with their own `pyproject.toml`. They are **not** installed by EAM's package. |

## 2. Branches and worktrees of this repository

No branch, tag or worktree was deleted or merged during the handover.

| branch | relation to `feature/unified-annotation-qc` | note |
|---|---|---|
| `feature/annotation-qc`, `-dashboard`, `-pairwise-compare`, `-output-contract`, `-intron-investigation`, `-dashboard-contract-v1`, `-dashboard-pig-summary`, `-mammal-dashboard`, `-mammal-dashboard-v1.0.1`, `audit/cds-utr-sensitivity` | ancestors (fully contained) | historical. `-mammal-dashboard`, `-dashboard-pig-summary` and `-output-contract` are pushed to `origin`. |
| `feature/annotation-qc-dashboard-fungi-apicomplexa` (`ccd8bfe`) | **4 commits not contained** | dashboard clade overview and backbone views, plus a validation severity change. A candidate to merge; it needs review because it touches `benchmark/validation.py`. |
| `main` (`ab3cda2`) | 187 commits not contained | the branch was cut from an older `main`. Merging needs a rebase or merge plan (see below). |
| tags `mammal-dashboard-v1.0.0`, `unified-annotation-qc-m1.0` | contained | release markers |

All worktrees were clean at handover. The one exception is the untracked `.claude/` folder of
the main checkout, which is local agent configuration and now ignored. An unrelated checkout
on another branch (`update/mouse_genomes_pp`) has untracked work, `mouse_genomes_regen/` and
one test; it is outside annotation QC and was not touched.

**Earlier uncommitted work is preserved.**
- The EAM UTR refinement code (`refinement.py`, `refined_gtf.py`, `test_refinement.py`, and
  13 modified files) was only in a working tree on 2026-12-07. It was committed as EAM
  `5e27546` (2026-12-07) and `211bcab` (2026-12-09), and both are pushed.
- The older standalone copy `ensembl_utr_qc` (no commits, about 9.7 GB, mostly data) is an
  earlier snapshot of the same package. Its source matches EAM's history up to `d8b221f`:
  every function and test name in it exists there. It is superseded, and was left untouched.

## 3. Handover changes in this repository

| commit | change |
|---|---|
| `82b975e` | cleanup: removed five 0-byte, unreferenced placeholder modules (`metrics/features.py`, `metrics/geneset.py`, `reports/plotting_utils.py`, `reports/tabular_reports.py`, `runners/genebuild_stats.py`); `.gitignore` now covers `.claude/`, `.ruff_cache/`, `qc/` and `annotation_qc_results/` |
| `5b61fee` | **packaging fix**: `report/templates/*` and `config/*` are now package data. Before this, `annotation-qc assess` failed in any non-editable (wheel) install. Adds `tests/annotation_qc/test_packaging.py`. |
| `6bde816` | `examples/assess_mini`: a runnable synthetic example with expected outputs; `tests/annotation_qc/test_assess_example.py` |
| `62276e3` | test-only: a documentation test reads the READMEs from the checkout, so the suite also passes against an installed wheel |
| `d396622` | `constraints-unified-m2.txt`: pinned versions of the registration environment. A fresh install with it reports `verified` for every registered component. |
| (docs) | this file, `QUICKSTART.md`, README pointers |

None of these changes alters an implementation identity. The six M1 modules, the bundle
writer, `evidence_registration`, `ev_star_sj` and `ev_junction_support` keep their registered
fingerprints and are `verified`.

**File classification** (`src/python/ensembl/genes/annotation_qc`, its tests and docs):

| class | files |
|---|---|
| required and maintained | `assessment/`, `report/`, `runners/pairwise_compare.py`, `metrics/pairwise/`, `parsers/` (except `parse_agat.py` and `interpro.py`), `reports/pairwise_*.py`, `benchmark/`, `dashboard/`, `identity.py`, `cli.py`, `assessment/data/*.json`, `benchmark/*.json`, `docs/annotation_qc/*` |
| required for tests and reproducibility | `tests/annotation_qc/`, `tests/test_annotation_qc_diamond.py`, `examples/handover_mini`, `examples/assess_mini`, `constraints-mammal-v1.txt` (comparator v1 environment), `constraints-unified-m2.txt` (unified registration environment), `benchmark/implementation_registry.json`. The registry's evidence entries keep the original machine paths as provenance records. |
| historical, worth preserving | `MAMMAL_DASHBOARD_HANDOVER.md`, `comparator_cleanup_report.md` (repository root); `annotation_qc/README.md` §"onboarding guideline" (written for the earlier folder layout) |
| superseded or uncertain, kept and documented | `runners/assess_translation_validity.py`, `metrics/events.py`, `parsers/parse_agat.py`, `parsers/interpro.py`, `metrics/genome_wide_metrics.py`, `metrics/feature_wide_metrics.py`, `notebooks/Example.ipynb`, `config/*` (used by `parse-agat`) |
| generated or disposable (removed or ignored) | the five empty placeholders (removed); `__pycache__/`, `.pytest_cache/`, `.ruff_cache/`, `.claude/`, local result folders (ignored) |

Development evidence outside the repository is kept unchanged in the internal handover
archive (available to project developers). That includes the milestone reports, every
historical result bundle and the regression tables.

## 4. Remaining limitations

- **Packaging**
  - The package name is `ensembl-genes` 0.1.0, which is all of `ensembl-genes`. It brings
    pymysql, requests, sqlalchemy and xmltodict, which annotation QC does not use.
  - It is not published on PyPI. Install from a checkout or a built wheel.
  - The 6 skipped tests need private mammalian configurations.
- **Registry status depends on the environment.** Scheme-3 identities include the Python and
  package versions. Outside the pinned environment (`constraints-unified-m2.txt`, Python
  3.13.13), runs report `current_checkout` rather than `verified`.
- **Comparator subprocess**
  - It runs `python -m` and inherits the current directory on its import path. Use
    `PYTHONSAFEPATH=1` or a neutral working directory (QUICKSTART §1).
  - A code fix (`-P`, or a fixed `cwd`) would change the `reference` module identity, so it
    needs focused regression and re-registration. It is deferred.
- **Evidence manifest check** is not an `annotation-qc` subcommand. Adding it changes the
  comparator's loaded-files identity, so it is deferred. Use
  `python -m ensembl.genes.annotation_qc.assessment.evidence.cli check`.
- **Evidence coverage**
  - STAR `SJ.out.tab` is the only evidence that is read and assessed.
  - Protein-to-genome, long-read, coverage and UTR evidence are design only (Part B of the
    bundle schema) and **not available**.
  - The tasks are in [DEVELOPMENT_ROADMAP.md](DEVELOPMENT_ROADMAP.md).
- **Deferred intrinsic task:** the coding span with or without stop codons, and the CDS/UTR
  overlap diagnostics (M2.1c decision 11). These are `task.intrinsic.coding_boundary` and
  `task.intrinsic.cds_utr_overlap`.
- **Platforms:** tested on macOS arm64 only (Python 3.12.16 and 3.13.11). Linux has not been
  re-run since the mammal dashboard v1.0.1.

## 5. Consolidation

No migration was done. A safe plan is proposed separately, in the internal handover report
(`MIGRATION_PROPOSAL.md`). It covers integrating `fungi-apicomplexa`, bringing the branch up to date with `main`, and the
long-term relationship between this package and EAM.
