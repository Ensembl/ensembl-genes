# AGENTS.md — annotation QC

**Scope.** This file covers annotation QC only:
- `src/python/ensembl/genes/annotation_qc/`;
- `tests/annotation_qc/`;
- `docs/annotation_qc/`.

Other parts of `ensembl-genes` follow their own conventions.

This file holds rules, not a tutorial. The details are in the documents it links. Do not copy
them here.

## Where things are

| need | authoritative location |
|---|---|
| install, test, first run | [docs/annotation_qc/QUICKSTART.md](docs/annotation_qc/QUICKSTART.md) |
| code layout, extension points, identity map | [docs/annotation_qc/ARCHITECTURE.md](docs/annotation_qc/ARCHITECTURE.md) |
| output files and columns (the output contract) | [docs/annotation_qc/assessment_bundle.md](docs/annotation_qc/assessment_bundle.md) |
| how to add an assessment component (STAR worked example) | [docs/annotation_qc/DEVELOPMENT_GUIDE.md](docs/annotation_qc/DEVELOPMENT_GUIDE.md) |
| tasks, decisions, missing inputs | [docs/annotation_qc/catalogues/development_backlog.json](docs/annotation_qc/catalogues/development_backlog.json) (authoritative), rendered in [DEVELOPMENT_ROADMAP.md](docs/annotation_qc/DEVELOPMENT_ROADMAP.md) |
| inputs and dataset classes | [docs/annotation_qc/INPUT_DATA.md](docs/annotation_qc/INPUT_DATA.md), `catalogues/input_requirements.tsv`, `catalogues/dataset_inventory.tsv` |
| metric definitions | `assessment/data/metric_spec.json` (intrinsic), `metrics/pairwise/contract.py` `METRICS` (comparator), `assessment/data/junction_support.json` (STAR support); indexed in `catalogues/metric_catalogue.tsv` |
| evidence types and formats | `assessment/data/evidence_spec.json` |
| component identities | `assessment/components.py`, `identity.py`, `benchmark/implementation_registry.json` |
| repository status and history | [docs/annotation_qc/HANDOVER.md](docs/annotation_qc/HANDOVER.md) |

Paths without a prefix are relative to `src/python/ensembl/genes/annotation_qc/`.

## Commands

Install non-editable in a fresh environment outside the checkout (pinned versions), then add
pytest:

```bash
python3.13 -m venv ~/venvs/annotation-qc-pinned && ~/venvs/annotation-qc-pinned/bin/python -m pip install -c src/python/ensembl/genes/annotation_qc/constraints-unified-m2.txt .
```

```bash
~/venvs/annotation-qc-pinned/bin/python -m pip install "pytest>=7,<9"
```

Run the tests from the repository root:

```bash
PYTHONSAFEPATH=1 ~/venvs/annotation-qc-pinned/bin/python -m pytest -p no:cacheprovider -q tests/annotation_qc
```

Check the catalogues, after any catalogue or documentation edit:

```bash
python3 docs/annotation_qc/catalogues/validate_catalogues.py
```

Re-render the roadmap, after any backlog edit:

```bash
python3 docs/annotation_qc/catalogues/render_roadmap.py
```

**Expected results:**
- tests: `527 passed, 6 skipped`; the skips need private configurations;
- catalogue check: `OK`.

**Avoid two pitfalls:**
- Always set `PYTHONSAFEPATH=1` (or use a neutral working directory). Otherwise the comparator
  subprocess can import the wrong `ensembl/` package.
- Re-install the package before a regression or registration run. Identities are computed from
  the installed files.

## Rules

**Implementation identities are per component.**
- Each component in `assessment/components.py` has a fingerprint of the files it loads.
- Changing any of those files changes that component's identity, and its registry status
  becomes `current_checkout`.
- Before editing, find the files a component loads (the identity map in
  [ARCHITECTURE.md](docs/annotation_qc/ARCHITECTURE.md)). Prefer adding new files and
  components over editing registered ones.
- Register changed builds only after regression, from a commit (DEVELOPMENT_GUIDE step 11).
  Never edit existing registry entries.

**Preserve validated metrics.**
- Do not change the meaning, population, unit, numerator or denominator of an existing metric.
- Do not rename output columns or files of an existing metric.
- A new behaviour gets a new metric id or a new definition version. It never silently
  redefines an old one.
- Existing bundles must stay byte-identical outside the directory a change adds. Prove it
  with the regression procedure (DEVELOPMENT_GUIDE step 10).

**Version scientific definitions and schemas.**
- Definition versions are recorded in the spec files and in every bundle:
  - intrinsic `2026-12.2`;
  - comparator `2026-10.1`;
  - STAR support `2026-12.j2`;
  - bundle schema `1.1`.
- Any change to what a metric means needs a new definition version.
- Any change to bundle structure needs a schema version, documented in
  `assessment_bundle.md`.

**Handle missing data explicitly.**
- Report `not_available`, `not_assessable` or `assessable_qualified`, with a reason.
- Never emit zero, a default or a silent omission.
- Unknown independence is not circularity, and undeclared detection limits are a qualifier.
  Follow the vocabularies in `evidence_spec.json` and `junction_support.json`.

**Keep generation, assessment and refinement apart.**
- `annotation-qc assess` only reads files. Aligners, miniprot, DIAMOND, BUSCO and transcript
  assembly are evidence generation; their outputs enter through an evidence manifest.
- Tools that modify annotations, such as EAM `utr_qc` refinement, stay outside the
  assessment. The assessment may read their exports read-only.
- Build no pooled or universal confidence score across sources or species.

**Restrict large computations and data publication.**
- Ask before running anything across many assemblies, aligning reads or running protein
  searches. Do not download large datasets without approval.
- Do not commit genomes, annotations, alignments, evidence files, generated bundles, reports,
  databases, `.DS_Store` or `.claude/`. Fixtures are synthetic or kilobase excerpts of public
  data.
- Never put project-specific data records in this repository:
  - internal storage paths, personal paths, assembly inventories, dataset selections,
    data-use (train/validation/test) assignments, or checksums of project files;
  - these belong to the internal data inventory
    ([INPUT_DATA.md §3](docs/annotation_qc/INPUT_DATA.md#3-project-data-authorised-developers)).
  - `validate_catalogues.py` enforces part of this.
- Do not tune thresholds or policies on assemblies assigned to validation or test without
  agreement (`dec.heldout_policy`).
- Do not push, merge, rebase or delete branches or tags unless asked.

## Completing a backlog task

1. Work from the task's entry in `development_backlog.json`:
   - its inputs, decisions, proposed locations, tests, acceptance criteria and exclusions;
   - any decision listed as blocking. Do not take that decision yourself.
2. Implement under the `PROPOSED:` locations, or record why they changed.
3. In the same change, update the catalogues:
   - `development_backlog.json`: set `status` to `done`, and correct the `proposed_locations`
     and `code_references` (drop the `PROPOSED:` prefix for paths that now exist);
   - `module_inventory.tsv`: turn the `plan.*` row into a `mod.*` row, or add one, with its
     paths, tests and identity component;
   - `metric_catalogue.tsv`: set the new metrics to `implemented`, with module and output
     location;
   - `input_requirements.tsv`, if an input type changed.
4. Run `render_roadmap.py`, `validate_catalogues.py` and the full test suite.
5. Add new tasks, decisions or missing inputs that the work uncovered to the backlog, with
   new stable ids. Never reuse or renumber existing ids.
