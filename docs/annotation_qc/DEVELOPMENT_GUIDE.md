# Annotation QC — development guide (handover, 2026-12-10)

This guide explains how to add a new assessment capability without disturbing the validated
baseline. The worked example is the **STAR splice-junction support**, the one evidence type
implemented end to end (milestones M2.0b → M2.1c).

- Code layout and identity rules: [ARCHITECTURE.md](ARCHITECTURE.md).
- What each input is and where the data is: [INPUT_DATA.md](INPUT_DATA.md).
- Which task to pick: [DEVELOPMENT_ROADMAP.md](DEVELOPMENT_ROADMAP.md) and
  [`catalogues/development_backlog.json`](catalogues/development_backlog.json).

Paths are relative to `src/python/ensembl/genes/annotation_qc/` unless they start with
`tests/` or `docs/`.

## 0. Development install and tests

These commands come from [QUICKSTART.md](QUICKSTART.md) §1–2. They were run at the handover:
`527 passed, 6 skipped` with Python 3.13.13 and the pinned constraints, on macOS. Linux/HPC is
not yet validated; that is `task.prod.linux_hpc_validation`.

From the root of the checkout of `feature/unified-annotation-qc`:

```bash
python3.13 -m venv ~/venvs/annotation-qc-pinned && ~/venvs/annotation-qc-pinned/bin/python -m pip install -c src/python/ensembl/genes/annotation_qc/constraints-unified-m2.txt .
```

```bash
~/venvs/annotation-qc-pinned/bin/python -m pip install "pytest>=7,<9"
```

```bash
PYTHONSAFEPATH=1 ~/venvs/annotation-qc-pinned/bin/python -m pytest -p no:cacheprovider -q tests/annotation_qc
```

- Expected: `527 passed, 6 skipped` (526 before the catalogue check was added).
- The 6 skips need the private mammal configurations (`ANNOTATION_QC_MAMMAL_CONFIGS`).
- `PYTHONSAFEPATH=1` stops the comparator subprocess from importing an `ensembl/` folder in
  the working directory (`task.prod.comparator_import_path`).

**While developing**, run the tests against the source tree with a dependencies-only
environment, as QUICKSTART §2 describes:
`PYTHONPATH=$PWD/src/python python -m pytest -p no:cacheprovider -q tests/annotation_qc`.

The installed (non-editable) package is what gives registered identities. Re-install it before
any regression or registration run.

**Catalogue check** (standard library only):

```bash
python3 docs/annotation_qc/catalogues/validate_catalogues.py
```

## 1. The eleven steps, with STAR as the example

Each step lists what was done for STAR, where it lives, and whether a new evidence type can
reuse it as is (**reuse**), must copy the pattern (**pattern**), or needs new code (**new**).

### Step 1. Evidence type and manifest definition — reuse (data entry only)

- **STAR.** `assessment/data/evidence_spec.json` declares the type `splice_junctions` and the
  format `star_sj` (`kind: file`, `coordinate_convention: one_based_inclusive_intron`,
  `reader: star_sj/1`, `reader_component: ev_star_sj`).
- **The manifest schema** is `assessment/data/evidence_manifest.schema.json`
  (`evidence_manifest/1.0`). It is generic: `id`, `type`, `format`, `path`, assembly, metadata,
  relations, detection limits.
- **Example manifest:** `examples/assess_mini/inputs/evidence.json`.
- **A new type** whose format is already declared (for example `bed12`, `bigwig`,
  `miniprot_gff3`, `diamond_tsv`, `busco_dir`) needs no schema change. Add a `reader` entry
  only when the reader exists.
- **A truly new type,** such as repeat tracks (`dec.repeat_input_type`), changes
  `evidence_spec.json`. That changes the `bundle`, `evidence_registration` and `ev_star_sj`
  identities, so every bundle with evidence must be regressed and re-registered.
  - Batch such spec changes.

### Step 2. Registration — reuse unchanged

- **Code:** `assessment/evidence/registration.py`, function `register(manifest_set, genome)`.
- **What it does for every source, whatever its format:**
  - hashes the file;
  - checks declared checksums;
  - classifies the metadata;
  - derives limitations;
  - records the relation to the assessed annotation, which gives independence `circular` /
    `independent` / `unknown`.
- **Outputs:** `evidence/sources.tsv`, `checks.tsv`, `relations.tsv`, `evidence_set.json`.
- **Formats without a reader** are registered with limitation `format_reader_not_implemented`.
  This is already true for BED12, bigWig and the others.
- **Do not change registration for a new type.**
- **Tests:** `tests/annotation_qc/test_evidence_registration.py` (27 tests).

### Step 3. Reader — pattern

- **STAR:** `assessment/evidence/readers/star_sj.py` (`READER_ID = "star_sj/1"`). It provides:
  - `parse(path) -> Parsed`, with every invalid line kept with its reasons;
  - `content_outcomes(obs)`: duplicates and motif/strand consistency;
  - `profile(parsed, counts)`: per-source description;
  - `observation_table(obs)`;
  - `ReadError` for unreadable files.
- **Rules the reader follows:**
  - It applies **no** threshold.
  - It never sums duplicates.
  - It keeps undefined strand undefined.
  - It computes a canonical content digest, which is independent of compression and line
    order.
  - Coordinates are converted once, to zero-based half-open in memory.
- **Wiring:** dispatch is in `assessment/evidence/reading.py`. `_read_one(src, module,
  assembly, label)` calls the module functions above, so a new reader exposes the same
  functions. The format → component mapping is `components.READER_COMPONENTS`.
- **Where a new reader goes:** `assessment/evidence/readers/<format>.py`. Add a component
  `ev_<format>` in `components.COMPONENTS`, with reader + `compatibility.py` + `reading.py` as
  entries, as `ev_star_sj` has. **Proposed** examples: `readers/miniprot.py`,
  `readers/transcript_models.py`.

### Step 4. Content and assembly-compatibility validation — reuse

- **Code:** `assessment/evidence/compatibility.py` → `place(...)`.
- **What it checks:** every observation's sequence name (directly or via the source's seqname
  map), its bounds, and optional per-sequence MD5 digests.
- **Verdicts per source:** `fasta_identity_verified` … `incompatible`. Records on unknown
  sequences become `unresolved`; out-of-bounds records become `rejected`.
- **Detection limits** declared in the manifest (for STAR: `alignIntronMin/Max`, overhang
  filters) are compared with the observations by `reading._detection_limits`.
- **A new reader** only has to provide `seqname`, `start0` and `end` columns.
- **Interval-only formats** (BigBed, bigWig) carry chromosome sizes. A size check should be
  added to `place` as a **new optional** argument; that changes `ev_star_sj`'s identity.
  - Alternatively, a separate compatibility helper in the new reader leaves `ev_star_sj`
    untouched. This is the recommended route.

### Step 5. Metric definitions — pattern

- **STAR:** `assessment/data/junction_support.json`, definition `2026-12.j2`, policy
  `star_junction_support/1`. It defines:
  - the populations (`transcript_intron`, `cds_splice_junction`, `unresolved_cds_gap`,
    `other_cds_discontinuity`);
  - the read thresholds (headline 2 unique reads; levels 1/2/5);
  - the overhang sensitivity (12 bp);
  - the strata (`pooled_all`, `pooled_independent`, `pooled_all_excluding_flagged`, per
    source);
  - what is "assessable".
- **Policy overrides** come from the CLI (`--junction-min-unique-reads` …, see
  `assessment/cli.py`). They are recorded in `evidence/junction_support/policy.json` with a
  SHA-256.
- **A new support type** gets its own definition file and version, plus a row per output
  field in [`catalogues/metric_catalogue.tsv`](catalogues/metric_catalogue.tsv): kind
  `evidence_support`, status `proposed` until implemented.
- **Never redefine an existing id.** A change is a new definition version.
- **Decisions to take first:** see the task's `scientific_questions` in the backlog.

### Step 6. Assessment — new code, reusing the annotation tables

- **STAR:** `assessment/evidence/support/junctions.py`.
  - `annotated_features(gaps)` takes the annotated introns and CDS gaps from the **gaps
    module's feature table**, so there is no second classification of introns.
  - `assess(reg, reading, relations, gaps, transcripts, …)` scores each source on its own,
    then pools by stratum. It keeps four things separate: **not assessable**, **assessable
    and supported**, **assessable without qualifying support**, and **source unusable**.
- **Wiring:** `runner.py` calls `junctions.assess` after reading. Every failure path returns
  `junctions.not_performed(reason)`, and evidence never stops the assessment.
- **Where a new module goes:** `assessment/evidence/support/<name>.py` plus a component
  `ev_<name>`. Reuse the gaps/composition/cds_integrity feature tables rather than
  re-deriving structure.

### Step 7. Result schemas and output — pattern

- **STAR** writes only under `evidence/junction_support/` (see
  [assessment_bundle.md](assessment_bundle.md)):
  - `summary.tsv`, with the headline row `headline = true`;
  - `sources.tsv`, `distributions.tsv`, `transcript_summary.tsv`;
  - `features.tsv.gz`, `transcripts.tsv.gz`, `observed_junctions.tsv.gz`;
  - `policy.json`.
- **Nothing is added to `metrics.tsv`.** That table is identical with or without evidence.
- **Every output** is listed in `manifest.json` with its SHA-256.
- **A new module** writes under `evidence/<name>/` and documents every column in
  `assessment_bundle.md`.
- **Shared interface:** a common machine-readable summary across support modules is not
  defined yet (`dec.evidence_summary_schema`, `task.evidence.summary_interface`). Settle it
  before a second support module writes its summary, so the report and the evidence profiles
  can read all modules the same way.

### Step 8. Reporting — pattern

- **Code:** `report/render.py` → `load` reads the evidence files. The template JS
  (`report/templates/report.js`) draws the junction-support section.
- **Wording rules,** tested in `tests/annotation_qc/test_assessment_report.py`:
  - unavailable evidence is never drawn as zero;
  - "no detected support" is never called an error;
  - pooled and independent strata are labelled.
- **Report changes** change only the `report` identity.

### Step 9. Expected-value tests — pattern

- **STAR:**
  - `tests/annotation_qc/test_star_sj_reader.py` (23 tests): every invalid-line reason,
    duplicates, compression, digest;
  - `tests/annotation_qc/test_junction_support.py` (20 tests): hand-computed counts per
    population and stratum, thresholds, assessability;
  - `examples/assess_mini/expected/` holds the expected values of the runnable example, checked
    by `tests/annotation_qc/test_assess_example.py`.
- **Synthetic fixtures** are built in `tests/annotation_qc/synthetic_d0.py` and `conftest.py`.
- **Design examples** for miniprot, multi-STAR and long-read UTR cases are kept with the
  internal handover (see [INPUT_DATA.md](INPUT_DATA.md), `ds.design_examples`). Copy small
  synthetic files into `tests/` rather than referring to them.

### Step 10. Real-data regression and reproducibility — reuse the procedure

The STAR work was accepted only after these regression checks:

1. **Closure regression.** Every non-evidence output is byte-identical to the M1 closure
   bundles of the same inputs. The script is [`reference_scripts/compare_with_closure.py`](reference_scripts/compare_with_closure.py).
2. **Previous-milestone regression.** Every output outside the changed directory is identical
   to the previous milestone's bundle.
3. **Repeat run** of one dataset: byte-identical.
4. **Cross-annotation check.** Assembly-level evidence files are identical whatever the
   annotation.
5. **Definition-change check.** j1 vs j2: the headline equals the j1 assessing-source count
   in every row.

Real-data datasets: two Tier 1 assemblies of `ds.class.short_read_regression`, each with 4
STAR sources. One of them declares detection limits. The internal data inventory names them.

**Tier 1 is for regression, not for tuning thresholds.** Check the data-use rules before policy
work (`dec.heldout_policy`). Policy development uses:
- Tier 0 fixtures;
- assemblies of `ds.class.cross_clade_panel` that are cleared for policy work.

### Step 11. Implementation registration — reuse the script

A new or changed component is registered **after** the regression passes, from a commit.
The script is [`reference_scripts/register_m2_1c_builds.py`](reference_scripts/register_m2_1c_builds.py)
(the M2.1c version, copied unchanged; [README](reference_scripts/README.md)). In order, it:

1. checks that the unchanged components are still `verified` and stops otherwise;
2. reads the regression evidence files;
3. checks that every bundle records the fingerprint being registered;
4. calls `benchmark/registry.py` → `entry_from_identity` / `register_build`, which compare
   every file hash with `git show <commit>:<file>`;
5. prints the entries, and appends them to `benchmark/implementation_registry.json` with
   `--write`.

For a new component, copy the script, change the component list and the evidence file
names, and commit the registry change separately.

## 2. Checklist for a new evidence module

- [ ] Backlog task and decisions read; scientific questions answered in the PR description.
- [ ] Format declared in `evidence_spec.json`, or already declared.
- [ ] Reader in `assessment/evidence/readers/`, plus a new component.
- [ ] Support module in `assessment/evidence/support/`, plus a new component and definition file.
- [ ] Outputs under `evidence/<name>/` only; `metrics.tsv` unchanged.
- [ ] `assessment_bundle.md` and `catalogues/metric_catalogue.tsv` updated; catalogue check passes.
- [ ] Expected-value tests on synthetic data; full suite passes.
- [ ] Regression: all existing bundles identical outside `evidence/<name>/`.
- [ ] Registration after merge, from the merge commit.

## 3. What not to do

- Do not modify the annotation inside `assess`. Refinement tools (EAM `utr_qc`) stay outside.
- Do not change comparator code or definitions without a regression and re-registration.
- Do not pool sources or species into a single score. In particular, build no universal
  confidence score.
- Do not tune thresholds on assemblies assigned to validation or test without agreement.
- Do not commit genomic data. Fixtures are synthetic or small excerpts.
