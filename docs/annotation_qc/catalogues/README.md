# Developer catalogues

These are machine-readable inventories linked by stable ids. They describe:
- `feature/unified-annotation-qc` (code at `b41a488`);
- EAM `experimental/utr_refinement` `63941af`.

The files are tab-separated and UTF-8, with one header line.

| file | id column (prefix) | one row per |
|---|---|---|
| `module_inventory.tsv` | `module_id`: `mod.*` implemented in this package; `ext.*` external, standalone or upstream; `plan.*` proposed | module, tool or planned component |
| `metric_catalogue.tsv` | `metric_id` | metric or output field. `status` is `implemented`, `legacy_dashboard_only`, `proposed` or `superseded` |
| `input_requirements.tsv` | `input_id` (`in.*`) | logical input type |
| `dataset_inventory.tsv` | `dataset_id`: `ds.synthetic_*` and `ds.design_examples` (fixtures); `ds.class.*` (generic dataset classes), with `tier` 0–3 | public fixture or dataset class |
| `development_backlog.json` | `tasks[].id` (`task.*`), `decisions[].id` (`dec.*`), `missing_inputs[].id` (`MI01`–`MI23`); `recommended_first_tasks` | task, open decision, missing input |

**Sources of truth.**
- **The backlog is authoritative** for tasks, decisions and missing inputs. Sections 4–7 of
  `DEVELOPMENT_ROADMAP.md` are generated from it by `render_roadmap.py`.
- **`metric_catalogue.tsv` copies definitions; it does not define them.** The definitions live
  in:
  - intrinsic metrics: `assessment/data/metric_spec.json` (`2026-12.2`);
  - comparator: `metrics/pairwise/contract.py` → `METRICS`, as written into every
    `comparison_manifest.json` (`2026-10.1`), with labels from `benchmark/metric_dictionary.json`;
  - STAR support: `assessment/data/junction_support.json` (`2026-12.j2`).
- **STAR support rows** (`jsup.*`) describe the columns of the `evidence/junction_support/`
  tables. They are not in `metrics.tsv`.
- **Proposed rows** are copied unchanged from the M1 unified catalogue of 2026-12-07.
- **The four `legacy_dashboard_only` comparator ids** exist only in the dashboard's import of
  pre-contract results.

**Paths.**
- Repository paths are relative to the repository root.
- `EAM:` paths are relative to an `ensembl-annotation-metrics` checkout.
- `PROPOSED:` paths do not exist yet.
- Data paths are placeholders such as `<catalog folder>/stringtie3.gtf`, or use the variables
  of [DATA_ACCESS.md](../DATA_ACCESS.md).

**Project data are not here.** These are kept in an internal data inventory for authorised
project developers ([INPUT_DATA.md §3](../INPUT_DATA.md#3-project-data-authorised-developers)):
- named datasets and the development panel;
- release inventories, storage locations and checksums;
- data-use (train/validation/test) assignments;
- staging lists;
- the dataset behind each `ds.class.*` for each task.

That inventory is keyed by the ids used here. Tasks, modules and inputs keep the same ids on
both sides.

**Check after every edit:**

```bash
python3 docs/annotation_qc/catalogues/validate_catalogues.py --eam-root PATH_TO_EAM_CHECKOUT
```

The check covers:
- column counts and unique ids;
- every cross-reference: tasks, decisions, missing inputs, modules, inputs, datasets, metrics,
  recommended first tasks, and ids in backticks in `docs/annotation_qc/*.md` and `AGENTS.md`;
- dependency cycles;
- that cited implemented paths and fixture locations exist, and `PROPOSED:` paths do not;
- that no proposed metric or module is marked implemented;
- that the generated part of `DEVELOPMENT_ROADMAP.md` matches the backlog;
- relative links in the docs;
- public safety: no internal storage paths, personal paths, assembly accessions, internal
  data-root names or file checksums in these docs and catalogues.

`tests/annotation_qc/test_handover_catalogues.py` runs the same check without `--eam-root`.

**Editing.**
- Edit the TSV and JSON files directly.
- After changing `development_backlog.json`, run
  `python3 docs/annotation_qc/catalogues/render_roadmap.py`.
- The files were first generated on 2026-12-10 from the code, the delivered report bundles and
  read-only listings of project storage.
