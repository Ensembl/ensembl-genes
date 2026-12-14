# Reference scripts (copied unchanged)

These two scripts are the procedure used to accept and register the STAR junction-support
work (M2.1c, 2026-12-09). They were copied **byte for byte** from the milestone folder,
outside Git, on 2026-12-10, so that new developers do not need that folder.

| file | SHA-256 | purpose |
|---|---|---|
| `register_m2_1c_builds.py` | `8c9976b4928b3f10c83be2ecbb8dbb0a82d5aca8941d54c790fcffc5ef1d4646` | registers the scheme-3 builds whose identity changed (bundle, `ev_junction_support`) after checking the unchanged ones are `verified` and reading the regression evidence |
| `compare_with_closure.py` | `bcc7bfbac74ee83b38610fd7b5bf2f16dbe83d3fd3c4ff13d207b3a27214895d` | byte-level comparison of new bundles with the M1 closure bundles (allowed difference: `bundle_schema_version` in `validation.json`; new files only under `evidence/`) |

These scripts are **not** part of the package and are **not** tested by the suite.
- They read regression files with fixed names produced in M2.1c (`regression/*.tsv`,
  `summaries/j1_vs_j2_headline.tsv`).
- To reuse them, copy them, adapt the component list and the evidence file names, and keep
  the order of checks.
- Usage lines are in each docstring. `register_m2_1c_builds.py` writes to the registry only
  with `--write`.

See [DEVELOPMENT_GUIDE.md](../DEVELOPMENT_GUIDE.md) §1, steps 10–11.
