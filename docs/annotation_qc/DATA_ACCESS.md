# Annotation QC — data roots, fixtures and reproduction

This document covers:
- how documents and scripts refer to data;
- what belongs in Git;
- how to reproduce a result on another machine.

The repository contains **no project data**.
- **Without project data,** everything needed for development and testing is in Git: the
  synthetic fixtures, the runnable example and the tests.
- **Project data** (named datasets, release contents, storage locations, data-use assignments,
  staging list) are documented in an **internal data inventory**. Authorised project developers
  get it, with access and staging instructions, from the project leads
  (`task.data.release2_access`).

## 1. Data-root variables

Documents, examples and the internal inventory write data paths through these variables. **The
package reads none of them.** Set them in your shell, or substitute them by hand.

| variable | meaning |
|---|---|
| `QC_DEV_DATA_ROOT` | development inputs: genomes, references, predictions |
| `QC_RELEASE_ROOT` | a project annotation release (read-only) |
| `QC_SHARED_DATA_ROOT` | shared project storage outside a release (shared evidence, dashboard data) |
| `QC_EVIDENCE_ROOT` | evidence files (STAR junctions, coverage, transcript models) |
| `QC_HANDOVER_ROOT` | historical results and the delivered report collection |
| `QC_SHARED_DEV_DEST` | the agreed destination for staged development data (`dec.shared_dev_location`) |

**Evidence manifests** resolve relative paths against the manifest's own folder and expand `~`.
They do **not** expand environment variables (`assessment/evidence/manifest.py`
`resolve_path`). Portable manifests therefore use paths relative to the manifest folder
(`task.prod.portable_manifests`).

## 2. What goes in Git

**Commit:**
- code, tests and documentation;
- synthetic fixtures (`examples/assess_mini`, `examples/handover_mini`, the test builders);
- small excerpts (kilobases) cut from public data, with their origin recorded in the test;
- portable, illustrative evidence manifests without internal paths.

**Never commit:**
- genomes, annotations, alignments or evidence files;
- release files, release inventories or dataset-split assignments;
- internal storage paths, personal paths, or file checksums of project data;
- generated bundles, reports and databases;
- `.DS_Store`, `.claude/`.

`validate_catalogues.py` fails if the public documentation contains internal storage paths,
personal paths, assembly accessions, data-root names of the internal inventory, or file
checksums.

## 3. Data-use rules

- **Respect the release's data-use assignments.** A project release can assign assemblies to
  training, validation and test sets. Keep those assignments.
- **No tuning on held-back assemblies.** Do not tune QC policies on validation or test
  assemblies without agreement (`dec.heldout_policy`).
- **Release data stay where they are.** Do not copy release data outside the project's
  storage, redistribute them or modify them.
- **No new evidence without approval.** Do not generate new evidence (alignments, protein
  searches) without approval. When evidence is generated, record the generator, version,
  parameters and detection limits in the manifest.
- **Do not delete local copies of inputs just because the same accession exists elsewhere.**
  Files of one accession can differ (headers, versions), and delivered bundles record the
  SHA-256 of the exact files they read.

## 4. Reproducing a delivered result elsewhere

1. **Stage the inputs.** Authorised developers use the internal staging list, then check
   each SHA-256 (`task.data.shared_dev_staging`).
2. **Make the evidence manifests portable.** Rewrite them with paths relative to the manifest
   folder, or with the new absolute paths.
3. **Set the data roots and re-run** the recorded commands, with the pinned install (Python
   3.13.13 + `constraints-unified-m2.txt`). Registered identities report `verified` only in
   that environment.
4. **Compare checksums.** Compare the new bundles' `manifest.json` output checksums with the
   delivered ones. Only volatile files (`report.html`, `run_info.json`) may differ.

**To check an installation without project data,** run the synthetic example and the test
suite ([QUICKSTART.md](QUICKSTART.md)).
