# Annotation QC — architecture (handover, 2026-12-10)

This document describes the code as it is at `feature/unified-annotation-qc` `b41a488`.
- Paths are relative to `src/python/ensembl/genes/annotation_qc/` unless they start with
  `tests/` or `docs/`.
- Anything not yet implemented is labelled **proposed**.
- Installing and running: [QUICKSTART.md](QUICKSTART.md).
- Every output file and column: [assessment_bundle.md](assessment_bundle.md).
- Which repository and branch is authoritative for what: [HANDOVER.md](HANDOVER.md).
- The same information in machine-readable form, with stable ids:
  [`catalogues/module_inventory.tsv`](catalogues/module_inventory.tsv).

## 1. Overview

```
                    annotation-qc assess  (cli.py → assessment/cli.py → assessment/runner.run)
 inputs                                                                          bundle (outdir/)
 ───────                                                                         ──────────────
 genome FASTA ─────────────┐                                                     manifest.json
 annotation GFF3/GTF ──────┤   ┌──────────── shared layer ─────────────┐         run_info.json
 [--seqname-map]           ├──►│ model.load_annotation → AnnotationModel│        metrics.tsv
 [--analysis-scope]        │   │ genome.scan (one FASTA pass, visitors) │        metric_definitions.json
 [--genetic-code-override] │   │ structure.py (exon/CDS/intron geometry)│        validation.json
                           │   └───────────────┬───────────────────────┘         distributions/ diagnostics/
                           │                   ▼                                  features/
                           │   intrinsic modules (one ModuleResult each)
                           │   assembly · composition · validity · cds_integrity · gaps
                           │                   │  (per scope: "all" + each --analysis-scope)
 [--reference GFF3/GTF] ───┼──► reference.run ─► subprocess: runners/pairwise_compare  ──►  comparisons/pairwise/
                           │        (comparator contract 1.0, unchanged; rows copied as cmp.*)
 [--evidence manifest.json]┴──► evidence/manifest.load → registration.register (before FASTA pass)
                                      │  reading.read  → readers/star_sj.py  (after metrics)  ──►  evidence/{sources,checks,
                                      │                  compatibility.place                          relations,observations,…}
                                      └► support/junctions.assess (on gaps + composition features) ─► evidence/junction_support/

                    annotation-qc report  (report/cli.py → report/render.write_report)
 bundle ──────────► report/render.load (reads bundle files only; computes nothing) ──► report.html (self-contained)

 implementation identity: assessment/components.py + identity.py (scheme 3)  ──► manifest.json "modules"/"evidence"
 registry:               benchmark/registry.py + benchmark/implementation_registry.json ──► verified / current_checkout / unverified
```

There are three rules. Tests enforce them, and the definition files record them.
1. **Modules compute; storage and presentation never do.** The report reads bundle files
   only.
2. **Assessment never modifies annotation.**
   - A modified annotation, such as a UTR-refined GTF from EAM, is a *new input* with its
     own SHA-256.
   - The one comparison-time transformation, the comparator's `--add-stop-codon`, is an
     audited comparison policy that is recorded per transcript.
3. **A missing input is not a zero.**
   - An absent optional input makes the dependent rows `not_available` with
     `reason = missing_input:<role>`.
   - A metric that does not apply is `not_applicable`.
   - A zero denominator is `undefined`.
   - A module that raises is `failed` and does not stop the other modules. The guard is
     `runner._guard`.

## 2. Shared annotation model and genome access

| file | what it provides | used by |
|---|---|---|
| `assessment/model.py` | `load_annotation(path, fmt, seqname_map)` → `AnnotationModel`: gene, transcript, exon and CDS frames, extra features (UTR, start/stop codon, selenocysteine), transcript attributes (tags, partial flags, `transl_except`), parse diagnostics; `standardized_view(model)` | composition, validity, cds_integrity, gaps (and, indirectly, junction support) |
| `parsers/annotation.py`, `parsers/annotation_normalise.py` | the comparator's GFF3/GTF parser and normalisation, reused by `model.py`. This is the "one parser" rule. | model, comparator |
| `assessment/structure.py` | exon, CDS and intron geometry helpers | composition, validity, cds_integrity, gaps |
| `assessment/genome.py` | `records(path)` (plain, gzip or BGZF FASTA), `composition()`, `scan(path, visitors, contig_break_min_n)`: **one streaming pass** over the FASTA. Each module registers a visitor callback, so no second read happens. | assembly, cds_integrity, gaps, evidence (sequence MD5 visitor) |
| `assessment/definitions.py` + `assessment/data/metric_spec.json`, `biotype_classes.json` | the single source of intrinsic metric definitions (`definition_version` `2026-12.2`, 73 entries); biotype → class mapping (`class_of`) | every intrinsic module, bundle, report |
| `assessment/contract.py` | `ModuleResult`, the seven statuses (`ok`, `not_available`, `not_applicable`, `undefined`, `insufficient_evidence`, `failed`, `not_implemented`), the column lists, `write_tsv`/`read_tsv`, binning | every component (it is in every identity closure) |
| `metrics/pairwise/stop_codons.py` | `parse_genetic_code_policy` (per-sequence genetic code, `--genetic-code-override SEQ=TABLE`) | cds_integrity, gaps, comparator |

Coordinates are zero-based half-open in memory and one-based inclusive in every output file.

## 3. Intrinsic assessment modules (FASTA + annotation)

Each module is a class or function that returns a `contract.ModuleResult` (metrics rows,
distributions, diagnostics, feature tables, summary). `runner._scope_results` calls them once
for scope `all` and once for each `--analysis-scope NAME=SEQ,SEQ`.

| module id | file | entry | catalogue groups | key outputs |
|---|---|---|---|---|
| `assembly` | `assessment/assembly.py` | `assess(stats, contig_break_min_n)` on the `genome.scan` stats | G01 | sequence counts, N50, gaps (N runs), GC |
| `composition` | `assessment/composition.py` | `assess(model)` | G02, G11 counts | gene, transcript and exon counts by biotype class; lengths; UTR presence |
| `validity` | `assessment/validity.py` | `assess(model, lengths, stop_convention, genetic_code_convention)` | G03 | structure issues (strand, child outside parent, overlaps), phase, out-of-bounds |
| `cds_integrity` | `assessment/cds_integrity.py` | `CdsIntegrity(model, policy, stop_convention, threshold)`; FASTA visitor `visit`; `finish()`, then `assess(cds_table)` | G04 | start/stop/internal stop, frame, complete ORFs; stop-codon convention detection; per-transcript `features/cds_integrity.cds` (protein length) |
| `gaps` | `assessment/gaps.py` | `Gaps(model, policy, short_gap_thresholds)`; visitor `visit`; `observations()`, then `assess(gap_table, model)`; `classify(model)` | G06, G13 | annotated introns and CDS discontinuities by class (transcript intron, CDS splice junction, unresolved CDS gap, suspected or documented sequence correction); splice motifs; `features/gaps.gaps` |

Metric ids, populations, numerators and denominators are in
`assessment/data/metric_spec.json`. They are copied into every bundle's
`metric_definitions.json` and listed with their status in
[`catalogues/metric_catalogue.tsv`](catalogues/metric_catalogue.tsv).

## 4. The comparator and its relationship to the assessment

**The comparator** compares one prediction with one reference. It is `runners/pairwise_compare.py`
(CLI `annotation-qc pairwise-compare`) with `metrics/pairwise/*`, `parsers/*` and
`reports/pairwise_*`.
- It implements **comparator contract 1.0, definition `2026-10.1`**: 66 metrics, defined in
  `benchmark/metric_dictionary.json`.
- It was validated against an independent oracle and regressed on 2,168 outputs. It predates
  the unified assessment and is used by the benchmark/dashboard.

**How `assess --reference` uses it** (`assessment/reference.py`):
- `reference.run` builds a command (`reference.command`) and runs the comparator **as a
  subprocess** (`python -m ensembl.genes.annotation_qc.runners.pairwise_compare`).
- It writes the comparator bundle unchanged to `comparisons/pairwise/`.
- It copies the comparator's `metrics.tsv` rows into the assessment's `metrics.tsv`. The
  metric ids get the prefix `cmp.`, and the side goes in `stratum`.
- Comparator options are passed through `--comparator-arg=…`, for example
  `--evaluation-mode=protein_coding` and `--add-stop-codon`.
- Without `--reference`, every `cmp.*` row is `not_available` with
  `missing_input:reference`.

The comparator is a **dependency** of the `reference` module. Neither its code nor its
definition is changed by the assessment. Its own identity uses scheme 2 (loaded files): the
registered build is `2efb9496…`, which shows as `verified` in the delivered reports.

**Known defect (deferred).** The subprocess inherits the working directory on `sys.path`, so
an `ensembl/` folder in the working directory can shadow the installed package.
- Mitigation: `PYTHONSAFEPATH=1`, or a neutral working directory.
- The fix changes the `reference` identity. It is backlog task `task.prod.comparator_import_path`.

## 5. Evidence: manifest, registration, reading, compatibility, support

Evidence is optional (`--evidence manifest.json`, repeatable). It is processed in four
stages that are kept separate on purpose. Each stage has its own output files and its own
implementation identity.

| stage | file | entry points | identity component | writes |
|---|---|---|---|---|
| 1. manifest | `assessment/evidence/manifest.py` + `assessment/data/evidence_manifest.schema.json` (`evidence_manifest/1.0`) + `assessment/data/evidence_spec.json` | `load(paths)` → `ManifestSet` (`DeclaredSource` per source; schema validation; inheritance; `derived_from` cycles). An invalid manifest stops the run before anything is computed. | `evidence_registration` (data files) | — |
| 2. registration | `assessment/evidence/registration.py` | `register(manifest_set, genome)` → `Registration`: file observation (bytes, SHA-256, emptiness), declared-checksum check, metadata classes, derived limitations, material groups, relation to the assessed annotation (`relations_table`), `evidence_set_id`. **Registration never sets usability from metadata alone.** | `evidence_registration` | `evidence/sources.tsv`, `checks.tsv`, `relations.tsv`, `evidence_set.json`, `evidence_definitions.json` |
| 3. reading + assembly compatibility | `assessment/evidence/reading.py` (`read(reg, assembly, labels)`; per-format dispatch `has_reader`), `assessment/evidence/readers/star_sj.py` (`parse`, `content_outcomes`, `profile`, `observation_table`; `READER_ID = "star_sj/1"`), `assessment/evidence/compatibility.py` (`place(...)`: sequence names, seqname map, bounds, optional per-sequence MD5 digests → levels `fasta_identity_verified` … `incompatible`) | each source is read **in isolation**. A failing reader marks that source `read_failed` and the run continues. | `ev_star_sj` (reader + compatibility + reading stage) | `evidence/observations/star_sj.tsv.gz`, `star_sj.invalid.tsv`, `sequence_compatibility.tsv.gz`, `source_profiles.tsv` |
| 4. support assessment | `assessment/evidence/support/junctions.py` + `assessment/data/junction_support.json` (definition `2026-12.j2`, policy `star_junction_support/1`) | `resolve_policy`, `annotated_features(gaps)`, `assess(reg, reading, relations, gaps, transcripts, …)` → `Result`; `write`; `not_performed(reason)` | `ev_junction_support` | `evidence/junction_support/{summary,sources,distributions,transcript_summary}.tsv`, `features.tsv.gz`, `transcripts.tsv.gz`, `observed_junctions.tsv.gz`, `policy.json` |

**Evidence results are not in `metrics.tsv`.**
- `metrics.tsv` is the same with or without evidence.
- STAR support lives in `evidence/junction_support/`. The headline is the `summary.tsv` row
  with `headline = true`: stratum `pooled_all`, population `transcript_intron`, at least 2
  unique reads.
- This was decided in M2.0b: "no evidence metric rows are written in this version".

**What `evidence_spec.json` declares and what is implemented.** It declares nine evidence
types and fifteen formats. Only `splice_junctions` / `star_sj` has a reader (`readers:
["star_sj/1"]`). Every other format is **registered only**:
- its file is hashed and checked;
- its source gets limitation `format_reader_not_implemented`;
- no content is read.
The cat manifest's BED12 and bigWig sources behave this way.

**Vocabularies that keep "missing", "unusable", "unassessable" and "unsupported" apart**
(`evidence_spec.json` → `vocabularies`):
- source `usability` and `processing_state`;
- record outcomes `accepted`, `rejected`, `unresolved`, `invariant`;
- feature `assessable` / `not_assessable`, with reasons;
- observation classes `qualifying`, `unique_below_threshold`, `multimapping_only`,
  `no_reads`, …;
- relation `yes` / `probable` / `no` / `unknown`, which gives independence `circular` /
  `independent` / `unknown`.

**Standalone check:** `python -m ensembl.genes.annotation_qc.assessment.evidence.cli check
--evidence M.json --genome G.fa --outdir D` runs stages 1–3 without an annotation. It is
deliberately not an `annotation-qc` subcommand: adding one would change the comparator's
scheme-2 identity, because `cli.py` is a loaded file.

## 6. Implementation identity and the registry

**Scheme 3, `annotation_qc_static_closure/3`** (`identity.component_identity`).
- Each component is declared in `assessment/components.py` → `COMPONENTS` as (entry files,
  data files).
- The identity is the SHA-256 of:
  - every file in the static import closure of the entry files;
  - the declared data files;
  - Python and dependency versions.
- Every metric row carries `implementation = <component>@<fingerprint[:16]>`.
  `manifest.json` → `modules.<name>.implementation` holds the full record, including
  `source_files` (moved to `implementation_files` for M1 modules).

**Registry** (`benchmark/registry.py`, data in `benchmark/implementation_registry.json`).
- `identify(manifest, registry)` returns one of:
  - `verified`: (scheme, fingerprint) is registered and the fingerprint recomputes from the
    file hashes;
  - `current_checkout`: scheme 2, files identical to this checkout;
  - `unverified`.
- `register_build(manifests, repo, commit, build_id, evidence)` writes an entry only after
  checking every file hash against `git show <commit>:<file>`.
- Registration is a deliberate step after regression. See
  [DEVELOPMENT_GUIDE.md](DEVELOPMENT_GUIDE.md) §11.

**Which files each component's identity covers** (computed with the pinned install, 2026-12-10).
**Any byte change to one of these files changes that component's fingerprint.** It then needs a
regression and re-registration, even when no value changes.

| file(s) | components whose identity changes |
|---|---|
| `assessment/contract.py` | **all**: assembly, composition, validity, cds_integrity, gaps, reference, bundle, evidence_registration, ev_star_sj, ev_junction_support, report |
| `assessment/data/metric_spec.json` | assembly, composition, validity, cds_integrity, gaps, reference, bundle |
| `assessment/definitions.py` | the five intrinsic modules, bundle, report |
| `assessment/model.py`, `structure.py`, `parsers/annotation.py`, `parsers/annotation_normalise.py`, `assessment/data/biotype_classes.json` | composition, validity, cds_integrity, gaps, bundle (the two parsers also `reference`) |
| `assessment/validity.py` | validity, cds_integrity, gaps, bundle |
| `assessment/genome.py` | assembly, cds_integrity, gaps, bundle |
| `metrics/pairwise/stop_codons.py` | cds_integrity, gaps, reference, bundle |
| `metrics/events.py` | cds_integrity, bundle |
| `metrics/pairwise/{classify,contract,matching,splice,summary,selection,evaluation_audit}.py`, `parsers/{regions,seqnames,sequence,tool_output}.py`, `reports/pairwise_*.py`, `runners/pairwise_compare.py`, `benchmark/contract_reader.py` | reference (and bundle for those in its closure). Most also change the comparator's scheme-2 identity. |
| `assessment/data/evidence_spec.json`, `evidence_manifest.schema.json` | bundle, evidence_registration, ev_star_sj |
| `assessment/evidence/{compatibility,reading}.py`, `readers/star_sj.py`, `readers/__init__.py` | ev_star_sj, bundle |
| `assessment/evidence/support/junctions.py`, `assessment/data/junction_support.json` | ev_junction_support, bundle |
| `assessment/runner.py`, `benchmark/registry.py` | bundle |
| `report/render.py`, `report/templates/*`, `assessment/components.py`, `identity.py` | report (`components.py` and `identity.py` also bundle) |
| `cli.py`, `assessment/cli.py`, `report/cli.py`, `assessment/evidence/cli.py`, tests, docs, `pyproject.toml` | **none of the scheme-3 identities**. `cli.py` is in the comparator's scheme-2 loaded-files identity. |

**Extension rule:** a new evidence module goes in **new files**. It gets a new entry in
`COMPONENTS`, and the bundle writer's identity changes only where `runner.py` must call it.
The comparator files are touched only together with a regression run. This is how the STAR
work was added without changing any M1 module identity.

## 7. Result bundles and schema versioning

- **Bundle schema `1.1`** (`runner.BUNDLE_SCHEMA_VERSION`).
  - It is additive over `1.0`, which is `contract.BUNDLE_SCHEMA_VERSION` and stays `"1.0"`
    on purpose: `contract.py` is in every identity.
  - Without `--evidence`, a 1.1 bundle has exactly the 1.0 files.
  - `manifest.json` lists every non-volatile output with its SHA-256.
  - `report.html` and `run_info.json` are volatile.
- **Every** row of `metrics.tsv` carries `definition_version` and `implementation`.
- **Versions are independent:**
  - intrinsic definitions `2026-12.2` (`metric_spec.json`);
  - comparator `2026-10.1`;
  - STAR support `2026-12.j2` (`junction_support.json`);
  - evidence spec `evidence_manifest/1.0`.
- **Changing a definition means a new version string.** Edits are never made in place
  without one. The release notes go in `assessment_bundle.md`.
- Bundle compatibility for readers: `report/render.load` reads 1.0 and 1.1 bundles. The
  historical bundles were checked with the wheel at handover.

## 8. Offline HTML report

`annotation-qc report --results BUNDLE --output report.html` runs `report/render.write_report`.
- `render.load(bundle)` reads the bundle files into one JSON document. Large tables are
  truncated with a notice: `DIAGNOSTIC_CAP`, `EXAMPLE_CAP`, `SEQUENCE_CAP`.
- `render.render` inlines that document with `templates/report.{html,css,js}`.
- The result is one self-contained file: no network, no CDN. Remote `src`/`href` are
  rejected by `tests/annotation_qc/test_assess_example.py`.
- Without evidence, the report says "No biological evidence supplied." and shows no junction
  tables. Unavailable evidence is never drawn as zero support.

**Extension point:** add a section by extending `load` (read the new files) and the
template's JS. The report's identity is separate (`components.report_identity()`), so report
changes never change analytical identities.

## 9. Benchmark and dashboard (existing, separate from `assess`)

`benchmark/` and `dashboard/` (`annotation-qc benchmark …`, `annotation-qc dashboard`) run
comparator experiments from a JSON config, import their bundles into SQLite, and serve the
mammal dashboard v1.0.1.
- They read comparator outputs only and compute no metric.
- The fungi/apicomplexa clade and backbone views are on
  `feature/annotation-qc-dashboard-fungi-apicomplexa` (4 commits not yet integrated; backlog
  `task.report.dashboard_fungi_integration`).

## 10. Relationship to EAM and the UTR QC tools

| tool | repository | relation to `annotation-qc assess` |
|---|---|---|
| `eam-cds-qc`, `eam-cds-validation` (gffread + DIAMOND), `eam-splice-site-consistency`, `eam-utr-qc` | `ensembl-annotation-metrics` (EAM), `experimental/utr_refinement` `63941af`, package `ensembl_annotation_metrics` | **Standalone.** They share no code with this package. Their logic is the reuse source for protein-hit classes (`metrics/cds_qc.py`), coverage flanks (`metrics/splice_site_consistency.py`) and UTR junction support (`metrics/utr_qc.py`). See `catalogues/module_inventory.tsv`. |
| `utr_qc` (`prepare_utr_data.py`, `evaluate_utrs.py`, `refined_gtf.export_refined`) | EAM `src/utr_qc` | **Assessment plus refinement.** It writes modified GTFs, so it stays outside the assessment. The project's UTR product directories (`utr_refined.gtf.gz`, `utr_evidence_supported.gtf.gz`, `manifest.json`) are its exports. A unified adapter would read its **exports read-only** (backlog `task.utr.frozen_export`, `task.utr.adapter`). |
| gene confidence | EAM `src/ensembl_annotation_gene_confidence` (own `pyproject.toml`; not installed) | standalone scripts; a future adapter input (`gene_confidence_tsv`) |
| dataset split | EAM `src/ensembl_dataset_split` | out of scope for QC |

The unified assessment never imports EAM, and EAM never imports this package. Integration is
always "the other tool writes a file, this package reads it as declared evidence".
