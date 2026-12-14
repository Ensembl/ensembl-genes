# Annotation QC — development roadmap

The backlog is a list of small tasks that can be assigned independently.
- **The authoritative version** is
  [`catalogues/development_backlog.json`](catalogues/development_backlog.json). It has every
  field and stable id.
- **Sections 4–7 are generated** from that file by `catalogues/render_roadmap.py`.
- **The catalogue check fails** when they disagree.
- **To change a task, decision or missing input,** edit the JSON, then run:

```bash
python3 docs/annotation_qc/catalogues/render_roadmap.py
```

**Related documents:**
- how to implement a task: [DEVELOPMENT_GUIDE.md](DEVELOPMENT_GUIDE.md);
- inputs and dataset classes: [INPUT_DATA.md](INPUT_DATA.md);
- data roots and reproduction: [DATA_ACCESS.md](DATA_ACCESS.md).

**Development data.** Tasks name public fixtures (`ds.synthetic_*`) or generic dataset
classes (`ds.class.*`). Authorised project developers find the concrete datasets for each task
in the internal data inventory ([INPUT_DATA.md §3](INPUT_DATA.md#3-project-data-authorised-developers)).

**Baseline that must not change:**
- `feature/unified-annotation-qc` code at `b41a488`;
- tests: 527 passed / 6 skipped, including the catalogue check;
- intrinsic definitions `2026-12.2`, comparator `2026-10.1`, STAR support `2026-12.j2`;
- bundle schema `1.1`.

**Proposal and implementation are kept apart.** Every path in this roadmap that does not
exist yet is written `PROPOSED:`. The catalogue check fails if a proposed path appears in the
repository before its task updates the catalogues.

**When you finish a task,** follow [AGENTS.md](../../AGENTS.md) §"Completing a backlog task":
1. Set `status` to `done` in the JSON.
2. Update the module and metric catalogues.
3. Re-render this file.

## 1. Workstreams and first tasks

The ten recommended first tasks are listed, in order, in §4.

| workstream | first task(s) that can start now | then |
|---|---|---|
| data and access | `task.data.release2_access` (project developers), `task.prod.portable_manifests` | `task.data.shared_dev_staging` (needs `dec.shared_dev_location`), `task.tx.shared_short_read_manifests` |
| production | `task.prod.linux_hpc_validation`, `task.prod.comparator_import_path`, `task.prod.identity_verification`, `task.prod.batch_runner` | `task.prod.main_integration`, `task.prod.six_mammal_regression`, `task.prod.tier2_regression`, `task.prod.packaging_release`, `task.prod.tier3_scalability` |
| shared interface | `task.evidence.summary_interface` (decide `dec.evidence_summary_schema` first) | every support module's summary and the combined profiles |
| transcriptomic | `task.tx.longread_reader` | `task.tx.longread_support` (structural assessment), `task.tx.bigwig_coverage`, `task.tx.assembled_transcripts`, `task.tx.junction_bed_reader` |
| protein | `task.protein.miniprot_design` (inventory and metric design; generation only if no outputs can be located), `task.protein.busco_omark` | `task.protein.miniprot_reader` → `task.protein.miniprot_support`; `task.protein.diamond` |
| UTR | `task.utr.frozen_export` (EAM side) | `task.utr.adapter` |
| repeats | `task.repeat.inventory` (inputs and metric design) | `task.repeat.reader` → `task.repeat.overlap` → `task.repeat.prediction_differences` |
| intrinsic | `task.intrinsic.coding_boundary` (decide `dec.coding_boundary_definition`) | `task.intrinsic.cds_utr_overlap`, `task.ncrna.evidence` |
| reporting | `task.report.multi_annotation` (from existing bundles), `task.report.comparator_diagnostics` | `task.report.multi_species`, `task.report.evidence_profiles`, `task.report.dashboard_fungi_integration` |

**Parallel work.**
- The readers touch separate new files and can run in parallel:
  - `task.protein.miniprot_reader`;
  - `task.tx.longread_reader`;
  - `task.repeat.reader`;
  - `task.protein.busco_omark`.
- Each new reader also needs a new entry in `assessment/components.py`, so expect small merge
  conflicts there.

**Shared interface first.**
- Tasks marked *shared interface* in §7 write outputs that other tasks or the report read.
- Their output schema follows `dec.evidence_summary_schema`. Settle that decision before two
  support modules are implemented.

**Coordinate.** `task.prod.main_integration` touches every file. Schedule it when no large
branch is open.

```
task.data.release2_access ──┐
task.prod.linux_hpc_validation ─┼─► task.prod.tier2_regression ─► task.report.multi_species
task.prod.batch_runner ─────┘                                 └► task.prod.tier3_scalability
task.evidence.summary_interface ─► miniprot_support · diamond · busco_omark · longread_support · bigwig_coverage · utr.adapter · repeat.overlap
task.protein.miniprot_design ─► miniprot_reader ─► miniprot_support ─┐
task.tx.longread_reader ─► longread_support ─► assembled_transcripts │─► task.report.evidence_profiles
task.repeat.inventory ─► repeat.reader ─► repeat.overlap ─► repeat.prediction_differences (+ report.comparator_diagnostics)
task.utr.frozen_export (EAM) ─► task.utr.adapter
task.intrinsic.coding_boundary ─► task.intrinsic.cds_utr_overlap
```

## 2. Data type → task map

This table says what a project annotation release typically provides for each topic, and what
it does **not** provide. **Genome and coding annotations are not evidence.**

| topic | usable release data | usually not available | task(s) |
|---|---|---|---|
| composition (counts, lengths, biotypes) | coding GTFs (protein-coding only); non-coding GTFs | complete gene sets in one file (coding and non-coding are separate) | existing modules; `task.prod.tier2_regression` |
| CDS integrity and splice motifs | genome + coding GTF | — | existing modules; `task.prod.tier2_regression` |
| stop-codon normalisation | coding GTFs from several providers (convention varies) | — | `task.intrinsic.coding_boundary` |
| CDS/UTR overlap | coding GTF UTRs; UTR-refined GTFs | — | `task.intrinsic.cds_utr_overlap` |
| UTR integration | UTR product directories (manifest checksums equal the coding GTF) | per-transcript decision tables; SQLite DBs (MI18) | `task.utr.frozen_export`, `task.utr.adapter` |
| ncRNA | non-coding GTFs (mixed sources; miRMachine records) | raw Rfam/cmsearch outputs | `task.ncrna.evidence` |
| repeats | BigBed/BigWig per source | uniform sources across assemblies | `task.repeat.inventory` … `task.repeat.prediction_differences` |
| miniprot | none | protein alignments (MI20) | `task.protein.miniprot_design`, `task.protein.miniprot_reader`, `task.protein.miniprot_support` |
| DIAMOND | proteins derivable from genome + coding GTF | hits; DB decision (MI09) | `task.protein.diamond` |
| BUSCO / OMArk | outside the release, for some predictors only | BUSCO/OMArk of the release annotations | `task.protein.busco_omark` |
| long-read | StringTie3 catalogs + run-level StringTie3 GTFs | IsoQuant; release-level final models | `task.tx.longread_reader`, `task.tx.longread_support` |
| short-read | outside the release, for a few regression assemblies | STAR SJ/bigWig for assemblies cleared for policy work (MI19) | `task.tx.shared_short_read_manifests`, `task.tx.bigwig_coverage` |
| multi-species reporting | the panel bundles, once produced | — | `task.report.multi_species` |
| batch / scalability | every assembly of the release | — | `task.prod.batch_runner`, `task.prod.tier3_scalability` |

## 3. Repeat-aware workstream

**Repeat overlap is a diagnostic, not evidence of error.** A gene overlapping repeats may be:
- real, for example a domesticated transposase;
- a transposon mis-annotated as a gene;
- correct, in a repeat-rich region where predictors disagree.

Report it per source and never as a pass/fail.

1. **`task.repeat.inventory`.** Inspect a few BigBeds per source and record:
   - fields, class/family columns and chromosome names;
   - whether names match the assessed FASTA.

   Then define the metrics: population (genome, gene, CDS, exon, UTR, ncRNA), unit (bp,
   feature fraction) and the per-source rule (`dec.repeat_input_type`).
2. **`task.repeat.reader`.** Write the interval reader with chromosome-size compatibility.
   Sources stay distinct.
3. **`task.repeat.overlap`.** Report overlap by feature class and source.
   - Count each base once per feature class and source.
   - No pooled "repeat" figure unless one is defined explicitly.
4. **`task.repeat.prediction_differences`.** Relate comparator differences (missed, extra,
   split and merged genes) to repeat context, with no causal wording.

**Development data:**
- `ds.class.repeat_tracks`, with repeat-rich, polyploid and repeat-poor members of
  `ds.class.cross_clade_panel`;
- synthetic intervals for the reader.

<!-- GENERATED BELOW by catalogues/render_roadmap.py from development_backlog.json; do not edit by hand -->

## 4. Recommended first tasks

These can start now and unblock most other work. The list is `recommended_first_tasks` in the backlog.

| | task | status | why |
|---|---|---|---|
| 1 | `task.data.release2_access` — Internal data access, inventory refresh and data-use restrictions | ready | internal data access and inventory (project developers) |
| 2 | `task.prod.portable_manifests` — Portable evidence manifests and report-reproduction roots | ready | portable evidence manifests; prerequisite for reproduction elsewhere |
| 3 | `task.prod.linux_hpc_validation` — Linux/HPC install and validation | ready | Linux/HPC installation and validation of the pinned environment |
| 4 | `task.evidence.summary_interface` — Common evidence summary interface | needs_decision | common evidence summary interface; settle before a second support module |
| 5 | `task.tx.longread_reader` — Long-read transcript-model reader (BED12/GTF/GFF3) | ready | long-read transcript-model reader, then task.tx.longread_support for structural assessment |
| 6 | `task.protein.miniprot_design` — Miniprot inventory and metric design | needs_decision | miniprot inventory and metric design; generation only if no outputs can be located |
| 7 | `task.utr.frozen_export` — Frozen, versioned UTR QC export from EAM | needs_decision | frozen UTR assessment export from EAM |
| 8 | `task.repeat.inventory` — Repeat inventory and metric design | ready | repeat input inventory and metric design (diagnostic, not error evidence) |
| 9 | `task.intrinsic.coding_boundary` — Convention-independent coding-boundary and stop-codon classification | needs_decision | coding-boundary normalisation, then task.intrinsic.cds_utr_overlap |
| 10 | `task.report.multi_annotation` — Multi-annotation report | ready | multi-annotation reporting from existing result bundles |

## 5. Decisions needed

| id | question | blocks |
|---|---|---|
| `dec.heldout_policy` | May QC policies (thresholds, populations, headline choices) be tuned on assemblies that the project assigns to validation or test? Some regression datasets may be among them; the per-assembly list is held internally. (owner: project leads; open) | any task that changes a policy or default threshold |
| `dec.protein_db` | Which protein database (and taxonomic exclusions) for DIAMOND hits and miniprot alignments? (O4, MI09) (owner: team; open) | task.protein.diamond; task.protein.miniprot_support |
| `dec.evidence_summary_schema` | Common machine-readable summary for every evidence support module (file, columns, how not_assessable/not_available are expressed; bundle schema 1.2?) (owner: QC developers; open) | every new support module's report section; combined profiles |
| `dec.longread_source_policy` | Which long-read catalog is the assessed source (combined with/without subreads, per technology), and how is independence recorded when the same catalog built the UTR products or the annotation? (owner: QC developers + long-read pipeline owner; open) | task.tx.longread_support |
| `dec.repeat_input_type` | Are repeat tracks registered as evidence (new type) or as assembly-context inputs outside evidence support? Which sources count for the headline (dust/trf/RepeatMasker/Red/ENA) and how are overlapping sources combined? (owner: QC developers; open) | task.repeat.reader; task.repeat.overlap |
| `dec.coding_boundary_definition` | Convention-independent classification of coding ends (stop inside/outside CDS, missing, partial) and whether it replaces or adds to cds_integrity rows (D6) (owner: QC developers; open) | task.intrinsic.coding_boundary |
| `dec.utr_export_contract` | Frozen, versioned UTR QC export consumed by the unified QC: is the existing UTR product layout (manifest.json format_version 2 + GTFs) the contract, or is a per-transcript decision table added? (owner: EAM/UTR owner; open) | task.utr.adapter |
| `dec.ncrna_metrics` | Which ncRNA evidence metrics (Rfam/covariance-model agreement, miRMachine overlap, reference agreement by biotype) and which sources count as independent? (owner: QC developers + ncRNA annotators; open) | task.ncrna.evidence |
| `dec.shared_dev_location` | Where on shared project storage do the local-only development inputs go (regression FASTA and STAR files, long-read BED12 and UTR-project inputs, report collection)? (owner: team; open) | task.data.shared_dev_staging |
| `dec.release2_snapshot` | Freeze a snapshot of the project annotation release (checksummed list of files used) before Tier 2/3 regression, or read the live release folder? (owner: release owner; open) | task.prod.tier2_regression |
| `dec.publication_target` | Push the unified branch to Ensembl/ensembl-genes or to a personal fork first; push EAM to the fork and open a PR to Ensembl/ensembl-annotation-metrics? (owner: branch owner; open) | task.prod.main_integration |
| `dec.v101_column_renames` | Keep the dashboard v1.0.1 TSV column renames (D4)? (owner: dashboard owner; open) | task.prod.packaging_release |
| `dec.register_comparator_builds` | Register the fungi 3.13 build 2efb9496 and CLI-path builds (D7, O1)? (owner: QC developers; partly closed (2efb9496 registered in M2; CLI-path builds open)) | task.prod.identity_verification |
| `dec.rat_label` | Species label of one rat assembly of the regression set (O3, MI02); the project release names it Rattus rattus (owner: team; open (release metadata favours R. rattus)) | labels only |
| `dec.fungi_ui` | Merge or redesign the fungi/apicomplexa dashboard views (D5) from branch ccd8bfe (owner: dashboard owner; open) | task.report.dashboard_fungi_integration |

## 6. Missing inputs

| id | item | status | affects |
|---|---|---|---|
| MI01 | plant prediction for a plant assembly | partly resolved: a plant reference in the regression set and plant assemblies in the project release; no plant predictions | task.report.multi_species |
| MI02 | species label of one rat regression assembly | open (dec.rat_label) | labels |
| MI03 | which file is the latest Gemini dashboard | open (labels/provenance only) | none |
| MI04 | CDS prediction audit code (evaluate.py v1.1.0) and outputs | open | task.report.comparator_diagnostics |
| MI05 | mammalian GTF/FASTA audit generator code | open | task.intrinsic.coding_boundary |
| MI06 | uncommitted EAM UTR refinement code | resolved: committed on experimental/utr_refinement (63941af contains src/utr_qc/refinement.py, refined_gtf.py) | task.utr.frozen_export |
| MI07 | strandedness of the short-read regression bigWigs | open | task.tx.bigwig_coverage |
| MI08 | origin of near-empty ERR10151793/4 SJ files | open (assessed as low-yield sources; flagged) | task.tx.shared_short_read_manifests |
| MI09 | protein database | open (dec.protein_db) | task.protein.diamond;task.protein.miniprot_support |
| MI10 | BUSCO/OMArk outputs for development predictions | partly resolved: BUSCO protein-mode outputs exist for some predictors; none for the report predictions; no OMArk | task.protein.busco_omark |
| MI11 | STAR SJ and stranded bigWigs for a second/third mammal | partly resolved: shared short-read files for further mammals (assembly and STAR parameters not declared) | task.tx.shared_short_read_manifests |
| MI12 | long-read transcript models beyond the first regression assembly | resolved for many project release assemblies (StringTie3 catalogs; not on the regression FASTAs) | task.tx.longread_reader |
| MI13 | BAMs listed in the UTR-project evidence manifest | open (only needed to recompute) | none |
| MI14 | RNA-seq junctions for the fungal regression assembly | resolved: 4 STAR files (M2.1b); local only, to be staged | task.data.shared_dev_staging |
| MI15 | reference FASTA/annotation for one mammal of the regression set | resolved in the project release | task.prod.six_mammal_regression |
| MI16 | T. gondii chr VI reference and apicoplast | open (documented limitation) | none |
| MI17 | data-availability table named by the project release README | open: file absent at the 2026-12-10 listing | task.data.release2_access |
| MI18 | per-transcript UTR decision records and primary evidence of the UTR batch runs (SQLite, assessment tables) | open: not in the release; stay in the batch workspace | task.utr.frozen_export |
| MI19 | short-read evidence for any assembly cleared for policy work | open: shared short-read data cover regression mammals only; check their data-use restrictions before any policy work | task.tx.bigwig_coverage;task.tx.shared_short_read_manifests |
| MI20 | protein evidence (miniprot, DIAMOND) for any development or release assembly | open: none located; genebuild miniprot outputs not found | task.protein.miniprot_reader;task.protein.diamond |
| MI21 | STAR parameters (detection limits) and assembly of the shared short_read files | open | task.tx.shared_short_read_manifests |
| MI22 | code repository of the long-read alignment and StringTie3 catalog pipeline | open: provenance folders on shared storage only | task.tx.longread_reader |
| MI23 | field layout of each repeat BigBed source and its sequence naming | open: not inspected (binary files not read) | task.repeat.inventory |

## 7. Tasks

### Workstream: data

#### `task.data.release2_access` — Internal data access, inventory refresh and data-use restrictions

**Objective.** For project developers: confirm read access to the project's annotation release, refresh the internal data inventory from read-only listings, and record the train/validation/test restrictions before any release data are used.

**Priority / status.** P1 · ready · independent; first task for anyone using project release data

| | |
|---|---|
| depends on | — |
| decisions | `dec.heldout_policy`, `dec.release2_snapshot` |
| scientific questions | — |
| inputs | `in.release2_split` |
| development data | `ds.class.release_wide` |
| data notes | project release data (read-only listing) |
| missing inputs | MI17 |
| code to reuse | `docs/annotation_qc/DATA_ACCESS.md` |
| modules | — |
| proposed location | PROPOSED: internal data inventory (outside this repository) |
| outputs | refreshed internal data inventory (same columns), kept outside Git |
| tests | validate_catalogues.py passes |
| acceptance | listing date and the release checksum manifests used are recorded; split assignments are not copied into Git; differences from the previous inventory explained |
| out of scope | no downloads, copies or modification of release data |

#### `task.data.shared_dev_staging` — Stage local-only development inputs on shared storage

**Objective.** Copy the development inputs that exist only on a developer machine (internal staging list) to the agreed shared project folder and verify every checksum.

**Priority / status.** P1 · needs_decision · independent

| | |
|---|---|
| depends on | — |
| decisions | `dec.shared_dev_location` |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.reference_regression`, `ds.class.short_read_regression` |
| data notes | — |
| missing inputs | MI14 |
| code to reuse | `docs/annotation_qc/DATA_ACCESS.md` |
| modules | — |
| proposed location | — |
| outputs | updated internal staging list (destination, status, verified checksum) |
| tests | sha256 of every copied file equals the recorded value |
| acceptance | every regression-report input is reachable from the shared compute environment |
| out of scope | local copies are kept; no restricted data published |

#### `task.prod.portable_manifests` — Portable evidence manifests and report-reproduction roots

**Objective.** Rewrite the regression datasets' evidence manifests with paths relative to the manifest folder (manifests do not expand environment variables); commit illustrative copies without internal paths as examples.

**Priority / status.** P1 · ready · independent

| | |
|---|---|
| depends on | — |
| decisions | — |
| scientific questions | — |
| inputs | `in.evidence_manifest` |
| development data | `ds.class.short_read_regression` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/manifest.py`, `src/python/ensembl/genes/annotation_qc/examples/assess_mini/inputs/evidence.json` |
| modules | `mod.evidence_registration` |
| proposed location | PROPOSED: docs/annotation_qc/examples/manifests/ |
| outputs | manifests with relative paths |
| tests | evidence check on the moved manifests gives identical sources.tsv rows except path |
| acceptance | the delivered report collection can be rebuilt from any data root |
| out of scope | no change to manifest.py path resolution |

### Workstream: reporting

#### `task.evidence.summary_interface` — Common evidence summary interface — *shared interface*

**Objective.** Define and implement one machine-readable summary written by every support module (starting from junction_support summary.tsv), and the report section that reads it.

**Priority / status.** P1 · needs_decision · SHARED INTERFACE: decide before new support modules write outputs

| | |
|---|---|
| depends on | — |
| decisions | `dec.evidence_summary_schema` |
| scientific questions | — |
| inputs | — |
| development data | `ds.synthetic_assess_mini`, `ds.class.short_read_regression` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/support/junctions.py`, `src/python/ensembl/genes/annotation_qc/report/render.py`, `docs/annotation_qc/assessment_bundle.md` |
| modules | `mod.ev_junction_support`, `plan.evidence_summary`, `mod.report` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/summary.py; bundle schema 1.2 |
| outputs | evidence/summary.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); junction_support summary rows reproduced exactly |
| acceptance | schema documented in assessment_bundle.md; existing evidence files unchanged |
| out of scope | no confidence score |

#### `task.report.comparator_diagnostics` — Advanced comparator diagnostics

**Objective.** Derive event-level diagnostics (exon gain/loss, retained intron, boundary shifts, split/merge) from comparator per-gene outputs without redefining cmp.* metrics.

**Priority / status.** P2 · ready

| | |
|---|---|
| depends on | — |
| decisions | — |
| scientific questions | — |
| inputs | `in.reference_annotation` |
| development data | `ds.class.reference_regression` |
| data notes | — |
| missing inputs | MI04 |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/reference.py`, `src/python/ensembl/genes/annotation_qc/metrics/pairwise/` |
| modules | `mod.reference`, `plan.comparator_diagnostics`, `ext.cds_prediction_audit` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/reference_diagnostics.py |
| outputs | features/reference_diagnostics.tsv.gz |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints) |
| acceptance | M1 agr.* proposed rows implemented or explicitly dropped |
| out of scope | comparator untouched (scheme-2 identity kept) |

#### `task.report.multi_annotation` — Multi-annotation report

**Objective.** One offline report comparing several bundles of the same assembly (only rows with identical definitions and populations side by side).

**Priority / status.** P2 · ready · independent

| | |
|---|---|
| depends on | — |
| decisions | — |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.reference_regression` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/report/render.py` |
| modules | `mod.report`, `plan.multi_report` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/report/multi.py |
| outputs | multi_report.html |
| tests | offline check; values equal the bundles |
| acceptance | stop-harmonised variants shown with their originals, never ranked |
| out of scope | no ranking score |

#### `task.report.multi_species` — Multi-species report

**Objective.** Cross-assembly summary of bundles (Tier 2 panel), keeping clade, scope and definition version visible.

**Priority / status.** P3 · blocked

| | |
|---|---|
| depends on | `task.report.multi_annotation`, `task.prod.tier2_regression` |
| decisions | — |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.cross_clade_panel` |
| data notes | — |
| missing inputs | — |
| code to reuse | — |
| modules | `plan.multi_report` |
| proposed location | — |
| outputs | multi_species.html |
| tests | values equal bundles |
| acceptance | no pooled cross-species score |
| out of scope | no universal thresholds |

#### `task.report.dashboard_fungi_integration` — Fungi/apicomplexa dashboard integration

**Objective.** Review the 4 commits of branch ccd8bfe (775d33c, 995a4fa, 727beab, ccd8bfe) and integrate or redesign the clade views.

**Priority / status.** P3 · needs_decision

| | |
|---|---|
| depends on | — |
| decisions | `dec.fungi_ui` |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.fungi_comparator_set` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/dashboard/`, `src/python/ensembl/genes/annotation_qc/benchmark/validation.py` |
| modules | `ext.dashboard_fungi_apicomplexa`, `mod.benchmark_dashboard` |
| proposed location | — |
| outputs | dashboard views |
| tests | test_benchmark_*; test_mammal_* |
| acceptance | mammal dashboard v1.0.1 outputs unchanged |
| out of scope | dashboard computes no metric |

#### `task.report.evidence_profiles` — Combined evidence profiles

**Objective.** Show, per gene or transcript, which evidence types support it (profile), without a universal confidence score.

**Priority / status.** P3 · blocked

| | |
|---|---|
| depends on | `task.evidence.summary_interface`, `task.tx.longread_support`, `task.protein.miniprot_support` |
| decisions | — |
| scientific questions | — |
| inputs | `in.gene_confidence_tsv` |
| development data | `ds.class.short_read_regression`, `ds.class.cross_clade_panel` |
| data notes | — |
| missing inputs | — |
| code to reuse | — |
| modules | `plan.evidence_summary`, `ext.gene_confidence` |
| proposed location | — |
| outputs | features/evidence_profile.tsv.gz; report section |
| tests | profiles reproduce each module's classes |
| acceptance | unknown independence shown distinctly from confirmed circularity |
| out of scope | no unvalidated universal confidence score |

### Workstream: protein

#### `task.protein.miniprot_design` — Miniprot inventory and metric design — *shared interface*

**Objective.** Decide which protein-to-genome alignment outputs are used and define CDS, junction, boundary and coherent-alignment support metrics (populations, units, thresholds).

**Priority / status.** P1 · needs_decision · design can start now; implementation waits for dec.evidence_summary_schema

| | |
|---|---|
| depends on | — |
| decisions | `dec.protein_db`, `dec.evidence_summary_schema` |
| scientific questions | Which protein set (taxonomic scope, exclusion of the target species)?; What counts as support of a CDS junction (exact intron, frame)?; How are partial alignments and paralog hits treated? |
| inputs | `in.miniprot_gff3`, `in.protein_database` |
| development data | `ds.design_examples`, `ds.synthetic_unit` |
| data notes | the project release provides genomes and coding annotations only; no protein evidence |
| missing inputs | MI09, MI20 |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/data/evidence_spec.json`, `src/python/ensembl/genes/annotation_qc/assessment/data/junction_support.json` |
| modules | `plan.ev_protein_alignment` |
| proposed location | — |
| outputs | metric rows (proposed) in metric_catalogue.tsv; policy file draft |
| tests | review against M1 catalogue prot.alignment_coverage |
| acceptance | every metric has population, unit, numerator, denominator, missing-data behaviour |
| out of scope | no new biological evidence generated without approval; no change to existing junction_support definitions |

#### `task.protein.miniprot_reader` — Miniprot GFF3 reader and compatibility

**Objective.** Implement a reader for miniprot GFF3 (mRNA/CDS/stop_codon records, Identity/Positive/Rank attributes) following the star_sj reader pattern, registered as format miniprot_gff3.

**Priority / status.** P1 · blocked · parallel with transcriptomic readers

| | |
|---|---|
| depends on | `task.protein.miniprot_design` |
| decisions | — |
| scientific questions | — |
| inputs | `in.miniprot_gff3` |
| development data | `ds.design_examples`, `ds.synthetic_unit` |
| data notes | — |
| missing inputs | MI20 |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/star_sj.py`, `src/python/ensembl/genes/annotation_qc/assessment/evidence/reading.py`, `src/python/ensembl/genes/annotation_qc/assessment/evidence/compatibility.py` |
| modules | `mod.ev_star_sj`, `plan.ev_protein_alignment` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/miniprot.py; PROPOSED: tests/annotation_qc/test_miniprot_reader.py |
| outputs | evidence/observations/miniprot.tsv.gz; invalid-record table |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); malformed records are counted, not fatal |
| acceptance | reader registered in evidence_spec.json readers; new identity component ev_miniprot |
| out of scope | support metrics are a separate task |

#### `task.protein.miniprot_support` — Protein-to-genome CDS, junction, boundary and coherent-alignment support — *shared interface*

**Objective.** Classify annotated CDS junctions, CDS boundaries and whole coding structures by miniprot alignment support.

**Priority / status.** P2 · blocked

| | |
|---|---|
| depends on | `task.protein.miniprot_reader`, `task.evidence.summary_interface` |
| decisions | `dec.protein_db` |
| scientific questions | — |
| inputs | `in.miniprot_gff3`, `in.genome_fasta`, `in.annotation` |
| development data | `ds.synthetic_unit`, `ds.class.cross_clade_panel` |
| data notes | — |
| missing inputs | MI20 |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/support/junctions.py`, `src/python/ensembl/genes/annotation_qc/assessment/gaps.py` |
| modules | `plan.ev_protein_alignment`, `mod.gaps` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/support/protein_alignment.py |
| outputs | evidence/protein_alignment/{summary,features}.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints) |
| acceptance | reuses gap classes from features/gaps.gaps.tsv.gz; no change to intrinsic metrics |
| out of scope | not error evidence: no alignment does not mean wrong |

#### `task.protein.diamond` — DIAMOND homology support with protein-set identity — *shared interface*

**Objective.** Read DIAMOND hits of the annotation's proteins, record the query protein set and database identity, and report per-transcript homology classes reusing EAM cds_qc logic.

**Priority / status.** P2 · needs_decision · reader part can start in parallel

| | |
|---|---|
| depends on | `task.evidence.summary_interface` |
| decisions | `dec.protein_db` |
| scientific questions | Which hit classes (full-length, N/C-terminal truncation, no hit) are reported?; Is the protein FASTA derived inside the QC (gffread) or supplied? |
| inputs | `in.diamond_tsv`, `in.protein_fasta`, `in.protein_database` |
| development data | `ds.synthetic_unit`, `ds.class.multi_predictor` |
| data notes | — |
| missing inputs | MI09, MI20 |
| code to reuse | `src/python/ensembl/genes/annotation_qc/parsers/diamond.py`, `EAM:src/ensembl_annotation_metrics/metrics/cds_qc.py`, `EAM:src/ensembl_annotation_metrics/workflows/cds_validation.py` |
| modules | `mod.legacy_translation_validity`, `ext.eam_cds_qc`, `ext.eam_cds_validation`, `plan.ev_protein_hits` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/diamond_tsv.py; PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/support/protein_hits.py |
| outputs | evidence/protein_hits/{summary,transcripts}.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); protein lengths agree with features/cds_integrity.cds.tsv.gz |
| acceptance | query set sha256 equals the assessed annotation's derived proteins |
| out of scope | running DIAMOND stays outside assess (generation) |

#### `task.protein.busco_omark` — BUSCO and OMArk adapters — *shared interface*

**Objective.** Read existing BUSCO short_summary JSON/full_table and OMArk summaries, check that they describe the assessed annotation's proteins, and report completeness with lineage/version.

**Priority / status.** P2 · ready · reader can start now (existing outputs on shared storage)

| | |
|---|---|
| depends on | `task.evidence.summary_interface` |
| decisions | — |
| scientific questions | How to prove the BUSCO run used this annotation's proteins (sha of .faa)? |
| inputs | `in.busco_output`, `in.omark_output` |
| development data | `ds.class.multi_predictor`, `ds.synthetic_unit` |
| data notes | BUSCO protein-mode outputs exist for some predictors' outputs; none for the release coding annotations |
| missing inputs | MI10 |
| code to reuse | — |
| modules | `plan.ev_completeness`, `ext.busco_audit_branch` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/busco.py; PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/omark.py |
| outputs | evidence/completeness/summary.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints) |
| acceptance | lineage, BUSCO version and mode reported in every row; review branch origin/feature/BUSCO_audit first |
| out of scope | BUSCO is not run inside assess |

### Workstream: transcriptomic

#### `task.tx.shared_short_read_manifests` — Register shared short-read evidence with undeclared parameters

**Objective.** Recover the STAR parameters and the assembly of the shared short-read junction files, write evidence manifests with detection limits and run the existing STAR junction support.

**Priority / status.** P2 · blocked · independent of code work; uses implemented modules only

| | |
|---|---|
| depends on | `task.prod.portable_manifests` |
| decisions | `dec.heldout_policy` |
| scientific questions | Which files are independent of the annotation being assessed (used_to_build)?; Which tissues/libraries to pool? |
| inputs | `in.star_sj`, `in.sequence_digests` |
| development data | `ds.class.short_read_undeclared` |
| data notes | shared short-read files outside the annotation release |
| missing inputs | MI11, MI21, MI08 |
| code to reuse | — |
| modules | `mod.ev_star_sj`, `mod.ev_junction_support` |
| proposed location | — |
| outputs | evidence manifests; evidence/junction_support/ for each recovered dataset |
| tests | compatibility verdict compatible for every source |
| acceptance | detection limits declared for every source; regression only unless dec.heldout_policy allows otherwise |
| out of scope | no re-alignment; no policy tuning on these results |

#### `task.tx.longread_reader` — Long-read transcript-model reader (BED12/GTF/GFF3)

**Objective.** Read transcript models (StringTie3 catalogs as GTF/BED12, IsoQuant BED12) into an observation table of transcripts, exons and intron chains.

**Priority / status.** P1 · ready · parallel with protein readers

| | |
|---|---|
| depends on | — |
| decisions | — |
| scientific questions | — |
| inputs | `in.transcript_models_bed12`, `in.transcript_models_gtf` |
| development data | `ds.synthetic_unit`, `ds.class.longread_models` |
| data notes | StringTie3 catalogs (GTF/BED12 with catalog.json and checksums) for many project assemblies |
| missing inputs | MI22 |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/star_sj.py`, `src/python/ensembl/genes/annotation_qc/parsers/annotation.py` |
| modules | `plan.ev_transcript_models`, `mod.model` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/transcript_models.py; PROPOSED: tests/annotation_qc/test_transcript_models_reader.py |
| outputs | evidence/observations/transcript_models.tsv.gz |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); BED12 and GTF of the same catalog give identical intron chains |
| acceptance | formats bed12, gtf, gff3 registered; catalog.json checksums recorded as provenance |
| out of scope | no per-read BAM parsing |

#### `task.tx.longread_support` — Long-read intron-chain and structure support — *shared interface*

**Objective.** Classify annotated transcripts by long-read support: exact intron chain, compatible subset, junction-only, terminal boundary deltas.

**Priority / status.** P2 · needs_decision

| | |
|---|---|
| depends on | `task.tx.longread_reader`, `task.evidence.summary_interface` |
| decisions | `dec.longread_source_policy` |
| scientific questions | Is a catalog built with the annotation as guide independent?; Tolerance for terminal boundaries?; How to treat mono-exonic models? |
| inputs | `in.transcript_models_bed12`, `in.transcript_models_gtf` |
| development data | `ds.class.longread_models`, `ds.class.cross_clade_panel` |
| data notes | long-read catalogs; where UTR products were built from the same long-read data, long-read support of UTR boundaries is not independent |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/support/junctions.py`, `EAM:src/utr_qc/assessment.py` |
| modules | `plan.ev_transcript_support`, `ext.utr_qc_refinement` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/support/transcript_models.py |
| outputs | evidence/transcript_support/{summary,transcripts}.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints) |
| acceptance | M1 rows lr.intron_chain_support and lr.terminal_boundary_delta implemented or superseded explicitly |
| out of scope | no UTR modification; not error evidence |

#### `task.tx.bigwig_coverage` — bigWig coverage reader and support — *shared interface*

**Objective.** Read stranded/unstranded bigWig coverage and report exon and junction-flank coverage of annotated features, reusing EAM splice-site-consistency logic.

**Priority / status.** P2 · blocked

| | |
|---|---|
| depends on | `task.evidence.summary_interface` |
| decisions | — |
| scientific questions | — |
| inputs | `in.bigwig_coverage` |
| development data | `ds.class.short_read_regression`, `ds.class.short_read_undeclared` |
| data notes | short-read bigWigs exist for a few regression mammals only; check their data-use restrictions (dec.heldout_policy) |
| missing inputs | MI07, MI19 |
| code to reuse | `EAM:src/ensembl_annotation_metrics/metrics/splice_site_consistency.py` |
| modules | `ext.eam_splice_site_consistency`, `plan.ev_coverage` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/bigwig.py; PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/support/coverage.py |
| outputs | evidence/coverage/{summary,features}.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); pyBigWig missing -> not_available missing_dependency |
| acceptance | strand of each track declared and checked |
| out of scope | no normalisation across samples beyond declared scaling |

#### `task.tx.assembled_transcripts` — Short-read assembled transcript support (StringTie, Scallop)

**Objective.** Assess annotated transcripts against short-read assembled transcripts using the long-read transcript-model reader and support.

**Priority / status.** P3 · blocked

| | |
|---|---|
| depends on | `task.tx.longread_support` |
| decisions | — |
| scientific questions | — |
| inputs | `in.assembled_transcripts_short_read` |
| development data | `ds.synthetic_unit` |
| data notes | none located |
| missing inputs | MI19 |
| code to reuse | — |
| modules | `plan.ev_transcript_models`, `plan.ev_transcript_support` |
| proposed location | — |
| outputs | as task.tx.longread_support, source type short-read assembly |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints) |
| acceptance | locate genebuild Scallop outputs first |
| out of scope | no new biological evidence generated without approval |

#### `task.tx.junction_bed_reader` — Junction BED reader (if needed)

**Objective.** Add a junction_bed reader feeding the existing junction support, only if a producer of junction BED files is adopted.

**Priority / status.** P3 · needs_decision

| | |
|---|---|
| depends on | — |
| decisions | — |
| scientific questions | — |
| inputs | `in.junction_bed` |
| development data | `ds.synthetic_unit` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/star_sj.py`, `EAM:src/ensembl_annotation_metrics/metrics/splice_site_consistency.py` |
| modules | `plan.ev_junction_bed`, `mod.ev_junction_support` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/junction_bed.py |
| outputs | evidence/observations/junction_bed.tsv.gz |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); same junctions as star_sj give identical junction_support rows |
| acceptance | 0-based BED converted to 1-based introns exactly |
| out of scope | no change to junction_support.json |

### Workstream: utr

#### `task.utr.frozen_export` — Frozen, versioned UTR QC export from EAM — *shared interface*

**Objective.** Define and commit the export the unified QC reads (UTR product layout plus a per-transcript decision table), including the batch orchestration code.

**Priority / status.** P1 · needs_decision · EAM-side; independent of unified code

| | |
|---|---|
| depends on | — |
| decisions | `dec.utr_export_contract` |
| scientific questions | — |
| inputs | `in.utr_qc_export` |
| development data | `ds.class.utr_products`, `ds.class.cross_clade_panel` |
| data notes | UTR product directories (manifest.json format_version 2, refined GTFs) |
| missing inputs | MI18 |
| code to reuse | `EAM:src/utr_qc/refined_gtf.py`, `EAM:src/utr_qc/handover.py` |
| modules | `ext.utr_qc_refinement`, `ext.utr_release2_batch` |
| proposed location | PROPOSED: EAM scripts/utr_release2/ (batch code); PROPOSED: EAM utr_qc export of a per-transcript TSV |
| outputs | export schema document; versioned export |
| tests | EAM tests; manifest sha256 checks |
| acceptance | an existing UTR product directory validates against the schema |
| out of scope | the unified QC never modifies UTRs |

#### `task.utr.adapter` — Read-only unified UTR adapter — *shared interface*

**Objective.** Register a UTR QC export as evidence, verify annotation and FASTA identity from its manifest, and report UTR classes without recomputing them.

**Priority / status.** P2 · blocked

| | |
|---|---|
| depends on | `task.utr.frozen_export`, `task.evidence.summary_interface` |
| decisions | — |
| scientific questions | — |
| inputs | `in.utr_qc_export`, `in.annotation`, `in.genome_fasta` |
| development data | `ds.class.utr_products`, `ds.class.cross_clade_panel` |
| data notes | UTR products whose manifest annotation checksum equals the assessed coding annotation |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/manifest.py`, `src/python/ensembl/genes/annotation_qc/assessment/evidence/registration.py` |
| modules | `plan.utr_adapter` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/utr_qc_export.py |
| outputs | evidence/utr/{summary,transcripts}.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); sha mismatch -> incompatible, not assessed |
| acceptance | counts per confidence class equal the export |
| out of scope | no UTR refinement or recomputation inside assess |

### Workstream: intrinsic

#### `task.intrinsic.coding_boundary` — Convention-independent coding-boundary and stop-codon classification

**Objective.** Classify each coding transcript's start/stop status independently of whether the stop codon is inside the CDS, so predictors with different conventions are comparable.

**Priority / status.** P1 · needs_decision · independent of evidence work

| | |
|---|---|
| depends on | — |
| decisions | `dec.coding_boundary_definition` |
| scientific questions | — |
| inputs | `in.genome_fasta`, `in.annotation` |
| development data | `ds.synthetic_unit`, `ds.class.reference_regression`, `ds.class.cross_clade_panel` |
| data notes | coding annotations from several providers (stop-codon convention varies) |
| missing inputs | MI05 |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/cds_integrity.py`, `src/python/ensembl/genes/annotation_qc/metrics/pairwise/stop_codons.py`, `tests/annotation_qc/test_cds_utr_invariance.py` |
| modules | `mod.cds_integrity`, `plan.coding_boundary` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/coding_boundary.py |
| outputs | metrics.tsv rows (new ids) and features/coding_boundary.tsv.gz |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); stop-harmonised and original cat_internal give identical classes |
| acceptance | existing cds_integrity rows unchanged (identity 249d897943b1506f kept) |
| out of scope | annotation not modified |

#### `task.intrinsic.cds_utr_overlap` — CDS/5'UTR overlap diagnostics and the 12 deferred feature-branch tests

**Objective.** Specify and implement CDS/5'UTR overlap diagnostics (including cross-transcript overlaps such as NTE) and port the 12 deferred tests of tests/annotation_qc/test_features.py.

**Priority / status.** P2 · ready

| | |
|---|---|
| depends on | `task.intrinsic.coding_boundary` |
| decisions | — |
| scientific questions | — |
| inputs | `in.annotation` |
| development data | `ds.synthetic_unit`, `ds.class.reference_regression` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/structure.py`, `src/python/ensembl/genes/annotation_qc/assessment/validity.py` |
| modules | `mod.validity`, `plan.cds_utr_overlap` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/cds_utr_overlap.py |
| outputs | diagnostics rows; features table |
| tests | the 12 deferred tests (test_overlap_*, test_cds_utr5_overlap_summary_*) adapted |
| acceptance | definitions agreed before porting |
| out of scope | no change to existing validity rows |

#### `task.ncrna.evidence` — Non-coding RNA evidence

**Objective.** Assess ncRNA genes against Rfam/covariance-model or reference evidence per biotype, using the project's non-coding GTF collection as development data.

**Priority / status.** P3 · needs_decision

| | |
|---|---|
| depends on | — |
| decisions | `dec.ncrna_metrics` |
| scientific questions | — |
| inputs | `in.ncrna_annotation`, `in.ncrna_evidence` |
| development data | `ds.class.ncrna_annotations`, `ds.class.cross_clade_panel` |
| data notes | non-coding GTFs from mixed sources, including miRMachine records |
| missing inputs | — |
| code to reuse | — |
| modules | `mod.composition`, `plan.ncrna_evidence`, `ext.release2_ncrna_collection` |
| proposed location | — |
| outputs | evidence/ncrna/summary.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints) |
| acceptance | sources reported separately; no pooling of community and Ensembl sets |
| out of scope | ncRNA counts in composition unchanged |

### Workstream: repeats

#### `task.repeat.inventory` — Repeat inventory and metric design — *shared interface*

**Objective.** Inspect a few repeat BigBeds per source (fields, naming, chromosome names vs FASTA) and define repeat-overlap metrics as diagnostics.

**Priority / status.** P2 · ready · independent

| | |
|---|---|
| depends on | — |
| decisions | `dec.repeat_input_type` |
| scientific questions | Which sources are comparable across assemblies?; Soft-masking vs repeat tracks?; Which overlap unit (bp, feature fraction)? |
| inputs | `in.repeat_bigbed`, `in.repeat_bigwig` |
| development data | `ds.class.repeat_tracks`, `ds.class.cross_clade_panel` |
| data notes | repeat BigBed/BigWig per source; sources not uniform across assemblies; some assemblies have none |
| missing inputs | MI23 |
| code to reuse | — |
| modules | `ext.ensembl_repeat_tracks` |
| proposed location | — |
| outputs | proposed metric rows; per-source field table |
| tests | review |
| acceptance | every metric labelled diagnostic, not error evidence |
| out of scope | no repeat masking or annotation |

#### `task.repeat.reader` — Repeat interval reader and assembly compatibility

**Objective.** Read BigBed repeat intervals per source with chromosome-size compatibility against the assessed FASTA.

**Priority / status.** P2 · blocked

| | |
|---|---|
| depends on | `task.repeat.inventory` |
| decisions | `dec.repeat_input_type` |
| scientific questions | — |
| inputs | `in.repeat_bigbed` |
| development data | `ds.synthetic_unit`, `ds.class.repeat_tracks` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/evidence/compatibility.py` |
| modules | `plan.ev_repeats` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/readers/repeat_bigbed.py |
| outputs | evidence/observations/repeats.<source>.tsv.gz |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); chromosome-size mismatch -> incompatible |
| acceptance | optional dependency for BigBed declared |
| out of scope | sources never merged silently |

#### `task.repeat.overlap` — Annotation/repeat overlap — *shared interface*

**Objective.** Report overlap of genome, genes, CDS, exons, UTRs and ncRNA with repeats per source without double counting.

**Priority / status.** P2 · blocked

| | |
|---|---|
| depends on | `task.repeat.reader`, `task.evidence.summary_interface` |
| decisions | — |
| scientific questions | — |
| inputs | `in.repeat_bigbed`, `in.annotation` |
| development data | `ds.class.repeat_tracks`, `ds.class.cross_clade_panel` |
| data notes | — |
| missing inputs | — |
| code to reuse | — |
| modules | `plan.repeat_overlap` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/evidence/support/repeat_overlap.py |
| outputs | evidence/repeats/{summary,features}.tsv |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); bp counted once per feature class per source |
| acceptance | sources distinct; diagnostic wording in the report |
| out of scope | repeat overlap is not error evidence |

#### `task.repeat.prediction_differences` — Repeat-associated prediction differences and reporting

**Objective.** Relate comparator disagreements (missed, extra, split/merged genes) to repeat context, per source.

**Priority / status.** P3 · blocked

| | |
|---|---|
| depends on | `task.repeat.overlap`, `task.report.comparator_diagnostics` |
| decisions | — |
| scientific questions | — |
| inputs | `in.repeat_bigbed`, `in.reference_annotation` |
| development data | `ds.class.repeat_tracks`, `ds.class.multi_predictor` |
| data notes | — |
| missing inputs | — |
| code to reuse | — |
| modules | `plan.repeat_overlap`, `plan.comparator_diagnostics` |
| proposed location | — |
| outputs | report section; per-gene table |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints) |
| acceptance | no causal wording |
| out of scope | no change to comparator metrics |

### Workstream: production

#### `task.prod.comparator_import_path` — Comparator subprocess import-path fix

**Objective.** Make the comparator subprocess import the installed package regardless of the working directory (today PYTHONSAFEPATH=1 is required).

**Priority / status.** P1 · ready · independent; changes reference identity -> re-register

| | |
|---|---|
| depends on | — |
| decisions | — |
| scientific questions | — |
| inputs | — |
| development data | `ds.synthetic_assess_mini`, `ds.class.reference_regression` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/reference.py` |
| modules | `mod.reference` |
| proposed location | — |
| outputs | unchanged bundles |
| tests | expected-value tests on a synthetic fixture (Tier 0); full suite passes with no existing test changed, plus the new testss; existing bundles regenerate byte-identically (components not touched keep their fingerprints); run assess from the source checkout without PYTHONSAFEPATH |
| acceptance | comparator outputs byte-identical; new reference fingerprint registered |
| out of scope | no comparator definition change |

#### `task.prod.main_integration` — Integration with main on a separate branch

**Objective.** Merge main (187 commits ahead) into a new integration branch, resolve conflicts, and show all regression outputs unchanged.

**Priority / status.** P1 · needs_decision · coordinate: touches every file

| | |
|---|---|
| depends on | — |
| decisions | `dec.publication_target` |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.reference_regression`, `ds.class.mammal_comparator_set` |
| data notes | — |
| missing inputs | — |
| code to reuse | — |
| modules | — |
| proposed location | — |
| outputs | integration branch |
| tests | full suite; regression 202/202 outputs; six-mammal dashboard regression |
| acceptance | feature/unified-annotation-qc left untouched |
| out of scope | no force-push, no rebase of the feature branch |

#### `task.prod.linux_hpc_validation` — Linux/HPC install and validation

**Objective.** Install from the constraints file on the Linux compute cluster, run the test suite and regenerate the regression bundles; compare them with the macOS bundles.

**Priority / status.** P1 · ready

| | |
|---|---|
| depends on | `task.data.shared_dev_staging` |
| decisions | — |
| scientific questions | — |
| inputs | — |
| development data | `ds.synthetic_assess_mini`, `ds.class.reference_regression` |
| data notes | — |
| missing inputs | — |
| code to reuse | — |
| modules | — |
| proposed location | — |
| outputs | validation note; registered Linux builds |
| tests | full suite passes (527 passed / 6 skipped at handover); bundle checksums equal (or differences explained) |
| acceptance | identity status verified on Linux |
| out of scope | no Release-wide runs |

#### `task.prod.six_mammal_regression` — Full six-mammal regression

**Objective.** Run the R1 six-mammal benchmark regression with the unified build and compare with the frozen baseline.

**Priority / status.** P2 · blocked

| | |
|---|---|
| depends on | `task.prod.linux_hpc_validation` |
| decisions | — |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.mammal_comparator_set` |
| data notes | — |
| missing inputs | MI15 |
| code to reuse | — |
| modules | `mod.benchmark_dashboard` |
| proposed location | — |
| outputs | regression report |
| tests | legacy-key regression identical |
| acceptance | 24/24 identical (as D11) |
| out of scope | regression only |

#### `task.prod.identity_verification` — Improved evidence/bundle identity verification

**Objective.** Store the component file lists in manifests so evidence components and the bundle writer can be recomputed and verified from a bundle.

**Priority / status.** P2 · ready

| | |
|---|---|
| depends on | — |
| decisions | `dec.register_comparator_builds` |
| scientific questions | — |
| inputs | — |
| development data | `ds.synthetic_assess_mini` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/identity.py`, `src/python/ensembl/genes/annotation_qc/assessment/components.py`, `src/python/ensembl/genes/annotation_qc/benchmark/registry.py` |
| modules | `mod.registry` |
| proposed location | — |
| outputs | manifest field (bundle schema minor version) |
| tests | test_identity.py extended |
| acceptance | all existing fingerprints unchanged |
| out of scope | no scheme change without a new scheme id |

#### `task.prod.packaging_release` — Packaging, deployment and release strategy

**Objective.** Versioning, wheel build, console entry points (evidence check as subcommand?), and release notes.

**Priority / status.** P2 · needs_decision

| | |
|---|---|
| depends on | `task.prod.main_integration` |
| decisions | `dec.v101_column_renames`, `dec.publication_target` |
| scientific questions | — |
| inputs | — |
| development data | — |
| data notes | — |
| missing inputs | — |
| code to reuse | `pyproject.toml`, `tests/annotation_qc/test_packaging.py` |
| modules | `mod.evidence_check_cli`, `mod.bundle` |
| proposed location | — |
| outputs | release tag; wheel |
| tests | install from wheel and run assess_mini |
| acceptance | identities registered for the released build |
| out of scope | — |

#### `task.prod.batch_runner` — Batch runner and scalability

**Objective.** Run assess over many assemblies (Slurm), with resume, per-assembly logs and resource accounting.

**Priority / status.** P2 · ready · independent

| | |
|---|---|
| depends on | — |
| decisions | — |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.cross_clade_panel` |
| data notes | — |
| missing inputs | — |
| code to reuse | `src/python/ensembl/genes/annotation_qc/assessment/runner.py`, `src/python/ensembl/genes/annotation_qc/assessment/genome.py` |
| modules | `plan.batch_runner`, `mod.bundle` |
| proposed location | PROPOSED: src/python/ensembl/genes/annotation_qc/assessment/batch.py or a workflow outside the package |
| outputs | batch inventory TSV |
| tests | two-assembly smoke run |
| acceptance | memory/time per assembly recorded |
| out of scope | no runs over 345 assemblies without approval |

#### `task.prod.tier2_regression` — Tier 2 cross-clade baseline

**Objective.** Run intrinsic assessment (no evidence) on the 12 Tier 2 panel assemblies and freeze the outputs as a regression baseline.

**Priority / status.** P2 · blocked

| | |
|---|---|
| depends on | `task.data.release2_access`, `task.prod.linux_hpc_validation`, `task.prod.batch_runner` |
| decisions | `dec.release2_snapshot`, `dec.heldout_policy` |
| scientific questions | — |
| inputs | `in.genome_fasta`, `in.annotation` |
| development data | `ds.class.cross_clade_panel` |
| data notes | genome and coding annotation of each panel assembly |
| missing inputs | — |
| code to reuse | — |
| modules | — |
| proposed location | — |
| outputs | 12 bundles + checksums |
| tests | rerun reproducibility |
| acceptance | all modules succeed or fail with a recorded reason |
| out of scope | no evidence generation; no policy tuning on validation/test assemblies |

#### `task.prod.tier3_scalability` — Tier 3 release-wide validation

**Objective.** Intrinsic assessment over the whole release once Tier 2 passes, with explicit approval.

**Priority / status.** P3 · blocked

| | |
|---|---|
| depends on | `task.prod.tier2_regression` |
| decisions | — |
| scientific questions | — |
| inputs | — |
| development data | `ds.class.release_wide` |
| data notes | — |
| missing inputs | — |
| code to reuse | — |
| modules | — |
| proposed location | — |
| outputs | release-wide inventory of bundles |
| tests | sampled re-runs identical |
| acceptance | approval recorded before launch |
| out of scope | not before approval |
