# Assessment result bundle (schema 1.1)

Schema 1.1 (Milestone 2.0b) adds optional biological evidence: `evidence/` and
`manifest.evidence`. It is additive: every 1.0 file, column and status is
unchanged, and a run without `--evidence` writes exactly the 1.0 files. Bundles
written as 1.0 remain valid and are read unchanged by the report. See
[Optional evidence (schema 1.1)](#optional-evidence-schema-11).

`annotation-qc assess` writes one directory per run: the **result bundle**. The
bundle is the product; `report.html` is a view of it and can be regenerated at
any time with `annotation-qc report`. Nothing in the bundle depends on a
database, a server or the network.

```
<outdir>/
  manifest.json            identity of the run: inputs, parameters, code, output checksums
  run_info.json            volatile: times, peak memory, host, argv, module errors
  metrics.tsv              every metric row of every module and scope
  metric_definitions.json  the definitions used (M1 spec, conventions, comparator definitions)
  validation.json          input compatibility, conventions, limitations, issue counts
  distributions/<module>.tsv          binned distributions behind the summary statistics
  diagnostics/<module>.tsv.gz         one row per observed issue (structured, never free text only)
  features/<module>.<table>.tsv.gz    per-feature tables (one row per sequence, transcript, gap ...)
  comparisons/pairwise/               the comparator's own bundle (only with --reference)
  comparisons/pairwise.log            comparator stdout/stderr
  evidence/                           registered evidence sources (only with --evidence)
  report.html                         portable report (unless --no-report)
```

The output directory must not exist or be empty: results are never overwritten.
Coordinates in every table are one-based and inclusive.

## Determinism and volatility

`manifest.json` is deterministic: two runs of the same code on the same inputs
and options give byte-identical manifests. Inputs are recorded by base name,
size and SHA-256, never by path. Every file except the volatile ones below is
listed in `manifest.outputs` with its SHA-256, and is byte-identical across
reruns (gzip headers carry no timestamp).

Volatile files, not checksummed in `manifest.outputs`: `manifest.json` itself,
`run_info.json` (times, host, paths), `report.html` (rendered from the bundle;
records its own identity), `comparisons/pairwise.log` and
`comparisons/pairwise/comparison_manifest.json` (the comparator records times and
paths).

## metrics.tsv (`metrics/1.0`)

| column | meaning |
|---|---|
| `module` | `assembly`, `composition`, `validity`, `cds_integrity`, `gaps`, `reference` |
| `metric_id` | from `metric_definitions.json` (`asm.*`, `ann.*`, `utr.*`, `nc.*`, `val.*`, `cds.*`, `gap.*`, `spl.*`; comparator rows `cmp.<comparator id>`) |
| `scope` | `all` (every sequence) or a named analysis scope (`--analysis-scope ID=SEQ,...`) |
| `stratum` | `all`, `class=<biotype class>`, `category=<value>`, `threshold=<bp>`, `side=reference|query` ... |
| `statistic` | `value`, `fraction`, `total`, `n`, `mean`, `median`, `min`, `max` |
| `value` | empty unless `status` is `ok` |
| `numerator`, `denominator` | for fractions (counts) |
| `unit` | `bp`, `genes`, `transcripts`, `issues`, `fraction` ... |
| `status` | see below |
| `reason` | why a status is not `ok` (`missing_input:reference`, `empty_population`, `no_gaps_in_annotation`, `comparator_failed:...`) |
| `definition_version` | `2026-12.2` for M1 metrics (`2026-12.1` before the Milestone 1 closure, see below); the comparator's `2026-10.1` for `cmp.*` |
| `implementation` | `<component>@<first 16 hex of its scheme-3 fingerprint>` |

### Statuses

A zero value never stands in for any of these.

| status | meaning |
|---|---|
| `ok` | value computed (a count of zero is a real zero) |
| `not_available` | an input the metric needs was not supplied or cannot be used (`missing_input:reference`, `missing_input:genome`) |
| `not_applicable` | the metric does not apply to this annotation or population (UTR lengths of a CDS-only file) |
| `undefined` | a ratio with a zero denominator, or statistics of an empty population that could have existed |
| `insufficient_evidence` | inputs present but too little information to decide |
| `failed` | the module raised; `reason` holds the error; other modules are unaffected |
| `not_implemented` | a specified metric that no module emitted (the runner fills these in, so a gap in implementation is visible, never silent) |

## distributions/<module>.tsv (`distributions/1.0`)

`metric_id, scope, stratum, bin_label, bin_start, bin_end, count`. Bins are
half-open `[bin_start, bin_end)`; the bin edges are in
`metric_definitions.json:bins`. Categorical metrics have one row per category
with empty bin edges.

## diagnostics/<module>.tsv.gz (`diagnostics/1.0`)

`module, code, severity, seqid, start, end, strand, gene_id, transcript_id,
feature, value, detail`. Severity is `error`, `warning` or `info`. Codes are
stable identifiers (`overlapping_exons`, `cds_phase_inconsistent`,
`feature_out_of_bounds`, `no_terminal_stop`, `start_codon_not_in_table` ...); the totals per code
are `val.issue_counts` and `validation.json:issue_counts`.

## features/ (`features/1.0`)

| file | one row per |
|---|---|
| `assembly.sequences` | FASTA sequence: length, GC, ACGT, N and other ambiguous bases, invalid characters, lower-case (soft-masked) bases, N runs, contigs |
| `composition.genes`, `composition.transcripts` | gene / transcript: class, class source, counts, lengths |
| `validity.cds_phase` | CDS segment: annotated phase, expected phase, phase state |
| `validity.transcript_issues` | transcript with at least one issue: issue codes |
| `cds_integrity.cds` | coding transcript: biotype, ORF eligibility (`orf_eligible`, `orf_ineligible_reason` = `gene_segment` for IG/TR C, D, J, V genes), frame source, start codon and class, terminal stop, internal stops, ambiguous bases, protein length, `orf_complete` (empty when not ORF-eligible or not assessable at both ends), legacy (`events.py`) columns and the feature branch's start classification (`fb_start_status`, historical comparison only) |
| `gaps.gaps` | transcript exon gap or CDS gap: category, length, frame relation, donor/acceptor, motif, excised sequence (up to `excised_sequence_max_bp`), `excised_is_stop` for every 3 bp CDS-separating gap at a codon boundary (annotated coding introns included since 2026-12.2) |

## metric_definitions.json (`metric_definitions/1.0`)

The M1 metric specification as used by the run: `spec_id`
(`unified-annotation-qc/milestone-1`), `spec_version`, `definition_version`,
`conventions` (counting units, lengths, gaps, stop codons, phase, partial
models, genetic codes, start codons, exceptions, applicability), `bins`,
`biotype_classes` (biotype-classes/1), `representative_policy`, every metric
(`metric_id`, `catalogue_id`, `module`, `name`, `definition`, `population`,
`numerator`, `denominator`, `applicability`, `strata`, `definition_status`,
`resolves`) and the comparator's own 66 definitions (contract 1.0, definition
2026-10.1), unchanged.

All transcripts are assessed by default. A metric that uses one transcript per
gene names its policy (`representative/canonical_tag_then_longest_cds/1`).

## validation.json (`validation/1.0`)

`annotation_format`, `compatibility` (annotation sequences, FASTA sequences,
annotation sequences missing from the FASTA), `seqname_map_applied`,
`genetic_code_policy` (default table and per-sequence overrides),
`stop_codon_convention` (`value` included / excluded / mixed / unknown,
`status` verified / declared / unresolved, `evidence` with decidable,
informative, uninformative (no stop at either position) and minority-convention
counts and shares, the gene segments excluded as not ORF-eligible, and the
threshold), `conventions`,
`limitations` (for example `cds_only_representation`), `parse_diagnostics`,
`cds_not_assessable` (reasons), `issue_counts`, `severity_counts`,
`analysis_scopes`.

## manifest.json

`bundle`, `bundle_schema_version` (`1.1`), `file_schemas`, `spec_id`,
`definition_version`, `software` (package version, Git commit, uncommitted
changes), `bundle_writer` (identity of the runner), `inputs` (genome,
annotation with detected format, reference, seqname map: name, size, SHA-256),
`parameters` (every option that can change a value), `modules` (per module:
status, reason, definition version, scheme-3 implementation identity with the
SHA-256 of every file in its closure, registry status, summary), `outputs`
(SHA-256 and size of every non-volatile file), `volatile_files`, and (1.1)
`evidence`: `{"supplied": false}` without `--evidence`, otherwise the
registration summary described below.

For the reference module, `modules.reference.summary` holds the comparator
command (base names only) and the comparator manifest's contract, definition
version, parameters, selections, scopes, implementation (with its registry
status) and inputs.

## Provenance and implementation identity

Each analytical module has its own **scheme-3** identity
(`annotation_qc_static_closure/3`, `identity.py`): the SHA-256 of every
annotation_qc source file in the static import closure of the module's entry
files, plus the data files it reads (metric spec, biotype classes), plus the
Python version and the versions of the third-party distributions imported. The
fingerprint changes when anything that can change the module's numbers changes,
and only then:

* report templates, `report/render.py`, the CLI and the dashboard are outside
  every analytical closure (the report has its own identity, written in
  `report.html`);
* the comparator module's closure includes `runners/pairwise_compare.py` and the
  comparator package it imports; the comparator also records its own scheme-2
  identity in `comparisons/pairwise/comparison_manifest.json`.

Each identity is looked up in the implementation registry
(`benchmark/implementation_registry.json`): `verified` when the (scheme,
fingerprint) pair is registered with evidence, `current_checkout` when it is
not registered but every listed file equals this checkout, `unverified`
otherwise. Unknown builds are never verified automatically; registration is a
deliberate commit with evidence. Historical manifests keep their schemes (1 and
2) and are never rewritten.

## Definition 2026-12.2 (Milestone 1 closure)

Decisions Q1–Q4 are recorded in `metric_spec.json` (`decisions`, `conventions`):

| decision | effect on definitions |
|---|---|
| Q1 near-cognate starts (table-aware) | a near-cognate codon is a candidate, never a valid start; `fb_start_status` kept for historical comparison |
| Q2 stop convention, threshold 0.95 | populations explicit in `validation.json`; new `val.stop_codon_convention_minority` |
| Q3 `cds_gap_spanning_intron` | retained; named in the `gap.category` definition |
| Q4 biotype-classes/1 | unchanged classes; IG/TR gene segments are coding composition but not ORF-eligible: `cds.orf_complete` and the stop-convention evidence exclude them; new `cds.orf_eligibility` |

Gap observations: corrections that an annotation encodes as introns between
exon records (no attribute marks them) stay `annotated_intron`; the new
`spl.coding_intron_excised_stop_codons`, `excised_is_stop` on coding introns and
the info diagnostic `coding_intron_without_splice_motif` tell them apart from
plausible splice introns. `gap.excised_stop_codons` is unchanged.

GFF3 biotypes are percent-decoded by the assessment model
(`parse_diagnostics.percent_decoded_biotypes`); the comparator parser is unchanged.

## Report truncation

`report.html` embeds at most 2,000 diagnostics per module (most severe first, then
file order) and 500 example rows; gap examples are the first 25 of each
category. Whenever a table is cut, the page shows a notice with the rows
embedded, the total, the selection rule, per-code embedded/total counts for
diagnostics and the bundle file holding every row.

## TSV compatibility

The bundle's TSVs carry their schema in `manifest.file_schemas`. A change that
removes, renames or redefines a column or a status is a new major schema version
(`metrics/2.0`); additions are minor versions. The comparator's own TSVs under
`comparisons/pairwise/` keep the comparator contract (1.0) unchanged, so
existing consumers of comparator results read them as before.

## Optional evidence (schema 1.1)

`annotation-qc assess ... --evidence MANIFEST [--evidence MANIFEST ...]` takes
one or more evidence manifests (`evidence_manifest/1.0`, JSON; schema in
`assessment/data/evidence_manifest.schema.json`, vocabularies, metadata classes,
type/format table and policy in `assessment/data/evidence_spec.json`). The basic
assessment never needs evidence. `python -m
ensembl.genes.annotation_qc.assessment.evidence.cli check --evidence M ...
[--genome G] [--annotation A] [--outdir D]` runs the same loading and
registration without assessing (not an `annotation-qc` subcommand yet: the
top-level `cli.py` belongs to the comparator's registered scheme-2 identity).

**This version registers sources only.** For every source it records file
identity (existence, kind, readability, size, SHA-256 or directory-tree digest,
declared checksum, duplicate content), the declared metadata, missing
interpretation-critical fields, limitation codes, material groups and lineage.
Evidence contents are not read: no record is parsed, no compatibility with the
FASTA or annotation is established from content, and no evidence metric row is
written. A registered source has `processing_state` `registered` and
`usability` `not_determined`; it is never described as verified or usable.

An invalid manifest (structure, unknown fields, type/format combination,
missing `selection.run_id` for a container format, duplicate or reserved ids,
`derived_from` to an unknown source, to itself or in a cycle) stops the run
before anything is written. A source that cannot be registered (missing,
unreadable, wrong kind, checksum mismatch) does not stop the run: it is
recorded with `registration_status` `failed`.

```
evidence/
  sources.tsv                 evidence_sources/1.0       one row per source (annotation-independent)
  checks.tsv                  evidence_checks/1.0        one row per source x check: stage registration | content | assembly;
                                                         result pass | fail | warn | not_declared | not_performed | not_applicable
  relations.tsv               evidence_relations/1.0     per source, relative to THIS annotation: declared relation
                                                         (yes/no/probable/unknown), generation independence, declared identity
  evidence_set.json           evidence_set/1.0           canonical source records, evidence_set_id, material groups, lineage
  evidence_definitions.json   evidence_definitions/1.0   copy of evidence_spec.json (definition 2026-12.e1)
```

Everything in `evidence/` except `relations.tsv` depends only on the manifests,
the source files and (for `checks.tsv`) the assessed FASTA, so it is
byte-identical in bundles of different annotations of the same assembly.
Three identities are kept apart: the assembly (`manifest.evidence.assembly_identity`:
FASTA SHA-256 and a digest of sorted sequence names and lengths), the evidence
set (`evidence_set_id`: SHA-256 of the canonical source records, independent of
paths, annotation and assembly) and the evidence-assessment policy
(`manifest.evidence.policy`: definition version and `policy_id`). Material groups
(shared reads or libraries), lineage (`derived_from`) and independence from
annotation generation (`relations.tsv`) are separate: a source with an unknown
relation is never shown as independent.

The registration code has its own scheme-3 identity (`evidence_registration`,
recorded in `manifest.evidence.registration_implementation`); it and the
evidence data files are also in the bundle writer's closure, and in no M1
module closure.
