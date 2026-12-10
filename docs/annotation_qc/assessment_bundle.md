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
  evidence/                           registered (and, for formats with a reader, read) evidence sources (only with --evidence)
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
[--genome G] [--annotation A] [--outdir D]` runs the same loading,
registration and reading without assessing (not an `annotation-qc` subcommand
yet: the top-level `cli.py` belongs to the comparator's registered scheme-2
identity). Without `--genome` the sources are read but not placed on an
assembly (`processing_state` `read`, `usability` `not_determined`).

**Registration** (every source) records file identity (existence, kind,
readability, size, SHA-256 or directory-tree digest, declared checksum,
duplicate content), the declared metadata, missing interpretation-critical
fields, limitation codes, material groups and lineage. A source that is only
registered has `processing_state` `registered` and `usability`
`not_determined`; it is never described as verified or usable.

**Reading** (definition `2026-12.e2`; formats with a reader: `star_sj` only)
parses and validates each registered source, places every record on the
assessed FASTA and gives it one outcome: `accepted`, `rejected` (invalid line,
duplicate, motif/strand inconsistency, out of bounds, declared sequence differs)
or `unresolved` (sequence not in the FASTA, or no FASTA). Nothing is dropped:
`records_read = records_accepted + records_rejected + records_unresolved`.
No read-count, overhang or other threshold is applied, observations are never
summed or pooled, and **no evidence metric row is written**: `usability`
(`usable`, `usable_with_limitations`, `incompatible`, `unusable`,
`not_determined`) describes the content and its assembly compatibility only,
never support for the annotation. Each source is read in isolation: a reader
error or an unreadable file marks that source `read_failed` and the assessment
continues; M1 values never depend on evidence.

STAR `SJ.out.tab` (`star_sj/1`): all nine columns are kept (`seqname`, `start`,
`end`, `strand_code` 0/1/2 with `strand` `.`/`+`/`-`, `motif_code` and `motif`,
`star_annotated`, `unique_reads`, `multimapping_reads`, `max_overhang`), plus
`intron_length`. Columns 2-3 are held zero-based half-open internally and
written one-based inclusive (so `start`/`end` equal STAR's columns). An
undefined strand stays `.` and is never assigned to both strands. Plain and
gzip/BGZF files are read; bzip2, xz and zstd are refused (`read_failed`).
Duplicates of a junction (seqname, start, end) are never summed: identical
copies keep the lowest line, conflicting copies are all rejected.

Assembly compatibility per source (`assembly_compatibility`, strongest that
holds): `fasta_identity_verified` (declared `assembly.fasta.sha256` is the
assessed FASTA), `sequence_identity_verified` (declared per-sequence MD5 in
`assembly.sequence_digests` match), `sequence_dictionary_compatible` (declared
names and lengths match), `coordinates_compatible` (names found, coordinates in
bounds; **identity not established**), `partial`, `incompatible`,
`not_applicable` (no records), `not_checked` (no FASTA). Evidence sequence names
are mapped with `assembly.seqname_map` (the `--seqname-map` format). A
declaration contradicted by content is kept and flagged, never overridden. The
sample's strain is recorded separately and never used for compatibility.

An invalid manifest (structure, unknown fields, type/format combination,
missing `selection.run_id` for a container format, duplicate or reserved ids,
`derived_from` to an unknown source, to itself or in a cycle) stops the run
before anything is written. A source that cannot be registered (missing,
unreadable, wrong kind, checksum mismatch) does not stop the run: it is
recorded with `registration_status` `failed`.

```
evidence/
  sources.tsv                 evidence_sources/1.1       one row per source (annotation-independent); 1.1 adds records_read,
                                                         records_valid, records_invalid, records_accepted, records_rejected,
                                                         records_unresolved, assembly_compatibility, assembly_identity_basis
  checks.tsv                  evidence_checks/1.0        one row per source x check: stage registration | content | assembly;
                                                         result pass | fail | warn | not_declared | not_performed | not_applicable
  relations.tsv               evidence_relations/1.0     per source, relative to THIS annotation: declared relation
                                                         (yes/no/probable/unknown), generation independence, declared identity
  evidence_set.json           evidence_set/1.0           canonical source records, evidence_set_id, material groups, lineage
  evidence_definitions.json   evidence_definitions/1.0   copy of evidence_spec.json (definition 2026-12.e2)
  source_profiles.tsv         evidence_source_profiles/1.0   per read source: source_id, reader, section, key, value
                                                         (counts, strand / motif distributions, nearest-rank quantiles of
                                                         reads, overhang and intron length, reasons; descriptive only)
  sequence_compatibility.tsv.gz evidence_sequence_compatibility/1.0  per read source x FASTA sequence (and unresolved
                                                         evidence sequence): observations, accepted / rejected / unresolved,
                                                         declared length / MD5 agreement, search_status (observed,
                                                         searched_none_observed, not_searched, unknown_none_observed,
                                                         observed_not_in_assembly); only when a FASTA was supplied
  observations/star_sj.tsv.gz evidence_observations_star_sj/1.0  every valid STAR record: the nine fields, seqid
                                                         (mapped FASTA name), placement, record_status, reason
  observations/star_sj.invalid.tsv evidence_invalid_records/1.0  every invalid line: line, reasons, field count,
                                                         SHA-256 and a 200-character excerpt of the raw line
```

The reader files are written only when a source of that format was read.
`content_sha256` (sources.tsv) is the normalised content identity of a read
source, kept beside the file `sha256`: for STAR, SHA-256 of
`star_sj_canonical/1` and the sorted canonical records (invalid lines by the
SHA-256 of their raw text), independent of compression, line order and line
endings, and recomputable from the observation tables. Two sources whose
files differ but whose `content_sha256` is equal (a plain and a gzip copy) are
flagged with the check and limitation `duplicate_normalised_content`; identical
files are already `duplicate_of` at registration.

Everything in `evidence/` except `relations.tsv` depends only on the manifests,
the source files and (for `checks.tsv`) the assessed FASTA, so it is
byte-identical in bundles of different annotations of the same assembly.
Five identities are kept apart: the source file (`sha256`), its normalised
content (`content_sha256`), the reader implementation (`content_reader`,
`manifest.evidence.reader_implementations`), the assembly (`manifest.evidence.assembly_identity`:
FASTA SHA-256 and a digest of sorted sequence names and lengths), the evidence
set (`evidence_set_id`: SHA-256 of the canonical source records, independent of
paths, annotation and assembly) and the evidence-assessment policy
(`manifest.evidence.policy`: definition version and `policy_id`). Material groups
(shared reads or libraries), lineage (`derived_from`) and independence from
annotation generation (`relations.tsv`) are separate: a source with an unknown
relation is never shown as independent.

The registration code has its own scheme-3 identity (`evidence_registration`,
recorded in `manifest.evidence.registration_implementation`), and so has each
reader (`ev_star_sj`: the reader, `compatibility.py` and `reading.py`, recorded
in `manifest.evidence.reader_implementations` and in sources.tsv
`content_reader`). They and the evidence data files are in the bundle writer's
closure, and in no M1 module closure. `manifest.evidence.reading` holds the
run-level reading counts (sources read, read failures, usability,
compatibility levels, record outcomes).

### Detection limits (`detection_limits/1`)

A source may declare what its alignment could have detected, in
`detection_limits` (manifest schema; every field optional, nothing is
inferred from the observed junctions; `//` marks comments here only):

```
"detection_limits": {
  "version": "detection_limits/1",
  "min_intron_bp": 21, "max_intron_bp": 1000,
  "limits_basis": {"min_intron_bp": "software_default", "max_intron_bp": "run_parameter"},
  "sequences_searched": ["chr1", "chr2"],
  "star": {
    "noncanonical_filter": "RemoveNoncanonicalUnannotated",   // None | RemoveNoncanonical | RemoveNoncanonicalUnannotated | unknown
    "two_pass_mode": "Basic",                                  // None | Basic | unknown
    "junction_database": {"status": "pass1_junctions"},        // none | annotation | junction_list | pass1_junctions | annotation_and_pass1 | unknown
    "sj_output_filters": {"basis": "software_default", "outSJfilterCountUniqueMin": [3, 1, 1, 1], ...}
  }
}
```

`junction_database.status` `annotation` (with `annotation_sha256`) and
`junction_list` (with a path to an `sjdbList`-style file) make membership of the
alignment-time junction database known per feature; `none` makes it known and
empty; `pass1_junctions`, `annotation_and_pass1` and `unknown` leave it unknown.

### STAR junction support (definition `2026-12.j2`, policy `star_junction_support/1`)

When at least one `star_sj` source was read and the M1 gaps table exists, the
annotated junctions are compared with the accepted STAR observations
(`assessment/evidence/support/junctions.py`; its own scheme-3 identity
`ev_junction_support`, separate from the reader; specification
`assessment/data/junction_support.json`). Nothing is written to `metrics.tsv`
and no M1 output changes.

* **Populations** (from `features/gaps`, each reported separately; one feature
  per distinct seqid, start, end, strand): `transcript_intron` (annotated
  introns), `cds_splice_junction` (introns separating CDS), `unresolved_cds_gap`
  (CDS gaps of CDS-only models), `other_cds_discontinuity` (sequence-correction
  candidates and CDS gaps spanning an intron). An annotated intron or CDS gap is
  not assumed to be a biological splice.
* **Matching**: exact coordinates (one-based inclusive) and strand. Per source a
  feature is `qualifying` (unique reads ≥ threshold), `unique_below_threshold`,
  `multimapping_only`, `strand_undefined` (STAR strand 0: coordinate-only, never
  support), `opposite_strand` (recorded; not a contradiction), `no_reads` or
  `not_observed`. Headline: a qualifying observation in the supplied, already
  filtered STAR output, at least 2 unique reads in one observation, with levels 1
  and 5 and an overhang ≥ 12 sensitivity (in the same observation); STAR read
  units are kept. STAR writes a junction outside its alignment-time database when
  it passes `--outSJfilterCountUniqueMin` **or** `--outSJfilterCountTotalMin`
  (alternatives); when both declared minima exceed the lowest reported level the
  source carries `output_filter_above_threshold:<motif>:unique>=U|total>=T`
  (recorded only, not assessability).
* **Assessability** is decided per source from declared search scope, verified
  assembly identity (`fasta_identity_verified` or `sequence_identity_verified`)
  and declared detection limits, before observations are looked at. Reasons
  (`sources.tsv`, `features.tsv.gz` `per_source`, `distributions.tsv`):
  `source_not_eligible:*`, `assembly_identity_not_verified`,
  `search_scope_provenance_unverified`, `sequence_identity_not_verified`,
  `sequence_not_searched`, `outside_declared_intron_length`,
  `noncanonical_filtered`, `noncanonical_unannotated_filtered`,
  `noncanonical_detectability_unknown`, `noncanonical_filter_unknown`,
  `annotated_motif_unknown`; undeclared length limits leave the feature
  assessable with the qualifier `length_limits_not_declared` (variant
  `strict_length` makes it not assessable). Qualifying observations of features
  outside the assessable population are counted as
  `qualifying_outside_assessable`, never as supported.
* **Strata**: every source; `pooled_all` (eligible sources); `pooled_independent`
  (sources with `generation_independence` `independent`; `not_available`
  otherwise); `pooled_all_excluding_flagged` (without `low_content` /
  `provenance_unverified` sources). In a pool a feature is assessable if any
  member can assess it. **Primary support** (`supported_assessable`, the
  fraction's numerator; features `supported`) needs a qualifying observation
  from a member that can itself assess the feature. `supported_verified_source`
  (informative) counts assessable features with a qualifying observation from
  any usable, assembly-verified member; `qualifying_non_assessing_only` those
  whose qualifying observations all come from members that cannot assess them
  (feature status `qualifying_non_assessing_only`). Reads are never summed
  across sources. Probable, circular and unknown relations are not independent.
  Content duplicates (same `content_sha256`) never add distinct sources,
  libraries, material groups or biosamples.
* **Transcripts**: per chain (`transcript_introns`; `unresolved_cds_gaps` for
  CDS-only models) `fully_supported`, `partially_supported`,
  `no_qualifying_support`, `incompletely_assessable` (any junction not
  assessable: never fully supported) or `not_applicable` (no junction).
* **Observed junctions** (every distinct accepted observation of an eligible
  source) are classed by `coordinate_match`: `exact_strand_match`,
  `opposite_strand_coordinate_match` and `undefined_strand_coordinate_match`
  (annotated coordinates, but not an exact annotated match and never a
  contradiction) or `novel_coordinates`. Novel ones get a `location_class`
  (`shares_splice_site` with an annotated transcript intron,
  `within_annotated_gene`, `within_gene_other_strand`,
  `outside_annotated_genes`): candidates for investigation, not missing
  features.

Agreement with observations is not proof of correctness, and no qualifying
support is never evidence that a feature is wrong. Thresholds can be changed
(`--junction-min-unique-reads`, `--junction-unique-read-levels`,
`--junction-overhang-sensitivity`, `--junction-sensitivity-exclude`,
`--junction-undeclared-length-limits`); the resolved policy and its SHA-256 are
in `policy.json` and `manifest.evidence.junction_support`.

```
evidence/junction_support/
  policy.json                    evidence_junction_support_policy/1.0       resolved policy, definition, specification
  sources.tsv                    evidence_junction_support_sources/1.0      per source: eligibility, identity, search scope,
                                                                            declared limits, groups, strata membership
  summary.tsv                    evidence_junction_support_summary/2.0      scope x stratum x population x variant: eligible,
                                                                            assessable, supported / assessable (primary),
                                                                            verified-source, non-assessing-only, outside
  distributions.tsv              evidence_junction_support_distributions/1.0  assessability reasons, observation classes,
                                                                            unique-read bins, coordinate-match and location
                                                                            classes of observed junctions (count / denominator)
  features.tsv.gz                evidence_junction_support_features/2.0     one row per annotated feature, every source
  transcript_summary.tsv         evidence_junction_support_transcript_summary/2.0  class counts per stratum and chain
  transcripts.tsv.gz             evidence_junction_support_transcripts/2.0  one row per transcript and chain
  observed_junctions.tsv.gz      evidence_junction_support_observed_junctions/1.0  every observed junction, coordinate match,
                                                                            location class of novel coordinates
```

If the stage cannot run, `manifest.evidence.junction_support` is
`{"performed": false, "reason": ...}` (no `star_sj` source, reading failed, or
no gaps table) and the other evidence and M1 outputs are unaffected; an error
in the stage is recorded as `evidence_junction_support` in `run_info.json`.
Unavailable strata keep their rows with `status` `not_available` or
`not_eligible` and empty counts (never zero).

Definition `2026-12.j2` (M2.1c) replaces `2026-12.j1` (M2.1b): primary pooled
support from assessing sources (j1 counted any eligible source and reported
`supported_by_assessing_source` beside it), observed junctions by coordinate
match (j1 listed only junctions at no annotated coordinates, as
`unannotated_junctions.tsv.gz`), and the output-filter qualifier treating
STAR's unique and total minima as alternatives. The decisions are recorded in
`junction_support.json` (`decisions`).
