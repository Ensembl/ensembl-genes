# Annotation QC — input data

This document says, for every implemented and planned capability:
- which inputs it needs;
- which kinds of development data exist;
- what produced them;
- what is missing.

It describes input **types** and dataset **classes**. It does not list project datasets, storage
locations or data-use assignments; see [§3](#3-project-data-authorised-developers).

The machine-readable versions use stable ids:

| catalogue | one row per |
|---|---|
| [`catalogues/input_requirements.tsv`](catalogues/input_requirements.tsv) | input type (`in.*`) |
| [`catalogues/dataset_inventory.tsv`](catalogues/dataset_inventory.tsv) | public fixture (`ds.synthetic_*`) or generic dataset class (`ds.class.*`), with tier |
| [`catalogues/development_backlog.json`](catalogues/development_backlog.json) → `missing_inputs` | missing input (`MI01`–`MI23`) |

Data-root variables, fixtures and reproduction are covered in [DATA_ACCESS.md](DATA_ACCESS.md).

**Generation is not assessment.** `annotation-qc assess` *reads* files. These are all
**evidence generation**:
- aligning reads;
- running miniprot, DIAMOND or BUSCO;
- assembling transcripts;
- refining UTRs.

They happen outside the assessment, in other pipelines, and their outputs enter through an
evidence manifest. This document names a generator **only where it was identified**. "Not
identified" means nobody located the code or command.

## 1. Inputs by capability

### 1.1 Implemented

| capability (module ids) | required | optional | notes |
|---|---|---|---|
| Intrinsic assessment (`mod.assembly`, `mod.composition`, `mod.validity`, `mod.cds_integrity`, `mod.gaps`) | `in.genome_fasta`, `in.annotation` | `in.seqname_map`; `--analysis-scope`; `--genetic-code-override` | sequence names must match (or be mapped). Stop-codon convention is detected per annotation. Organelle genetic codes must be declared (for example plastid `Pt=11`). |
| Reference agreement (`mod.reference` → `mod.comparator`) | + `in.reference_annotation` | comparator options (`--comparator-arg=…`) | same assembly. Record the comparator policy (evaluation mode, biotypes, stop harmonisation) with every result. |
| Evidence registration (`mod.evidence_registration`) | `in.evidence_manifest` | `in.sequence_digests` | any declared type and format; content is read only for `star_sj` |
| STAR junction support (`mod.ev_star_sj`, `mod.ev_junction_support`) | `in.star_sj` in a manifest | detection limits, `used_to_build` relations, digests | without declared detection limits, features are `assessable_qualified` (qualifier `length_limits_not_declared`) |

**Metadata that changes interpretation** (manifest; see `evidence_spec.json` → `metadata_classes`):
- **STAR detection limits:** `alignIntronMin/Max`, two-pass mode, SJ filters.
- **Library strandedness, and its basis.**
- **Whether the evidence was used to build the annotation.** This decides independence:
  - `circular` when it is confirmed;
  - `unknown` when it is not declared.

  These are two different states: unknown independence is never reported as circular.
- **Sample identity and run accessions.** Identical content in two files is detected by its
  digest.

### 1.2 Planned (backlog task → inputs)

| capability | inputs | development data | missing | generation needed? |
|---|---|---|---|---|
| Miniprot protein-to-genome support (`task.protein.miniprot_design`, `task.protein.miniprot_reader`, `task.protein.miniprot_support`) | `in.miniprot_gff3` (`in.miniprot_paf` second choice), `in.protein_database` | synthetic design example only (`ds.design_examples`) | outputs for any real assembly (MI20); protein set (MI09, `dec.protein_db`) | **yes**, unless genebuild's miniprot outputs are located (genebuild uses miniprot; no outputs found) |
| DIAMOND homology (`task.protein.diamond`) | `in.protein_fasta`, `in.diamond_tsv`, `in.protein_database` | proteins can be derived (`gffread -y`); protein FASTA exist for some predictors (`ds.class.multi_predictor`) | hits for any dataset; DB decision | **yes**. The command builders exist in EAM (`eam-cds-validation`: `build_gffread_command`, `build_diamond_command`) and were **dry-run tested only**. |
| BUSCO / OMArk (`task.protein.busco_omark`) | `in.busco_output`, `in.omark_output` | BUSCO protein-mode outputs (odb10, odb12) for some predictors (`ds.class.multi_predictor`) | BUSCO for the report predictions; any OMArk | no for those predictors (adapter only); generator not identified |
| Long-read transcript models (`task.tx.longread_reader`, `task.tx.longread_support`) | `in.transcript_models_bed12`, `in.transcript_models_gtf` | StringTie3 catalogs and an IsoQuant/StringTie3 cohort (`ds.class.longread_models`) | catalog policy (`dec.longread_source_policy`); pipeline code (MI22) | **no** |
| bigWig coverage (`task.tx.bigwig_coverage`) | `in.bigwig_coverage` | stranded bigWigs for a few regression mammals (`ds.class.short_read_regression`, `ds.class.short_read_undeclared`) | strandedness basis (MI07); any assembly cleared for policy work (MI19) | no for those datasets |
| Short-read assembled transcripts (`task.tx.assembled_transcripts`) | `in.assembled_transcripts_short_read` | none located | genebuild Scallop/StringTie outputs | unknown |
| Junction BED (`task.tx.junction_bed_reader`) | `in.junction_bed` | none | a producer | only if adopted |
| UTR adapter (`task.utr.frozen_export`, `task.utr.adapter`) | `in.utr_qc_export` | UTR product directories (`ds.class.utr_products`) | per-transcript decision table (MI18); export contract (`dec.utr_export_contract`) | no |
| Coding boundary / CDS–UTR overlap (`task.intrinsic.coding_boundary`, `task.intrinsic.cds_utr_overlap`) | `in.genome_fasta`, `in.annotation` | all datasets | — | no |
| ncRNA evidence (`task.ncrna.evidence`) | `in.ncrna_annotation`, `in.ncrna_evidence` | non-coding GTFs from mixed sources (`ds.class.ncrna_annotations`) | raw Rfam/miRMachine outputs | maybe |
| Repeat overlap (`task.repeat.inventory` … `task.repeat.prediction_differences`) | `in.repeat_bigbed` (`in.repeat_bigwig`) | repeat tracks per source (`ds.class.repeat_tracks`) | field layout per source (MI23) | no |

**Annotations are not evidence.** Genome and coding annotation files of a release are inputs to
assess, not support for it.

**Shared origin breaks independence.** When UTR products and long-read catalogs come from the
same long-read data, long-read support of a refined UTR boundary is not independent of the
refinement. Declare it with `used_to_build`.

## 2. Development data tiers

| tier | purpose | dataset ids (`dataset_inventory.tsv`) |
|---|---|---|
| **0** synthetic | expected-value tests; free to tune | `ds.synthetic_assess_mini` and `ds.synthetic_unit` (in Git); `ds.design_examples` (to be committed by the task that needs them) |
| **1** existing regression | byte-level regression of what is implemented | `ds.class.reference_regression`, `ds.class.short_read_regression`, `ds.class.short_read_undeclared`, `ds.class.mammal_comparator_set`, `ds.class.fungi_comparator_set` |
| **2** cross-clade panel | development and policy work on diverse clades | `ds.class.cross_clade_panel`, plus the evidence classes `ds.class.longread_models`, `ds.class.utr_products`, `ds.class.repeat_tracks`, `ds.class.ncrna_annotations` |
| **3** release-wide | scalability; release validation after Tier 2 passes | `ds.class.release_wide`, `ds.class.multi_predictor` |

**Data-use rules come first.** A project annotation release can assign each assembly to a
training, validation or test set.
- Assemblies assigned to validation or test may be used for **regression only**.
- Do not tune thresholds, populations or headline choices on them without explicit project
  agreement (`dec.heldout_policy`).
- Tier 1 datasets were chosen before these assignments existed. Check each one before policy
  work.
- Tier 0 fixtures are always free to use.

**What makes a good Tier 2 panel.** These are the selection criteria, not a list of members:
- clades from mammals to fungi, plants, insects, nematodes and apicomplexa;
- small and large genomes;
- intron-poor and intron-rich genomes;
- repeat-poor and repeat-rich genomes;
- polyploid genomes;
- trans-splicing;
- extreme base composition;
- every evidence type the task needs.

## 3. Project data (authorised developers)

These are held in an **internal data inventory**, outside this repository:
- the named regression datasets and the Tier 2 panel;
- release contents per assembly, file locations and checksums;
- the data-use assignments;
- the staging list;
- the mapping from each backlog task to concrete datasets.

Authorised project developers obtain it, with its access and staging instructions, from the
project leads (`task.data.release2_access`). Everything in this repository works without it:
- the tests and examples use `ds.synthetic_*`;
- the catalogues refer to `ds.class.*`.

## 4. Products of a project annotation release (generic)

A project release typically provides:

| product | form | use in QC |
|---|---|---|
| genome | FASTA (headers may be simplified to chromosome names), with a checksum manifest | `in.genome_fasta` |
| coding annotation | protein-coding genes only; may carry `Ensembl_canonical` and `gene_quality` (high/medium/low) | `in.annotation` / `in.reference_annotation` |
| non-coding annotation | GTF merged from several sources (Ensembl, community, RefSeq, GenBank, WormBase, FlyBase, miRMachine) | `in.ncrna_annotation` |
| repeats | BigBed intervals and BigWig binary coverage per source: dust, TRF, RepeatMasker (several libraries), Red, ENA. Sources are not uniform across assemblies. | `in.repeat_bigbed`, `in.repeat_bigwig` |
| UTR products | EAM `utr_qc` exports: `manifest.json` (format_version 2), `utr_refined.gtf.gz`, README | `in.utr_qc_export` |
| long-read evidence | per-run BAM and StringTie3 GTF; multi-run catalogs (per technology, combined with/without subreads) with `catalog.json` and checksums | `in.transcript_models_gtf`, `in.transcript_models_bed12` |
| dataset split | training/validation/test assignment per assembly | `in.release2_split` (kept outside Git) |

**Lessons from inventorying one release:**
- **Folder names vary between products** for the same assembly. Examples include a strain
  suffix, capitalisation, and `ph-1` vs `ph_1`. Always join on the **versioned assembly
  accession**.
- **Same accession, different files.** A release FASTA or GTF can be byte-different from
  another copy of the same accession: headers are simplified, or the annotation version
  differs. Run the evidence check (sequence digests) before combining evidence with files from
  another source.
- **Different assemblies of one species** can both be present. Never combine evidence across
  them.
- **Check UTR manifests.** The annotation and FASTA checksums in each UTR manifest must equal
  the checksums of the assessed files.
- **Use the release's own checksum manifests** to verify single files. Do not re-hash a whole
  release.

## 5. Generators and upstream tools (identified)

| input | generator | where the code or record is | verified? |
|---|---|---|---|
| STAR SJ of one fungal regression dataset | STAR 2.7.6a, `--twopassMode Basic --alignIntronMax 1000 --outFilterIntronMotifs RemoveNoncanonicalUnannotated`, mates comma-joined, no annotation | recorded in its evidence manifest (`software.parameters`, `detection_limits`) | recorded command, not re-run |
| STAR SJ of the other regression datasets | STAR (parameters not recorded) | — | no (MI08, MI21) |
| long-read catalogs | minimap2/StringTie3 pipeline, with per-batch `pipeline_info` and per-run `versions.yml` | provenance folders only; code repository not identified (MI22) | per-catalog audit, per its README |
| UTR products | EAM `utr_qc` (`refined_gtf.export_refined`) via the batch orchestration `utr_release2_batch_v2` (`ext.utr_release2_batch`) | EAM `experimental/utr_refinement`; the batch code is not yet version-controlled (`task.utr.frozen_export`) | release manifests (output_validation COMPLETE) |
| repeat tracks | Ensembl repeat pipeline; e2020 datafiles `bin/fetch_repeats.pl`, `bin/index_bigbeds.pl` | named in the release repeats README | not re-run |
| `gene_quality` tags | EAM gene confidence rules | `src/ensembl_annotation_gene_confidence` (EAM) | version not recorded |
| DIAMOND / gffread commands | EAM `eam-cds-validation` | EAM `workflows/cds_validation.py` | dry-run tests only |
| BUSCO outputs of some predictors | BUSCO, protein mode, odb10/odb12 | not identified | no |

## 6. Commands verified at handover

**Assessment, with evidence.** This ran on 2026-12-10 with the pinned install, as part of
building the delivered report collection. Paths are placeholders:

```bash
PYTHONSAFEPATH=1 annotation-qc assess --outdir OUT \
  --genome "$QC_DEV_DATA_ROOT/GENOME.fa.bgz" \
  --annotation "$QC_DEV_DATA_ROOT/PREDICTION.gtf" \
  --reference "$QC_DEV_DATA_ROOT/REFERENCE.gff3.bgz" \
  --comparator-arg=--evaluation-mode=protein_coding \
  --comparator-arg=--reference-transcript-biotypes=protein_coding \
  --evidence MANIFEST.json
```

The synthetic equivalent, which anyone can run, is `examples/assess_mini/run_example.sh`
([QUICKSTART.md](QUICKSTART.md)).

**Evidence check, without an annotation.** Its stages are tested by
`tests/annotation_qc/test_assess_example.py`:

```bash
python -m ensembl.genes.annotation_qc.assessment.evidence.cli check --evidence MANIFEST.json --genome GENOME.fa --outdir OUT
```

**Not verified:** no generation command (STAR, minimap2/StringTie3, miniprot, DIAMOND, BUSCO)
was run during the handover.
