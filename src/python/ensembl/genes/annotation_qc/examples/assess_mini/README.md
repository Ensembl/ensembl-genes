# Assessment example (synthetic, self-contained)

A tiny genome (two sequences, 4 kb), one annotation to assess, a reference annotation and two
STAR `SJ.out.tab` files. Everything here is **synthetic** (not biological evidence) and runs
offline in a few seconds.

| file | content |
|---|---|
| `inputs/genome.fa` | sequences `1` (3,000 bp) and `2` (1,000 bp); every reference CDS is a real ORF; introns are GT…AG |
| `inputs/annotation.gff3` | the annotation assessed: genes O1 (3 exons, + strand), O2 (2 exons, − strand, a different donor from the reference), O3 (1 exon) |
| `inputs/reference.gff3` | optional reference: R1 (= O1), R2 (intron 1201–1300), R3 (= O3), R4 (sequence 2; absent from the annotation) |
| `inputs/star/sample1.SJ.out.tab` | STAR junctions, plain text |
| `inputs/star/sample2.SJ.out.tab.gz` | STAR junctions, gzip (another library and biosample) |
| `inputs/evidence.json` | evidence manifest 1.0: relative paths, genome SHA-256, declared detection limits |
| `make_inputs.py` | rewrites the STAR files and the manifest (the genome and GFF3 files are copies of `../handover_mini/inputs`) |
| `run_example.sh` | the six steps below |
| `check_outputs.py`, `expected/` | the expected key values and the comparison |

```bash
cp -R "$(python -c 'import ensembl.genes.annotation_qc as a, os; print(os.path.dirname(a.__file__))')/examples/assess_mini" /tmp/assess_mini
cd /tmp/assess_mini
bash run_example.sh        # ends with "ok:" for the four expected tables
```

`run_example.sh` runs, in `results/`:

1. `evidence_check/`: the manifest validated and both sources read on the genome (nothing assessed).
2. `annotation_only/`: `annotation-qc assess` with FASTA and GFF3 only. Comparator metrics are
   `not_available` with reason `missing_input:reference`.
3. `with_reference/`: plus `--reference`. 4 reference genes, 3 annotated genes, 2 exact one-to-one
   CDS matches (R1, R3): recall 0.5, precision 0.667; R4 missed.
4. `with_star/`: plus `--evidence` (absolute paths). STAR junction support for the 3 annotated introns:
   * `1:201-300 +` supported by both samples (12 and 5 unique reads);
   * `1:401-500 +` supported by sample2 alone (3 unique reads; sample1 has 1, and reads are never summed);
   * `1:1181-1300 −` (O2's intron) not supported: multimapping reads only;
   * pooled: 2 of 3 assessable introns supported. Observed junctions: 3 exact matches, `1:1201-1300 −`
     (the reference intron) as novel coordinates sharing a splice site, `1:2101-2200 +` novel inside a gene.
5. `with_star_report.html`: the HTML report regenerated from the `with_star` bundle (offline).
6. `check_outputs.py`: the values above compared with `expected/`.

Each bundle has `report.html`, `metrics.tsv` (one row per metric, scope and stratum),
`metric_definitions.json`, `manifest.json` (inputs, policies, implementation identities),
`features/` (per-feature tables) and, with evidence, `evidence/` (see
`docs/annotation_qc/assessment_bundle.md` in the repository).
