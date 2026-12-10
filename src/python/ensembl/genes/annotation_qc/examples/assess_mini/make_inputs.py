"""
Write the STAR evidence of the SYNTHETIC assessment example (deterministic; run from this folder).

    python make_inputs.py

inputs/genome.fa, inputs/reference.gff3 and inputs/annotation.gff3 are copies of the
handover_mini inputs (annotation.gff3 is its "other" predictor: R1 and R3 exact, R2 with a
different donor, R4 missing). This script writes, from those files only:

inputs/star/sample1.SJ.out.tab       plain STAR SJ.out.tab (nine columns; motif codes from the genome)
inputs/star/sample2.SJ.out.tab.gz    gzip; another library of another biosample
inputs/evidence.json                 evidence manifest 1.0 (relative paths, genome SHA-256,
                                     declared detection limits)

The read counts are invented to exercise the rules: a junction qualifies with >= 2 unique reads
in one observation of one source; reads are never summed across sources. Not biological evidence.
"""

import gzip
import hashlib
import json
from pathlib import Path

MOTIFS = {("GT", "AG"): 1, ("CT", "AC"): 2, ("GC", "AG"): 3, ("CT", "GC"): 4, ("AT", "AC"): 5, ("GT", "AT"): 6}

# seqid, first, last (1-based intron), strand (1 +, 2 -), unique, multimapping, max overhang
SAMPLE1 = [
    ("1", 201, 300, 1, 12, 0, 40),   # R1 intron 1 (annotated in both): qualifies
    ("1", 401, 500, 1, 1, 0, 30),    # R1 intron 2: one unique read only
    ("1", 1201, 1300, 2, 8, 1, 35),  # R2 reference intron; the annotation's O2 intron is 1181-1300
    ("1", 2101, 2200, 1, 3, 0, 30),  # novel junction inside O3/R3 (single-exon models)
]
SAMPLE2 = [
    ("1", 201, 300, 1, 5, 0, 38),    # R1 intron 1 again (another library)
    ("1", 401, 500, 1, 3, 0, 33),    # R1 intron 2: qualifies here (1 + 3 are never summed)
    ("1", 1181, 1300, 2, 0, 2, 25),  # the annotation's O2 intron: multimapping reads only
]


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def sj_lines(records, genome) -> str:
    out = []
    for seqid, first, last, strand, unique, multi, overhang in records:
        seq = genome[seqid]
        motif = MOTIFS.get((seq[first - 1:first + 1], seq[last - 2:last]), 0)
        out.append(f"{seqid}\t{first}\t{last}\t{strand}\t{motif}\t0\t{unique}\t{multi}\t{overhang}")
    return "\n".join(out) + "\n"


def main():
    inputs = Path("inputs")
    genome = read_fasta(inputs / "genome.fa")
    (inputs / "star").mkdir(exist_ok=True)
    (inputs / "star/sample1.SJ.out.tab").write_text(sj_lines(SAMPLE1, genome))
    (inputs / "star/sample2.SJ.out.tab.gz").write_bytes(gzip.compress(sj_lines(SAMPLE2, genome).encode(), mtime=0))
    assembly = {"accession": "SYN1-example",
                "fasta": {"name": "genome.fa", "sha256": hashlib.sha256((inputs / "genome.fa").read_bytes()).hexdigest()}}
    limits = {"version": "detection_limits/1", "min_intron_bp": 21, "max_intron_bp": 500000,
              "limits_basis": {"min_intron_bp": "software_default", "max_intron_bp": "run_parameter"},
              "star": {"noncanonical_filter": "None", "two_pass_mode": "None",
                       "junction_database": {"status": "none"}}}
    sources = [
        {"id": "sample1", "path": "star/sample1.SJ.out.tab", "assembly": assembly, "detection_limits": limits,
         "sample": {"run_accession": "SYNR1", "library_id": "SYNL1", "biosample": "SYNS1", "tissue": "liver"}},
        {"id": "sample2", "path": "star/sample2.SJ.out.tab.gz", "assembly": assembly, "detection_limits": limits,
         "sample": {"run_accession": "SYNR2", "library_id": "SYNL2", "biosample": "SYNS2", "tissue": "brain"}},
    ]
    manifest = {
        "evidence_manifest": "1.0",
        "description": "SYNTHETIC assessment example: two STAR SJ.out.tab files on the example genome (not biological evidence).",
        "defaults": {"type": "splice_junctions", "format": "star_sj",
                     "library": {"technology": "illumina", "layout": "paired", "strandedness": "unknown"},
                     "software": {"name": "STAR", "version": "synthetic"},
                     "generation": {"default_relation": "no"},
                     "provenance": {"status": "recorded", "recorded_in": "make_inputs.py"},
                     "limitations": ["synthetic"]},
        "sources": sources,
    }
    (inputs / "evidence.json").write_text(json.dumps(manifest, indent=1) + "\n")


if __name__ == "__main__":
    main()
