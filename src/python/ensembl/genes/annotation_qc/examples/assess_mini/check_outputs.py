"""
Compare the example's key results with expected/ (standard library only).

    python check_outputs.py results            # exit 1 and list differences if any value differs
    python check_outputs.py results --write    # maintainers: rewrite expected/ from results/

expected/metrics.tsv            selected metrics.tsv rows of the four assessment bundles
expected/junction_support.tsv   with_star: summary rows at the 2-unique-read headline, every stratum
expected/junction_features.tsv  with_star: per annotated junction, pooled status and per-source records
expected/observed_junctions.tsv with_star: every observed junction and its coordinate match
"""

import csv
import gzip
import sys
from pathlib import Path

METRICS = {"asm.sequence_n50", "val.sequences_in_fasta", "ann.single_exon_transcripts", "cds.orf_complete",
           "cmp.reference_genes", "cmp.query_genes", "cmp.missed_reference_genes", "cmp.exact_cds_one_to_one_tp",
           "cmp.exact_cds_one_to_one_recall", "cmp.exact_cds_one_to_one_precision"}
BUNDLES = ("annotation_only", "with_reference", "with_star")
JS = "with_star/evidence/junction_support"


def rows(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def collect(results: Path) -> dict[str, list[list[str]]]:
    out = {"metrics": [["bundle", "metric_id", "scope", "stratum", "statistic", "value", "status", "reason"]]}
    for bundle in BUNDLES:
        for r in rows(results / bundle / "metrics.tsv"):
            if r["metric_id"] in METRICS and r["scope"] == "all":
                out["metrics"].append([bundle, r["metric_id"], r["scope"], r["stratum"], r["statistic"],
                                       r["value"], r["status"], r["reason"]])
    cols = ["stratum", "population", "status", "eligible_features", "assessable", "supported_assessable",
            "supported_assessable_fraction", "supported_verified_source", "qualifying_non_assessing_only",
            "qualifying_outside_assessable"]
    out["junction_support"] = [cols] + [[r[c] for c in cols] for r in rows(results / JS / "summary.tsv")
                                        if r["scope"] == "all" and r["variant"] == "unique_reads>=2"]
    cols = ["seqid", "start", "end", "strand", "motif", "populations", "pooled_all_status", "per_source"]
    out["junction_features"] = [cols] + [[r[c] for c in cols] for r in rows(results / JS / "features.tsv.gz")]
    cols = ["seqid", "start", "end", "strand", "motif", "coordinate_match", "annotated_strands", "location_class",
            "max_unique_reads", "sources"]
    out["observed_junctions"] = [cols] + [[r[c] for c in cols] for r in rows(results / JS / "observed_junctions.tsv.gz")]
    return out


def main():
    results = Path(sys.argv[1])
    expected = Path(__file__).resolve().parent / "expected"
    got = collect(results)
    if "--write" in sys.argv:
        expected.mkdir(exist_ok=True)
        for name, table in got.items():
            with open(expected / f"{name}.tsv", "w", newline="") as handle:
                csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(table)
        print(f"wrote {len(got)} tables to {expected}")
        return
    differences = 0
    for name, table in got.items():
        with open(expected / f"{name}.tsv", newline="") as handle:
            want = list(csv.reader(handle, delimiter="\t"))
        if want != table:
            differences += 1
            print(f"DIFFERS: {name}")
            for line in sorted({tuple(x) for x in want} ^ {tuple(x) for x in table}):
                print("   ", "\t".join(line))
        else:
            print(f"ok: {name} ({len(table) - 1} rows)")
    sys.exit(1 if differences else 0)


if __name__ == "__main__":
    main()
