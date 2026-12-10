"""M2.1b: STAR junction support assessment, against hand-derived expected values.

The genome and annotation are built here so that every annotated intron has a known motif;
the STAR files are written so that each feature exercises one rule (see FEATURES / SOURCES).
"""

import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.assessment import components, contract, runner
from ensembl.genes.annotation_qc.assessment.evidence.support import junctions

# -- genome: canonical (GT-AG / CT-AC) or non-canonical motifs exactly where the introns are --
INTRONS_PLUS = [("chrA", 201, 300), ("chrA", 401, 500), ("chrA", 2101, 2200), ("chrA", 2301, 2400),
                ("chrA", 3101, 3200), ("chrB", 201, 1300)]
INTRONS_MINUS = [("chrA", 1101, 1200)]
NONCANONICAL_PLUS = [("chrA", 601, 700)]


def _genome() -> dict[str, str]:
    seqs = {"chrA": list("C" * 5000), "chrB": list("C" * 2000)}
    for seq, s, e in INTRONS_PLUS:
        seqs[seq][s - 1:s + 1], seqs[seq][e - 2:e] = "GT", "AG"
    for seq, s, e in INTRONS_MINUS:
        seqs[seq][s - 1:s + 1], seqs[seq][e - 2:e] = "CT", "AC"
    for seq, s, e in NONCANONICAL_PLUS:
        seqs[seq][s - 1:s + 1], seqs[seq][e - 2:e] = "AA", "TT"
    return {k: "".join(v) for k, v in seqs.items()}


def _gff3() -> str:
    rows = ["##gff-version 3"]

    def gene(gid, seq, strand, transcripts):
        lo = min(s for t in transcripts for s, _ in t[2])
        hi = max(e for t in transcripts for _, e in t[2])
        rows.append(f"{seq}\tt\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID={gid};biotype=protein_coding")
        for tid, kind, exons, coding in transcripts:
            tlo, thi = min(s for s, _ in exons), max(e for _, e in exons)
            biotype = "protein_coding" if coding else "lncRNA"
            rows.append(f"{seq}\tt\t{'mRNA' if coding else 'lnc_RNA'}\t{tlo}\t{thi}\t.\t{strand}\t.\t"
                        f"ID={tid};Parent={gid};biotype={biotype}")
            for s, e in exons:
                if kind == "full":
                    rows.append(f"{seq}\tt\texon\t{s}\t{e}\t.\t{strand}\t.\tParent={tid}")
                if coding:
                    rows.append(f"{seq}\tt\tCDS\t{s}\t{e}\t.\t{strand}\t0\tParent={tid}")

    gene("g1", "chrA", "+", [("t1", "full", [(101, 200), (301, 400), (501, 600), (701, 800)], True),
                             ("t2", "full", [(101, 200), (301, 400)], True)])
    gene("g2", "chrA", "-", [("t3", "full", [(1001, 1100), (1201, 1300)], True)])
    gene("g3", "chrA", "+", [("t4", "full", [(1501, 1700)], True)])
    gene("g4", "chrA", "+", [("t5", "full", [(2001, 2100), (2201, 2300), (2401, 2500)], False)])
    gene("g5", "chrB", "+", [("t6", "full", [(101, 200), (1301, 1400)], True)])
    gene("g6", "chrA", "+", [("t7", "cds_only", [(3001, 3100), (3201, 3300)], True)])
    return "\n".join(rows) + "\n"


# features (seqid, start, end, strand) and what each source reports there
F1, F2, F3, F4 = ("chrA", 201, 300, "+"), ("chrA", 401, 500, "+"), ("chrA", 601, 700, "+"), ("chrA", 1101, 1200, "-")
F5, F6, F7, F8 = ("chrA", 2101, 2200, "+"), ("chrA", 2301, 2400, "+"), ("chrB", 201, 1300, "+"), ("chrA", 3101, 3200, "+")

A_LINES = [  # seqname first last strand motif annotated unique multi overhang
    "chrA\t201\t300\t1\t1\t0\t2\t0\t20",    # F1 qualifies at exactly 2
    "chrA\t401\t500\t1\t1\t0\t1\t3\t30",    # F2 one unique read
    "chrA\t601\t700\t0\t0\t0\t9\t0\t40",    # F3 undefined strand: coordinate-only
    "chrA\t1101\t1200\t1\t1\t0\t6\t0\t25",  # F4 (- strand feature) observed on +
    "chrA\t2101\t2200\t1\t1\t0\t0\t5\t30",  # F5 multimapping only
    "chrA\t2301\t2400\t1\t1\t0\t5\t0\t10",  # F6 exactly 5 unique, overhang 10 < 12
    "chrB\t201\t1300\t1\t1\t0\t8\t0\t50",   # F7 longer than A's declared max (1000)
    "chrA\t3101\t3200\t1\t1\t0\t3\t0\t40",  # F8 unresolved CDS gap of the CDS-only model
    "chrA\t201\t350\t1\t1\t0\t4\t0\t30",    # unannotated, shares the donor of F1
    "chrA\t1121\t1180\t2\t2\t0\t2\t0\t30",  # unannotated, inside g2 on its strand
    "chrA\t4001\t4100\t1\t1\t0\t3\t0\t30",  # unannotated, outside genes
]
B_LINES = [
    "chrA\t401\t500\t1\t1\t0\t1\t0\t30",    # F2: 1 + 1 unique in two sources is never 2
    "chrA\t601\t700\t1\t0\t0\t4\t0\t40",    # F3 same strand, non-canonical; B does not filter
    "chrA\t2101\t2200\t1\t1\t0\t2\t0\t30",  # F5 qualifies in B
    "chrB\t201\t1300\t1\t1\t0\t3\t0\t50",   # F7 inside B's max (2000)
]
D_LINES = [
    "chrA\t1101\t1200\t2\t2\t0\t3\t0\t30",  # F4 same strand, but D cannot assess (provenance)
    "chrA\t2301\t2400\t1\t1\t0\t7\t0\t40",  # F6
]
E_LINES = ["chrA\t201\t300\t1\t1\t0\t9\t0\t40"]  # F1, coordinates-only source

LIMITS_A = {"version": "detection_limits/1", "min_intron_bp": 21, "max_intron_bp": 1000,
            "limits_basis": {"min_intron_bp": "software_default", "max_intron_bp": "run_parameter"},
            "star": {"noncanonical_filter": "RemoveNoncanonicalUnannotated", "two_pass_mode": "Basic",
                     "junction_database": {"status": "pass1_junctions"},
                     "sj_output_filters": {"basis": "software_default", "outSJfilterCountUniqueMin": [3, 1, 1, 1]}}}
LIMITS_B = {"version": "detection_limits/1", "min_intron_bp": 21, "max_intron_bp": 2000,
            "star": {"noncanonical_filter": "None", "junction_database": {"status": "none"}}}


def _write(path: Path, text) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text if isinstance(text, bytes) else text.encode())
    return path


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    d = tmp_path_factory.mktemp("js")
    fasta = _write(d / "g.fa", "".join(f">{k}\n{v}\n" for k, v in _genome().items()))
    gff = _write(d / "a.gff3", _gff3())
    sha = hashlib.sha256(fasta.read_bytes()).hexdigest()
    _write(d / "A.tab", "\n".join(A_LINES) + "\n")
    _write(d / "C.tab.gz", gzip.compress(("\n".join(reversed(A_LINES)) + "\n").encode(), mtime=0))
    _write(d / "B.tab", "\n".join(B_LINES) + "\n")
    _write(d / "D.tab", "\n".join(D_LINES) + "\n")
    _write(d / "E.tab", "\n".join(E_LINES) + "\n")
    _write(d / "F.tab", "")
    asm = {"accession": "SYN", "fasta": {"name": "g.fa", "sha256": sha}}
    sources = [
        {"id": "A", "path": "A.tab", "assembly": asm, "detection_limits": LIMITS_A,
         "sample": {"run_accession": "R1", "library_id": "L1", "biosample": "S1"}},
        {"id": "B", "path": "B.tab", "assembly": asm, "detection_limits": LIMITS_B,
         "sample": {"run_accession": "R2", "library_id": "L1", "biosample": "S1"}, "generation": {"default_relation": "yes"}},
        {"id": "C", "path": "C.tab.gz", "assembly": asm, "detection_limits": LIMITS_A,
         "sample": {"run_accession": "R3", "library_id": "L9", "biosample": "S9"}},
        {"id": "D", "path": "D.tab", "assembly": asm, "detection_limits": LIMITS_A,
         "sample": {"run_accession": "R4", "library_id": "L4", "biosample": "S1"},
         "limitations": ["low_content", "provenance_unverified"]},
        {"id": "E", "path": "E.tab", "sample": {"run_accession": "R5"}},
        {"id": "F", "path": "F.tab", "assembly": asm, "sample": {"run_accession": "R6"}},
    ]
    for s in sources:
        s.update(type="splice_junctions", format="star_sj")
    manifest = _write(d / "m.json", json.dumps({
        "evidence_manifest": "1.0", "sources": sources,
        "defaults": {"generation": {"default_relation": "no"}, "provenance": {"status": "recorded"}}}))
    return {"dir": d, "fasta": fasta, "gff": gff, "manifest": manifest}


def _run(inputs, name, **policy) -> Path:
    out = inputs["dir"] / name
    runner.run(runner.Options(genome=str(inputs["fasta"]), annotation=str(inputs["gff"]), outdir=str(out),
                              evidence_manifests=[str(inputs["manifest"])], junction_policy=policy))
    return out


@pytest.fixture(scope="module")
def bundle(inputs):
    return _run(inputs, "b1")


def _table(bundle, name):
    return contract.read_tsv(bundle / "evidence" / "junction_support" / name)


def _features(bundle):
    t = _table(bundle, "features.tsv.gz")
    t["start"], t["end"] = t["start"].astype(int), t["end"].astype(int)
    return {tuple(r[k] for k in ("seqid", "start", "end", "strand")): r for _, r in t.iterrows()}


def _per_source(row) -> dict:
    out = {}
    for part in row["per_source"].split(";"):
        sid, cls, unique, assess = part.split(":", 3)
        out[sid] = (cls, int(unique), assess)
    return out


def _summary(bundle, stratum, population="transcript_intron", variant="unique_reads>=2", scope="all"):
    t = _table(bundle, "summary.tsv")
    r = t[(t["scope"] == scope) & (t["stratum"] == stratum) & (t["population"] == population)
          & (t["variant"] == variant)]
    assert len(r) == 1
    return r.iloc[0]


# -- features and populations ---------------------------------------------------------------


def test_populations_from_the_m1_gaps_table(bundle):
    feats = _features(bundle)
    assert set(feats) == {F1, F2, F3, F4, F5, F6, F7, F8}
    assert feats[F3]["motif"] == "other" and feats[F3]["motif_class"] == "non_canonical"
    assert feats[F4]["motif"] == "GT-AG"  # transcript orientation of CT..AC on the minus strand
    pops = {k: set(v["populations"].split(";")) for k, v in feats.items()}
    assert pops[F1] == {"transcript_intron", "cds_splice_junction"} and feats[F1]["n_transcripts"] == "2"
    assert pops[F5] == {"transcript_intron"}  # non-coding transcript: not a CDS splice junction
    assert pops[F8] == {"unresolved_cds_gap"}
    s = _summary(bundle, "pooled_all")
    assert int(s["eligible_features"]) == 7
    assert int(_summary(bundle, "pooled_all", "cds_splice_junction")["eligible_features"]) == 5
    assert int(_summary(bundle, "pooled_all", "unresolved_cds_gap")["eligible_features"]) == 1


# -- matching, strands, thresholds ----------------------------------------------------------


def test_exact_coordinates_strand_classes_and_threshold_boundaries(bundle):
    feats = _features(bundle)
    a = {k: _per_source(v)["A"] for k, v in feats.items()}
    assert a[F1] == ("qualifying", 2, "A")  # exactly the headline threshold
    assert a[F2][:2] == ("unique_below_threshold", 1)
    assert a[F3] == ("strand_undefined", 0, "noncanonical_detectability_unknown")
    assert a[F4][0] == "opposite_strand" and a[F4][2] == "A"  # recorded, not a contradiction
    assert a[F5][:2] == ("multimapping_only", 0)
    assert a[F7] == ("qualifying", 8, "outside_declared_intron_length")
    f = feats
    assert f[F2]["qualifies_unique>=1"] == "true" and f[F2]["qualifies_unique>=2"] == "false"
    assert f[F1]["qualifies_unique>=5"] == "true"  # any eligible source: E has 9 unique reads (A has 2)
    assert f[F1]["supported_unique>=5"] == "false"  # primary: E (coordinates only) cannot assess F1
    assert f[F6]["qualifies_unique>=5"] == "true" and f[F6]["supported_unique>=5"] == "true"


def test_per_source_counts_by_variant(bundle):
    # A, transcript introns: assessable F1 F2 F4 F5 F6 (F3 non-canonical unknown, F7 too long)
    expect = {"unique_reads>=1": (5, 3, 1), "unique_reads>=2": (5, 2, 1), "unique_reads>=5": (5, 1, 1),
              "overhang>=12": (5, 1, 1), "strict_length": (5, 2, 1)}
    for variant, (assessable, supported, outside) in expect.items():
        r = _summary(bundle, "A", variant=variant)
        assert (int(r["assessable"]), int(r["supported_assessable"]), int(r["qualifying_outside_assessable"])) == \
            (assessable, supported, outside), variant
        assert int(r["supported_assessable"]) + int(r["assessable"]) - int(r["supported_assessable"]) == assessable
    r = _summary(bundle, "A")
    assert r["supported_assessable_fraction"] == "0.4" and r["headline"] == "true"


def test_undefined_strand_is_never_strand_specific_support(bundle):
    feats = _features(bundle)
    # F3: A has 9 unique reads but strand '.'; only B's same-strand observation qualifies
    assert _per_source(feats[F3])["A"][0] == "strand_undefined"
    assert feats[F3]["qualifying_sources"] == "B"
    assert feats[F3]["pooled_independent_status"] == "not_assessable"  # B is circular: excluded there


def test_pooling_never_sums_reads(bundle):
    feats = _features(bundle)
    assert _per_source(feats[F2])["A"][1] == 1 and _per_source(feats[F2])["B"][1] == 1
    assert feats[F2]["pooled_all_status"] == "no_qualifying_support"  # 1 + 1 is not 2
    assert feats[F2]["qualifies_unique>=1"] == "true"
    assert feats[F5]["pooled_all_status"] == "supported" and feats[F5]["qualifying_sources"] == "B"


def test_detection_limits_and_noncanonical_filtering(bundle):
    feats = _features(bundle)
    # F7 (1,100 bp): outside A's max 1000, inside B's 2000
    assert _per_source(feats[F7])["B"] == ("qualifying", 3, "A")
    assert feats[F7]["pooled_all_status"] == "supported"
    assert feats[F7]["pooled_independent_status"] == "qualifying_outside_assessable"
    # F3 non-canonical: RemoveNoncanonicalUnannotated with pass-1 database -> unknown; filter None -> assessable
    assert _per_source(feats[F3])["B"] == ("qualifying", 4, "A")


@pytest.mark.parametrize("star, reason", [
    ({"noncanonical_filter": "RemoveNoncanonical"}, "noncanonical_filtered"),
    ({"noncanonical_filter": "RemoveNoncanonicalUnannotated", "junction_database": {"status": "none"}},
     "noncanonical_unannotated_filtered"),
    ({"noncanonical_filter": "RemoveNoncanonicalUnannotated", "junction_database": {"status": "unknown"}},
     "noncanonical_detectability_unknown"),
    ({}, "noncanonical_filter_unknown"),
    ({"noncanonical_filter": "None"}, "A"),
    ({"noncanonical_filter": "RemoveNoncanonicalUnannotated",
      "junction_database": {"status": "annotation", "annotation_sha256": "ANNOTATION"}}, "A"),
    ({"noncanonical_filter": "RemoveNoncanonicalUnannotated",
      "junction_database": {"status": "junction_list", "junction_list": "sjdb.tab"}}, "A"),
], ids=["remove", "unannotated_no_db", "unannotated_unknown", "not_declared", "none", "annotation_db", "list"])
def test_noncanonical_rules(inputs, tmp_path, star, reason):
    d = inputs["dir"]
    sha = hashlib.sha256(inputs["gff"].read_bytes()).hexdigest()
    star = json.loads(json.dumps(star).replace("ANNOTATION", sha))
    _write(tmp_path / "sjdb.tab", "chrA\t601\t700\t+\n")
    _write(tmp_path / "A.tab", (d / "A.tab").read_bytes())
    limits = {"min_intron_bp": 21, "max_intron_bp": 1000, "star": star}
    src = {"id": "A", "type": "splice_junctions", "format": "star_sj", "path": "A.tab", "detection_limits": limits,
           "assembly": {"fasta": {"name": "g.fa", "sha256": hashlib.sha256(inputs["fasta"].read_bytes()).hexdigest()}},
           "provenance": {"status": "recorded"}}
    m = _write(tmp_path / "m.json", json.dumps({"evidence_manifest": "1.0", "sources": [src]}))
    out = tmp_path / "out"
    runner.run(runner.Options(genome=str(inputs["fasta"]), annotation=str(inputs["gff"]), outdir=str(out),
                              evidence_manifests=[str(m)]))
    assert _per_source(_features(out)[F3])["A"][2] == reason
    assert _per_source(_features(out)[F1])["A"][2] == "A"  # canonical introns are unaffected


def test_undeclared_length_limits_are_qualified_and_strict_variant(inputs, tmp_path):
    d = inputs["dir"]
    _write(tmp_path / "A.tab", (d / "A.tab").read_bytes())
    src = {"id": "A", "type": "splice_junctions", "format": "star_sj", "path": "A.tab",
           "detection_limits": {"star": {"noncanonical_filter": "None"}},
           "assembly": {"fasta": {"name": "g.fa", "sha256": hashlib.sha256(inputs["fasta"].read_bytes()).hexdigest()}},
           "provenance": {"status": "recorded"}}
    m = _write(tmp_path / "m.json", json.dumps({"evidence_manifest": "1.0", "sources": [src]}))
    out = tmp_path / "out"
    runner.run(runner.Options(genome=str(inputs["fasta"]), annotation=str(inputs["gff"]), outdir=str(out),
                              evidence_manifests=[str(m)]))
    head, strict = _summary(out, "A"), _summary(out, "A", variant="strict_length")
    assert int(head["assessable"]) == 7 and "length_limits_not_declared" in head["qualifiers"]
    assert int(strict["assessable"]) == 0 and int(strict["qualifying_outside_assessable"]) == 3  # F1 F6 F7
    reasons = _table(out, "distributions.tsv")
    assert not ((reasons["variable"] == "assessability") & (reasons["value"] == "intron_length_limits_not_declared")).any()


# -- sources: eligibility, scope, duplicates, shared libraries ---------------------------------


def test_assessability_does_not_depend_on_observation(bundle):
    feats = _features(bundle)
    # D observes F4 on its strand but its scope is not established (provenance_unverified):
    # the observation is reported outside the assessable population, never makes F4 assessable for D
    assert _per_source(feats[F4])["D"] == ("qualifying", 3, "search_scope_provenance_unverified")
    # E (coordinates only) observes F1: not assessable for E
    assert _per_source(feats[F1])["E"] == ("qualifying", 9, "assembly_identity_not_verified")
    # every feature has the same assessability for A, observed or not (F8 is not observed by B)
    assert _per_source(feats[F8])["B"] == ("not_observed", 0, "A")
    d = _summary(bundle, "D")
    assert int(d["assessable"]) == 0 and int(d["qualifying_outside_assessable"]) == 2


def test_primary_pooled_support_needs_a_source_that_can_assess_the_feature(bundle):
    feats = _features(bundle)
    # F4: assessable through A (opposite-strand observation there); qualifies only in D, which is assembly-verified
    # but cannot assess (provenance-unverified scope): informative, not primary support
    assert feats[F4]["pooled_all_status"] == "qualifying_non_assessing_only"
    assert feats[F4]["qualifying_sources"] == "D" and pd.isna(feats[F4]["qualifying_assessing_sources"])
    assert feats[F4]["excluding_flagged_status"] == "no_qualifying_support"
    # F7: A qualifies but cannot assess (too long for A), B can and qualifies: supported, by B
    assert feats[F7]["pooled_all_status"] == "supported" and feats[F7]["qualifying_assessing_sources"] == "B"
    r = _summary(bundle, "pooled_all")
    # assessable all 7; primary F1 F3 F5 F6 F7; verified-source F1 F3 F4 F5 F6 F7 (E is coordinates only)
    assert (int(r["assessable"]), int(r["supported_assessable"]), int(r["supported_verified_source"]),
            int(r["qualifying_non_assessing_only"]), int(r["qualifying_outside_assessable"])) == (7, 5, 6, 1, 0)
    assert r["supported_assessable_fraction"] == str(round(5 / 7, 6))
    ind = _summary(bundle, "pooled_independent")  # A C D E: A assesses F1 F2 F4 F5 F6
    assert (int(ind["assessable"]), int(ind["supported_assessable"]), int(ind["supported_verified_source"]),
            int(ind["qualifying_non_assessing_only"]), int(ind["qualifying_outside_assessable"])) == (5, 2, 3, 1, 1)
    x = _summary(bundle, "pooled_all_excluding_flagged")
    assert int(x["supported_assessable"]) == 5 and int(x["supported_verified_source"]) == 5
    assert x["status_reason"] == "excluded: D"
    a = _summary(bundle, "A")  # a single source can only support what it assesses
    assert int(a["supported_assessable"]) == 2 and int(a["qualifying_non_assessing_only"]) == 0


def test_duplicates_and_shared_libraries_do_not_increase_counts(bundle):
    feats = _features(bundle)
    f1 = feats[F1]
    assert f1["qualifying_sources"] == "A;C;E"
    assert f1["n_content_groups"] == "2"  # A and its gzip copy C count once
    assert f1["n_libraries"] == "1" and f1["n_sources_library_unknown"] == "1"  # C's metadata not counted twice
    # A and B share library L1: F5 qualifies only in B; F2 (A and B) is one library
    src = _table(bundle, "sources.tsv").set_index("source_id")
    assert src.loc["C", "content_group"] == "A"
    assert src.loc["A", "material_group"] == src.loc["B", "material_group"]  # shared library_id
    assert src.loc["D", "material_group"] != src.loc["A", "material_group"]  # same biosample: not merged


def test_failed_empty_and_independent_strata(bundle):
    src = _table(bundle, "sources.tsv").set_index("source_id")
    assert src.loc["F", "eligible"] == "false" and src.loc["F", "eligibility_reason"].startswith("usability:unusable")
    f = _summary(bundle, "F")
    assert f["status"] == "not_eligible" and pd.isna(f["assessable"])  # explicit missing state, not zero
    ind = _summary(bundle, "pooled_independent")
    assert ind["status"] == "ok" and ind["sources"] == "A;C;D;E"  # B is circular


def test_transcript_classes(bundle):
    tx = _table(bundle, "transcripts.tsv.gz")
    cls = {(r.transcript_id, r.chain): (r.pooled_all_class, r.pooled_independent_class) for r in tx.itertuples()}
    assert cls[("t1", "transcript_introns")] == ("partially_supported", "incompletely_assessable")
    assert cls[("t2", "transcript_introns")][0] == "fully_supported"
    assert cls[("t3", "transcript_introns")][0] == "no_qualifying_support"  # F4 only via the non-assessing D
    assert cls[("t4", "transcript_introns")] == ("not_applicable", "not_applicable")  # single exon
    assert cls[("t5", "transcript_introns")] == ("fully_supported", "partially_supported")
    assert cls[("t6", "transcript_introns")] == ("fully_supported", "incompletely_assessable")
    assert cls[("t7", "unresolved_cds_gaps")][0] == "fully_supported"
    assert ("t1", "unresolved_cds_gaps") not in cls  # chain only for CDS-only models
    s = _table(bundle, "transcript_summary.tsv")
    row = s[(s["scope"] == "all") & (s["stratum"] == "pooled_all") & (s["chain"] == "transcript_introns")
            & (s["class"] == "fully_supported")].iloc[0]
    assert (row["transcripts"], row["denominator"]) == ("3", "5")  # t2 t5 t6 of t1 t2 t3 t5 t6 (multi-exon)


def test_observed_junctions_by_coordinate_match(bundle):
    u = _table(bundle, "observed_junctions.tsv.gz")
    got = {(r["seqid"], int(r["start"]), int(r["end"]), r["strand"]): r for _, r in u.iterrows()}
    match = {k: r["coordinate_match"] for k, r in got.items()}
    assert {k for k, v in match.items() if v == "exact_strand_match"} == {F1, F2, F3, F4, F5, F6, F7, F8}
    assert match[("chrA", 601, 700, ".")] == "undefined_strand_coordinate_match"  # A at F3, strand 0
    assert match[("chrA", 1101, 1200, "+")] == "opposite_strand_coordinate_match"  # A at F4 (a - feature)
    assert got[("chrA", 1101, 1200, "+")]["annotated_strands"] == "-"
    novel = {k for k, v in match.items() if v == "novel_coordinates"}
    assert novel == {("chrA", 201, 350, "+"), ("chrA", 1121, 1180, "-"), ("chrA", 4001, 4100, "+")}
    assert got[("chrA", 201, 350, "+")]["location_class"] == "shares_splice_site"
    assert got[("chrA", 1121, 1180, "-")]["location_class"] == "within_annotated_gene"
    assert got[("chrA", 4001, 4100, "+")]["location_class"] == "outside_annotated_genes"
    assert all(got[k]["location_class"] == "" or pd.isna(got[k]["location_class"]) for k in got if k not in novel)
    assert got[("chrA", 201, 350, "+")]["n_content_groups"] == "1"  # A and its copy C
    d = _table(bundle, "distributions.tsv")
    cm = d[(d["scope"] == "all") & (d["variable"] == "coordinate_match")].set_index("value")
    assert cm["count"].to_dict() == {"exact_strand_match": "8", "novel_coordinates": "3",
                                     "opposite_strand_coordinate_match": "1", "undefined_strand_coordinate_match": "1"}
    assert set(cm["denominator"]) == {"13"}
    # opposite / undefined strand observations never make a feature supported or contradicted
    feats = _features(bundle)
    assert _per_source(feats[F4])["A"][0] == "opposite_strand" and feats[F4]["pooled_all_status"] != "supported"


@pytest.mark.parametrize("filters, qualifier", [
    ({"outSJfilterCountUniqueMin": [3, 1, 1, 1]}, "output_filter_above_threshold:non_canonical:unique>=3|total>=unknown"),
    ({"outSJfilterCountUniqueMin": [3, 1, 1, 1], "outSJfilterCountTotalMin": [3, 1, 1, 1]},
     "output_filter_above_threshold:non_canonical:unique>=3|total>=3"),
    ({"outSJfilterCountUniqueMin": [3, 1, 1, 1], "outSJfilterCountTotalMin": [1, 1, 1, 1]}, None),  # alternatives
    ({"outSJfilterCountUniqueMin": [1, 1, 1, 1], "outSJfilterCountTotalMin": [3, 3, 3, 3]}, None),
], ids=["unique_only", "both_above", "total_permits", "unique_permits"])
def test_output_filters_are_alternatives(inputs, tmp_path, filters, qualifier):
    _write(tmp_path / "A.tab", (inputs["dir"] / "A.tab").read_bytes())
    src = {"id": "A", "type": "splice_junctions", "format": "star_sj", "path": "A.tab",
           "detection_limits": {"min_intron_bp": 21, "max_intron_bp": 1000,
                                "star": {"noncanonical_filter": "None", "sj_output_filters": filters}},
           "assembly": {"fasta": {"name": "g.fa", "sha256": hashlib.sha256(inputs["fasta"].read_bytes()).hexdigest()}},
           "provenance": {"status": "recorded"}}
    m = _write(tmp_path / "m.json", json.dumps({"evidence_manifest": "1.0", "sources": [src]}))
    out = tmp_path / "out"
    runner.run(runner.Options(genome=str(inputs["fasta"]), annotation=str(inputs["gff"]), outdir=str(out),
                              evidence_manifests=[str(m)]))
    q = _table(out, "sources.tsv").set_index("source_id").loc["A", "qualifiers"]
    q = [] if pd.isna(q) or q == "" else q.split(";")
    assert [x for x in q if x.startswith("output_filter")] == ([qualifier] if qualifier else [])
    head = _summary(out, "A")
    assert int(head["assessable"]) == 6  # recorded only: assessability unchanged (F7 > 1,000 bp)


def test_no_eligible_source_and_no_star_source(inputs, tmp_path):
    _write(tmp_path / "F.tab", "")
    _write(tmp_path / "x.bed", "chrA\t0\t10\n")
    src = {"id": "F", "type": "splice_junctions", "format": "star_sj", "path": "F.tab"}
    m = _write(tmp_path / "m.json", json.dumps({"evidence_manifest": "1.0", "sources": [src]}))
    out = tmp_path / "out"
    runner.run(runner.Options(genome=str(inputs["fasta"]), annotation=str(inputs["gff"]), outdir=str(out),
                              evidence_manifests=[str(m)]))
    r = _summary(out, "pooled_all")
    assert r["status"] == "not_available" and r["status_reason"] == "no_eligible_source" and pd.isna(r["assessable"])
    assert int(r["eligible_features"]) == 7
    bed = {"id": "M", "type": "transcript_models", "format": "bed12", "path": "x.bed"}
    m2 = _write(tmp_path / "m2.json", json.dumps({"evidence_manifest": "1.0", "sources": [bed]}))
    out2 = tmp_path / "out2"
    runner.run(runner.Options(genome=str(inputs["fasta"]), annotation=str(inputs["gff"]), outdir=str(out2),
                              evidence_manifests=[str(m2)]))
    js = json.loads((out2 / "manifest.json").read_text())["evidence"]["junction_support"]
    assert js == {**js, "performed": False, "reason": "no star_sj source"}
    assert not (out2 / "evidence" / "junction_support").exists()


# -- policy, identity, determinism, isolation ------------------------------------------------


def test_policy_is_configurable_and_recorded(inputs):
    out = _run(inputs, "b_policy", headline_min_unique_reads=1, unique_read_levels=[3])
    m = json.loads((out / "manifest.json").read_text())["evidence"]["junction_support"]
    assert m["policy"]["headline_min_unique_reads"] == 1 and m["policy"]["unique_read_levels"] == [1, 3]
    assert m["definition_version"] == "2026-12.j2" and m["policy_id"] == "star_junction_support/1"
    assert m["implementation"]["component"] == "ev_junction_support"
    assert _features(out)[F2]["pooled_all_status"] == "supported"
    with pytest.raises(ValueError):
        junctions.resolve_policy({"headline_min_unique_reads": 0})
    with pytest.raises(ValueError):
        junctions.resolve_policy({"no_such_option": 1})


def test_deterministic_and_m1_outputs_unchanged(inputs, bundle):
    again = _run(inputs, "b2")
    m1, m2 = (json.loads((b / "manifest.json").read_text()) for b in (bundle, again))
    assert m1["outputs"] == m2["outputs"]
    plain = inputs["dir"] / "plain"
    runner.run(runner.Options(genome=str(inputs["fasta"]), annotation=str(inputs["gff"]), outdir=str(plain)))
    mp = json.loads((plain / "manifest.json").read_text())
    for rel, rec in mp["outputs"].items():
        if rel != "validation.json":
            assert m1["outputs"][rel] == rec, rel
    assert {k: v["implementation"]["fingerprint"] for k, v in mp["modules"].items()} == \
        {k: v["implementation"]["fingerprint"] for k, v in m1["modules"].items()}


def test_failure_is_isolated(inputs, monkeypatch):
    def boom(*args, **kwargs):
        raise RuntimeError("synthetic failure")

    monkeypatch.setattr(junctions, "assess", boom)
    out = _run(inputs, "b_fail")
    m = json.loads((out / "manifest.json").read_text())
    js = m["evidence"]["junction_support"]
    assert js["performed"] is False and "synthetic failure" in js["reason"]
    assert (out / "evidence" / "observations" / "star_sj.tsv.gz").exists()
    assert not (out / "evidence" / "junction_support").exists()
    assert all(v["status"] == "ok" or k == "reference" for k, v in m["modules"].items())


def test_component_identity_is_separate_from_the_reader():
    js, reader = components.component("ev_junction_support"), components.component("ev_star_sj")
    assert js["fingerprint"] != reader["fingerprint"]
    assert "assessment/evidence/support/junctions.py" in js["source_files"]
    assert "assessment/evidence/support/junctions.py" not in reader["source_files"]
    assert "assessment/data/junction_support.json" not in reader["source_files"]
    for module in components.MODULES:
        assert "assessment/evidence/support/junctions.py" not in components.component(module)["source_files"]
