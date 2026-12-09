"""Optional evidence: manifest validation, source registration, bundle 1.1 integration (no content is read)."""

import hashlib
import json
import os
from pathlib import Path

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.assessment import components, contract, runner
from ensembl.genes.annotation_qc.assessment.evidence import manifest, reading, registration
from ensembl.genes.annotation_qc.assessment.evidence.support import junctions
from ensembl.genes.annotation_qc.assessment.evidence.cli import main as evidence_main
from ensembl.genes.annotation_qc.cli import main as cli_main
from ensembl.genes.annotation_qc.report import render

from .synthetic_d0 import write_d0

M1_CORE_FILES = ("metrics.tsv", "metric_definitions.json")


def _write(path: Path, data) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data) if not isinstance(data, str) else data)
    return path


def _manifest(directory: Path, sources: list[dict], name="m.json", **top) -> Path:
    return _write(directory / name, {"evidence_manifest": "1.0", **top, "sources": sources})


def _sj(directory: Path, name="a.sj.tab", text="chr1\t100\t200\t1\t1\t1\t5\t0\t40\n") -> Path:
    path = directory / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _problems(paths) -> list[str]:
    with pytest.raises(manifest.ManifestError) as info:
        manifest.load(paths)
    return info.value.problems


def reg_by_id(reg):
    return {s.id: s for s in reg.sources}


def _by_id(reg):
    return {s.id: s for s in reg.sources}


# -- manifests -------------------------------------------------------------------------------


def test_valid_manifest_defaults_and_inheritance(tmp_path):
    _sj(tmp_path / "ev", "a.sj.tab")
    _write(tmp_path / "ev" / "utr.sqlite", "x")
    path = _manifest(tmp_path / "ev", [
        {"id": "a", "path": "a.sj.tab", "library": {"strandedness": "reverse"}, "limitations": ["own"]},
        {"id": "u", "type": "utr_assessment", "format": "utr_qc_sqlite", "path": "utr.sqlite",
         "selection": {"run_id": "6"}},
    ], assembly={"accession": "GCA_1"}, annotation={"name": "ann.gtf"},
       defaults={"type": "splice_junctions", "format": "star_sj", "library": {"technology": "illumina", "strandedness": "unknown"},
                 "limitations": ["shared"]})
    loaded = manifest.load([path])
    a, u = loaded.sources
    assert [s.id for s in loaded.sources] == ["a", "u"]
    # objects merge one level deep (source keys win); limitations concatenate, defaults first
    assert a.record["library"] == {"technology": "illumina", "strandedness": "reverse"}
    assert a.record["limitations"] == ["shared", "own"]
    # manifest-level assembly applies to every source; annotation only to annotation-level sources
    assert a.record["assembly"] == {"accession": "GCA_1"} and "annotation" not in a.record
    assert u.record["annotation"] == {"name": "ann.gtf"} and u.level == "annotation"
    # a source's own type/format override the defaults
    assert (u.type, u.format) == ("utr_assessment", "utr_qc_sqlite")
    assert loaded.manifests[0]["sources"] == 2 and loaded.manifests[0]["sha256"] == _sha(path)


def test_identity_objects_are_replaced_not_merged(tmp_path):
    # a source declaring another assembly must not inherit the manifest's FASTA checksum
    path = _manifest(tmp_path, [
        {"id": "own", "type": "protein_alignment", "format": "miniprot_gff3", "path": "x",
         "assembly": {"accession": "GCA_2"}, "protein_database": {"name": "db2"}},
        {"id": "inherits", "type": "protein_alignment", "format": "miniprot_gff3", "path": "x"},
    ], assembly={"accession": "GCA_1", "fasta": {"sha256": "a" * 64}},
       defaults={"protein_database": {"name": "db1", "release": "r1"}, "software": {"name": "miniprot", "version": "1"}})
    srcs = {s.id: s.record for s in manifest.load([path]).sources}
    assert srcs["own"]["assembly"] == {"accession": "GCA_2"}
    assert srcs["own"]["protein_database"] == {"name": "db2"}
    assert srcs["inherits"]["assembly"] == {"accession": "GCA_1", "fasta": {"sha256": "a" * 64}}
    assert srcs["inherits"]["protein_database"] == {"name": "db1", "release": "r1"}


def test_relative_paths_resolve_against_the_manifest_and_home_is_expanded(tmp_path, monkeypatch):
    target = _sj(tmp_path / "data" / "sub", "a.sj.tab")
    home = tmp_path / "home"
    _sj(home / "h", "b.sj.tab")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.chdir(tmp_path)  # a different working directory must not matter
    path = _manifest(tmp_path / "data", [
        {"id": "rel", "type": "splice_junctions", "format": "star_sj", "path": "sub/a.sj.tab"},
        {"id": "home", "type": "splice_junctions", "format": "star_sj", "path": "~/h/b.sj.tab"},
    ])
    srcs = {s.id: s for s in manifest.load([path]).sources}
    assert srcs["rel"].path == str(target)
    assert srcs["home"].path == str(home / "h" / "b.sj.tab")
    assert srcs["rel"].record["path"] == "sub/a.sj.tab"  # declaration kept verbatim


@pytest.mark.parametrize("bad, expected", [
    ({"id": "a", "type": "splice_junctions", "format": "star_sj"}, "required field 'path'"),
    ({"id": "a", "type": "splice_junction", "format": "star_sj", "path": "x"}, "is not one of"),
    ({"id": "a", "type": "splice_junctions", "format": "star_sj", "path": "x", "sample": {"notes_pooled": 1}},
     "unknown field 'notes_pooled'"),
    ({"id": "a b", "type": "splice_junctions", "format": "star_sj", "path": "x"}, "does not match"),
    ({"id": "a", "type": "splice_junctions", "format": "star_sj", "path": "x", "sha256": "ABC"}, "does not match"),
    ({"id": "a", "type": "splice_junctions", "format": "star_sj", "path": "x",
      "generation": {"used_to_build": [{"annotation": "x"}]}}, "required field 'relation'"),
])
def test_invalid_source_structure(tmp_path, bad, expected):
    problems = _problems([_manifest(tmp_path, [bad])])
    assert any(expected in p for p in problems), problems


def test_invalid_manifest_files_report_every_problem(tmp_path):
    assert any("not valid JSON" in p for p in _problems([_write(tmp_path / "x.json", "{")]))
    assert any("YAML" in p for p in _problems([_write(tmp_path / "x.yaml", "a: 1")]))
    assert any("not found" in p for p in _problems([tmp_path / "absent.json"]))
    assert any("non-empty list" in p for p in _problems([_manifest(tmp_path, [], name="empty.json")]))
    wrong = _write(tmp_path / "v.json", {"evidence_manifest": "2.0", "sources": [], "extra": 1})
    problems = _problems([wrong])
    assert any("must be '1.0'" in p for p in problems) and any("unknown field 'extra'" in p for p in problems)
    bad_defaults = _manifest(tmp_path, [{"id": "a", "type": "busco", "format": "busco_dir", "path": "d"}],
                             name="d.json", defaults={"id": "x", "path": "p", "bogus": 1})
    problems = _problems([bad_defaults])
    assert sum("cannot be set in defaults" in p for p in problems) == 2 and any("'bogus'" in p for p in problems)


@pytest.mark.parametrize("source, expected", [
    ({"type": "transcript_models", "format": "star_sj"}, "not valid for type 'transcript_models'"),
    ({"type": "rnaseq_coverage", "format": "gtf"}, "not valid for type 'rnaseq_coverage'"),
    ({"type": "utr_assessment", "format": "utr_qc_sqlite"}, "'selection.run_id' is required"),
    ({"type": "splice_junctions", "format": "star_sj", "selection": {"run_id": "1"}}, "only to container formats"),
    ({"type": "splice_junctions", "format": "star_sj", "track": {"strand": "forward"}}, "only to type rnaseq_coverage"),
])
def test_type_format_and_field_combinations(tmp_path, source, expected):
    problems = _problems([_manifest(tmp_path, [{"id": "a", "path": "x", **source}])])
    assert any(expected in p for p in problems), problems


def test_every_declared_format_belongs_to_a_type():
    spec = manifest.spec()
    schema = manifest.schema()["$defs"]["source"]["properties"]
    by_type = {f for t in spec["types"].values() for f in t["formats"]}
    assert by_type == set(spec["formats"]) == set(schema["format"]["enum"])
    assert set(spec["types"]) == set(schema["type"]["enum"])


def test_duplicate_and_reserved_ids(tmp_path):
    src = {"type": "splice_junctions", "format": "star_sj", "path": "x"}
    one = _manifest(tmp_path, [{"id": "A", **src}, {"id": "a", **src}], name="one.json")
    assert any("duplicate id 'a'" in p for p in _problems([one]))
    first = _manifest(tmp_path, [{"id": "s1", **src}], name="first.json")
    second = _manifest(tmp_path, [{"id": "S1", **src}], name="second.json")
    assert any("duplicate id 'S1'" in p for p in _problems([first, second]))
    for reserved in ("pooled_all", "pooled_independent", "Pooled_x", "all", "reference"):
        path = _manifest(tmp_path, [{"id": reserved, **src}], name=f"r_{reserved}.json")
        assert any("is reserved" in p for p in _problems([path])), reserved


def test_invalid_source_relationships(tmp_path):
    src = {"type": "splice_junctions", "format": "star_sj", "path": "x"}
    cases = {
        "unknown": ([{"id": "a", **src, "derived_from": ["ghost"]}], "unknown source 'ghost'"),
        "self": ([{"id": "a", **src, "derived_from": ["a"]}], "refers to itself"),
        "twice": ([{"id": "a", **src}, {"id": "b", **src, "derived_from": ["a", "a"]}], "lists a source twice"),
        "cycle": ([{"id": "a", **src, "derived_from": ["c"]}, {"id": "b", **src, "derived_from": ["a"]},
                   {"id": "c", **src, "derived_from": ["b"]}], "derived_from cycle: a -> c -> b -> a"),
    }
    for name, (sources, expected) in cases.items():
        problems = _problems([_manifest(tmp_path, sources, name=f"{name}.json")])
        assert any(expected in p for p in problems), (name, problems)
    # references across manifests are allowed
    parent = _manifest(tmp_path, [{"id": "p", **src}], name="parent.json")
    child = _manifest(tmp_path, [{"id": "c", **src, "derived_from": ["p"]}], name="child.json")
    assert [s.id for s in manifest.load([parent, child]).sources] == ["c", "p"]


# -- registration ----------------------------------------------------------------------------


def test_checksums_missing_unreadable_empty_and_wrong_kind(tmp_path):
    ev = tmp_path / "ev"
    good = _sj(ev, "good.sj.tab")
    _sj(ev, "empty.sj.tab", "")
    locked = _sj(ev, "locked.sj.tab")
    (ev / "busco").mkdir()
    _write(ev / "busco" / "short_summary.json", "{}")
    src = {"type": "splice_junctions", "format": "star_sj"}
    path = _manifest(ev, [
        {"id": "match", **src, "path": "good.sj.tab", "sha256": _sha(good)},
        {"id": "mismatch", **src, "path": "good.sj.tab", "sha256": "0" * 64},
        {"id": "undeclared", **src, "path": "good.sj.tab"},
        {"id": "missing", **src, "path": "absent.sj.tab"},
        {"id": "empty", **src, "path": "empty.sj.tab"},
        {"id": "locked", **src, "path": "locked.sj.tab"},
        {"id": "dir_as_file", **src, "path": "busco"},
        {"id": "busco", "type": "busco", "format": "busco_dir", "path": "busco"},
        {"id": "file_as_dir", "type": "busco", "format": "busco_dir", "path": "good.sj.tab"},
    ])
    os.chmod(locked, 0)
    try:
        if os.access(locked, os.R_OK):
            pytest.skip("running with privileges that read any file")
        reg = _by_id(registration.register(manifest.load([path])))
    finally:
        os.chmod(locked, 0o644)
    expect = {
        "match": ("registered", "", "matched", "not_determined"),
        "mismatch": ("failed", "checksum_mismatch", "mismatch", "unusable"),
        "undeclared": ("registered", "", "not_declared", "not_determined"),
        "missing": ("failed", "file_not_found", "not_computed", "unusable"),
        "empty": ("registered", "", "not_declared", "unusable"),
        "locked": ("failed", "not_readable", "not_computed", "unusable"),
        "dir_as_file": ("failed", "expected_file", "not_computed", "unusable"),
        "busco": ("registered", "", "not_declared", "not_determined"),
        "file_as_dir": ("failed", "expected_directory", "not_computed", "unusable"),
    }
    for sid, (status, reason, declared, usability) in expect.items():
        s = reg[sid]
        assert (s.registration_status, s.registration_reason, s.declared_checksum, s.usability) == \
            (status, reason, declared, usability), sid
    assert reg["match"].sha256 == _sha(good) and reg["match"].bytes == good.stat().st_size
    assert reg["mismatch"].sha256 == _sha(good)  # observed value kept beside the declared one
    assert reg["empty"].usability_reason == "empty_file" and "empty_file" in reg["empty"].limitations_derived
    assert "checksum_not_supplied" in reg["undeclared"].limitations_derived
    assert "checksum_not_supplied" not in reg["match"].limitations_derived
    lines = "short_summary.json\t2\t" + hashlib.sha256(b"{}").hexdigest() + "\n"
    assert reg["busco"].checksum_kind == "directory_tree_sha256"
    assert reg["busco"].sha256 == hashlib.sha256(lines.encode()).hexdigest()


def test_duplicate_content_is_kept_flagged_and_grouped(tmp_path):
    ev = tmp_path / "ev"
    _sj(ev, "a.sj.tab")
    _sj(ev, "copy.sj.tab")
    _sj(ev, "other.sj.tab", "chr2\t1\t9\t1\t1\t1\t1\t0\t1\n")
    _sj(ev, "e1.sj.tab", "")
    _sj(ev, "e2.sj.tab", "")
    src = {"type": "splice_junctions", "format": "star_sj"}
    reg = _by_id(registration.register(manifest.load([_manifest(ev, [
        {"id": "b_copy", **src, "path": "copy.sj.tab"}, {"id": "a_orig", **src, "path": "a.sj.tab"},
        {"id": "c_other", **src, "path": "other.sj.tab"},
        {"id": "e1", **src, "path": "e1.sj.tab"}, {"id": "e2", **src, "path": "e2.sj.tab"},
    ])])))
    assert reg["b_copy"].duplicate_of == "a_orig" and reg["a_orig"].duplicate_of == ""
    assert reg["b_copy"].registration_status == "registered"  # kept, not dropped
    assert "duplicate_content" in reg["b_copy"].limitations_derived
    assert reg["a_orig"].material_group == reg["b_copy"].material_group == "a_orig"
    assert reg["c_other"].material_group == "c_other" and reg["c_other"].material_group_basis == "own"
    assert reg["e2"].duplicate_of == ""  # empty files are not "duplicates" of each other


def test_material_groups_lineage_and_generation_are_kept_apart(tmp_path):
    ev = tmp_path / "ev"
    for name in "abcdefg":
        _sj(ev, f"{name}.sj.tab", f"chr1\t{ord(name)}\t500\t1\t1\t1\t1\t0\t1\n")
    src = {"type": "splice_junctions", "format": "star_sj"}
    loaded = manifest.load([_manifest(ev, [
        {"id": "a", **src, "path": "a.sj.tab", "material_group": "cohort"},
        {"id": "b", **src, "path": "b.sj.tab", "material_group": "cohort", "generation": {"default_relation": "no"}},
        {"id": "c", **src, "path": "c.sj.tab", "sample": {"library_id": "L1"}},
        {"id": "d", **src, "path": "d.sj.tab", "sample": {"library_id": "L1"}},
        {"id": "e", **src, "path": "e.sj.tab", "sample": {"run_accession": "SRR1"}},
        {"id": "f", **src, "path": "f.sj.tab", "sample": {"run_accession": "SRR1"}, "derived_from": ["a", "c"]},
        {"id": "g", **src, "path": "g.sj.tab", "derived_from": ["b"]},
    ])])
    reg = registration.register(loaded)
    s = _by_id(reg)
    assert s["a"].material_group == s["b"].material_group == "cohort"
    assert s["c"].material_group == s["d"].material_group == "c" and s["c"].material_group_basis == "shared_library_id"
    assert s["e"].material_group == s["f"].material_group == "e"
    # lineage does not merge material groups: deriving from two groups does not make them one
    assert s["g"].material_group == "g" and s["a"].material_group != s["c"].material_group
    out = tmp_path / "out"
    registration.write(reg, out, {"name": "x.gtf", "sha256": "f" * 64})
    evidence_set = json.loads((out / "evidence_set.json").read_text())
    assert evidence_set["lineage"] == {"f": ["a", "c"], "g": ["b"]}
    assert evidence_set["material_groups"]["cohort"] == ["a", "b"]
    rel = contract.read_tsv(out / "relations.tsv").set_index("source_id")
    # sharing a material group says nothing about annotation generation
    assert rel.loc["b", "generation_independence"] == "independent"
    assert rel.loc["a", "generation_independence"] == "unknown"


def test_relations_to_the_assessed_annotation(tmp_path):
    ev = tmp_path / "ev"
    _sj(ev, "a.sj.tab")
    annotation = {"name": "ann.gff3", "sha256": "a" * 64}
    src = {"type": "splice_junctions", "format": "star_sj", "path": "a.sj.tab"}
    reg = registration.register(manifest.load([_manifest(ev, [
        {"id": "by_sha", **src, "generation": {"used_to_build": [{"annotation": "a" * 64, "relation": "yes", "basis": "b"}],
                                                "default_relation": "no"}},
        {"id": "by_name", **src, "generation": {"used_to_build": [{"annotation": "ann.gff3", "relation": "probable"}]}},
        {"id": "other", **src, "generation": {"used_to_build": [{"annotation": "b" * 64, "relation": "yes"}],
                                               "default_relation": "no"}},
        {"id": "silent", **src},
        {"id": "declared_unknown", **src, "generation": {"default_relation": "unknown"}},
        {"id": "hits", "type": "protein_hits", "format": "diamond_tsv", "path": "a.sj.tab",
         "annotation": {"sha256": "a" * 64}},
        {"id": "hits_other", "type": "protein_hits", "format": "diamond_tsv", "path": "a.sj.tab",
         "annotation": {"name": "other.gff3"}},
    ])]))
    rel = registration.relations_table(reg, annotation).set_index("source_id")
    assert tuple(rel.loc["by_sha", ["relation", "relation_matched_by", "generation_independence"]]) == ("yes", "sha256", "circular")
    assert tuple(rel.loc["by_name", ["relation", "relation_matched_by", "generation_independence"]]) == ("probable", "name", "circular")
    assert tuple(rel.loc["other", ["relation", "relation_matched_by", "generation_independence"]]) == ("no", "default", "independent")
    # unknown (declared or not) is never independent (E14)
    assert rel.loc["silent", "generation_independence"] == rel.loc["declared_unknown", "generation_independence"] == "unknown"
    assert rel.loc["hits", "annotation_identity_declared"] == "identical"
    assert rel.loc["hits_other", "annotation_identity_declared"] == "name_differs"
    # declared identity is not attachment: content compatibility is not checked yet
    assert set(rel.loc[["hits", "hits_other"], "attachment"]) == {"not_determined"}
    assert set(rel.loc[["by_sha", "silent"], "attachment"]) == {"not_applicable"}


def test_missing_critical_metadata_is_recorded_not_refused(tmp_path):
    ev = tmp_path / "ev"
    _sj(ev, "c.bw")
    reg = _by_id(registration.register(manifest.load([_manifest(ev, [
        {"id": "cov", "type": "rnaseq_coverage", "format": "bigwig", "path": "c.bw", "track": {"strand": "unknown"}},
        {"id": "cov_ok", "type": "rnaseq_coverage", "format": "bigwig", "path": "c.bw",
         "track": {"strand": "forward", "scaling": "cpm"}, "library": {"strandedness": "reverse"},
         "generation": {"default_relation": "unknown"}},
    ])])))
    assert reg["cov"].missing_critical == ["track.strand", "track.scaling", "library.strandedness", "generation"]
    assert reg["cov"].registration_status == "registered"
    assert reg["cov_ok"].missing_critical == []


def test_registration_never_claims_content_or_usability(tmp_path):
    ev = tmp_path / "ev"
    good = _sj(ev, "a.sj.tab")
    _write(ev / "u.sqlite", "db")
    reg = registration.register(manifest.load([_manifest(ev, [
        {"id": "a", "type": "splice_junctions", "format": "star_sj", "path": "a.sj.tab", "sha256": _sha(good),
         "provenance": {"status": "verified"}},
        {"id": "u", "type": "utr_assessment", "format": "utr_qc_sqlite", "path": "u.sqlite", "selection": {"run_id": "6"}},
    ])]), genome={"name": "g.fa", "sha256": "c" * 64})
    for s in reg.sources:
        assert s.processing_state == "registered" and s.usability == "not_determined"
        assert s.content_sha256 is None
        for c in s.checks:
            if c.stage == "content" or c.check in ("sequence_names", "coordinate_bounds"):
                assert c.result in ("not_performed", "not_applicable"), c
    # M2.1a: star_sj has a reader, but registration alone never runs it (reading.py does)
    assert "content_not_read" in reg_by_id(reg)["a"].limitations_derived
    assert "format_reader_not_implemented" in reg_by_id(reg)["u"].limitations_derived
    checks = registration.checks_table(reg)
    assert set(checks.loc[checks["source_id"] == "u", "check"]) >= {"selected_run_present", "content_digest"}
    table = registration.sources_table(reg)
    assert set(table["usability"]) == {"not_determined"}
    assert table.set_index("source_id")["content_reader"].to_dict() == {"a": "not_run", "u": "not_implemented"}
    assert table["records_read"].isna().all() and table["assembly_compatibility"].isna().all()
    assert not table.isin(["usable", "verified", "supported"]).drop(columns=["provenance_status"]).any().any()
    summary = registration.summary(reg)
    assert summary["biological_assessment"] == "not_implemented" and summary["state"] == "registered"


def test_registration_is_deterministic_and_independent_of_manifest_order(tmp_path):
    ev = tmp_path / "ev"
    _sj(ev, "a.sj.tab")
    _sj(ev, "b.sj.tab", "chr2\t5\t50\t2\t2\t0\t3\t0\t30\n")
    one = _manifest(ev, [{"id": "a", "type": "splice_junctions", "format": "star_sj", "path": "a.sj.tab"}], name="one.json")
    two = _manifest(ev, [{"id": "b", "type": "splice_junctions", "format": "star_sj", "path": "b.sj.tab",
                          "derived_from": ["a"]}], name="two.json")
    outs = []
    for i, order in enumerate(([one, two], [two, one], [one, two])):
        reg = registration.register(manifest.load(order))
        out = tmp_path / f"out{i}"
        registration.write(reg, out, {"name": "x", "sha256": "d" * 64})
        outs.append({p.name: p.read_bytes() for p in sorted(out.iterdir())})
        assert registration.summary(reg)["evidence_set_id"] == registration.evidence_set_id(reg)
    assert outs[0] == outs[1] == outs[2]
    # the evidence-set id follows content: changing a file changes it
    first = json.loads(outs[0]["evidence_set.json"])["evidence_set_id"]
    _sj(ev, "b.sj.tab", "chr2\t5\t51\t2\t2\t0\t3\t0\t30\n")
    assert registration.evidence_set_id(registration.register(manifest.load([one, two]))) != first


def test_identities_are_separate():
    policy = registration.policy_identity()
    assert policy["definition_version"] == manifest.spec()["definition_version"] and len(policy["policy_id"]) == 64
    a = registration.assembly_identity({"name": "g.fa", "sha256": "1" * 64}, {"chr2": 5, "chr1": 9})
    b = registration.assembly_identity({"name": "g.fa.bgz", "sha256": "2" * 64}, {"chr1": 9, "chr2": 5})
    assert a["names_lengths_sha256"] == b["names_lengths_sha256"] and a["fasta_sha256"] != b["fasta_sha256"]


# -- bundle integration -------------------------------------------------------------------------


@pytest.fixture(scope="module")
def d0(tmp_path_factory):
    return write_d0(tmp_path_factory.mktemp("d0ev"))


@pytest.fixture(scope="module")
def evidence_manifest(d0, tmp_path_factory):
    ev = tmp_path_factory.mktemp("evidence")
    a = _sj(ev, "a.sj.tab")
    _sj(ev, "copy.sj.tab")
    _write(ev / "models.gtf", "chr1\tx\texon\t1\t10\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n")
    return _manifest(ev, [
        {"id": "sj_a", "type": "splice_junctions", "format": "star_sj", "path": "a.sj.tab", "sha256": _sha(a),
         "assembly": {"fasta": {"sha256": _sha(d0.fasta)}},
         "generation": {"used_to_build": [{"annotation": "annotation.gff3", "relation": "yes"}], "default_relation": "no"}},
        {"id": "sj_copy", "type": "splice_junctions", "format": "star_sj", "path": "copy.sj.tab"},
        {"id": "sj_missing", "type": "splice_junctions", "format": "star_sj", "path": "absent.sj.tab"},
        {"id": "models", "type": "transcript_models", "format": "gtf", "path": "models.gtf",
         "library": {"technology": "pacbio"}, "derived_from": ["sj_a"]},
    ])


def _assess(d0, outdir, *extra, annotation=None):
    cli_main(["assess", "--genome", str(d0.fasta), "--annotation", str(annotation or d0.gff3), "--outdir", str(outdir),
              "--genetic-code-override", "chrM=2", "--no-report", *extra])
    return outdir


@pytest.fixture(scope="module")
def plain(d0, tmp_path_factory):
    return _assess(d0, tmp_path_factory.mktemp("b") / "plain")


@pytest.fixture(scope="module")
def with_evidence(d0, evidence_manifest, tmp_path_factory):
    return _assess(d0, tmp_path_factory.mktemp("b") / "with_evidence", "--evidence", str(evidence_manifest))


def _manifest_json(bundle):
    return json.loads((bundle / "manifest.json").read_text())


def test_no_evidence_bundle_has_no_evidence_files_or_rows(plain):
    m = _manifest_json(plain)
    assert not (plain / "evidence").exists()
    assert m["bundle_schema_version"] == runner.BUNDLE_SCHEMA_VERSION == "1.1"
    assert m["evidence"] == {"supplied": False}
    assert not any(k.startswith("evidence/") for k in m["outputs"]) and not any(k.startswith("evidence/") for k in m["file_schemas"])
    assert m["file_schemas"] == runner.FILE_SCHEMAS
    metrics = contract.read_tsv(plain / "metrics.tsv")
    assert set(metrics["module"]) <= set(components.MODULES)


def test_evidence_leaves_every_m1_output_unchanged(plain, with_evidence):
    a, b = _manifest_json(plain), _manifest_json(with_evidence)
    core = {k: v for k, v in b["outputs"].items() if not k.startswith("evidence/")}
    assert core == a["outputs"]  # metrics, features, diagnostics, distributions, definitions, validation
    assert a["modules"] == b["modules"]  # identities and summaries of the six M1 modules
    assert set(b["outputs"]) - set(a["outputs"]) == {
        "evidence/sources.tsv", "evidence/checks.tsv", "evidence/relations.tsv",
        "evidence/evidence_set.json", "evidence/evidence_definitions.json",
        # M2.1a: the STAR sources are read
        "evidence/source_profiles.tsv", "evidence/sequence_compatibility.tsv.gz",
        "evidence/observations/star_sj.tsv.gz", "evidence/observations/star_sj.invalid.tsv",
        # M2.1b: STAR junction support
        *junctions.FILE_SCHEMAS}
    assert {k: v for k, v in b["file_schemas"].items() if k.startswith("evidence/")} == {
        **registration.FILE_SCHEMAS, **reading.FILE_SCHEMAS, **junctions.FILE_SCHEMAS}


def test_evidence_section_of_the_bundle(d0, with_evidence):
    m = _manifest_json(with_evidence)
    ev = m["evidence"]
    assert ev["supplied"] and ev["state"] == "registered_with_failures"
    assert ev["biological_assessment"] == "star_junction_support"  # M2.1b; nothing else is assessed
    assert ev["failed_sources"] == {"sj_missing": "file_not_found"}
    assert ev["counts"]["sources"] == 4 and ev["counts"]["duplicate_content"] == 1
    assert ev["assembly_identity"]["fasta_sha256"] == m["inputs"]["genome"]["sha256"]
    assert ev["registration_implementation"]["fingerprint"] == components.component("evidence_registration")["fingerprint"]
    assert "/" not in json.dumps(ev["manifests"])  # names, sizes and checksums only; paths in run_info
    run_info = json.loads((with_evidence / "run_info.json").read_text())
    assert set(run_info["evidence_paths"]["sources"]) == {"sj_a", "sj_copy", "sj_missing", "models"}
    checks = contract.read_tsv(with_evidence / "evidence" / "checks.tsv")
    fasta = checks[(checks["source_id"] == "sj_a") & (checks["check"] == "declared_fasta_sha256")]
    assert fasta["result"].tolist() == ["pass"]
    rel = contract.read_tsv(with_evidence / "evidence" / "relations.tsv").set_index("source_id")
    assert rel.loc["sj_a", "generation_independence"] == "circular"  # matched by the annotation's name


def test_assembly_level_evidence_is_identical_across_annotations(d0, evidence_manifest, with_evidence, tmp_path):
    other = _assess(d0, tmp_path / "gtf", "--evidence", str(evidence_manifest), annotation=d0.gtf)
    for name in ("sources.tsv", "checks.tsv", "evidence_set.json", "evidence_definitions.json"):
        assert (other / "evidence" / name).read_bytes() == (with_evidence / "evidence" / name).read_bytes(), name
    assert _manifest_json(other)["evidence"]["evidence_set_id"] == _manifest_json(with_evidence)["evidence"]["evidence_set_id"]
    rel = contract.read_tsv(other / "evidence" / "relations.tsv").set_index("source_id")
    assert rel.loc["sj_a", "generation_independence"] == "independent"  # default relation for another annotation


def test_repeated_evidence_runs_are_byte_identical(d0, evidence_manifest, with_evidence, tmp_path):
    again = _assess(d0, tmp_path / "again", "--evidence", str(evidence_manifest))
    a, b = _manifest_json(with_evidence), _manifest_json(again)
    assert a == b
    for rel in a["outputs"]:
        assert (with_evidence / rel).read_bytes() == (again / rel).read_bytes(), rel


def test_invalid_manifest_stops_assess_before_writing(d0, tmp_path):
    bad = _manifest(tmp_path, [{"id": "pooled_all", "type": "busco", "format": "star_sj", "path": "x"}])
    out = tmp_path / "out"
    with pytest.raises(SystemExit) as info:
        _assess(d0, out, "--evidence", str(bad))
    assert "reserved" in str(info.value) and "not valid for type 'busco'" in str(info.value)
    assert not out.exists()


def test_six_m1_fingerprints_exclude_the_evidence_layer():
    for module in components.MODULES:
        files = components.component(module)["source_files"]
        assert not any("evidence" in f for f in files), module
        assert "assessment/runner.py" not in files and "assessment/components.py" not in files, module
    bundle = components.component("bundle")["source_files"]
    assert {"assessment/evidence/registration.py", "assessment/evidence/manifest.py",
            "assessment/data/evidence_spec.json", "assessment/data/evidence_manifest.schema.json"} <= set(bundle)


def test_report_reads_schema_1_0_and_1_1_bundles(plain, with_evidence, tmp_path):
    # a 1.0 bundle: no manifest.evidence, no evidence/ (as written before M2)
    old = tmp_path / "v1_0"
    old.mkdir()
    for path in plain.rglob("*"):
        if path.is_file():
            target = old / path.relative_to(plain)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(path.read_bytes())
    m = _manifest_json(old)
    m["bundle_schema_version"] = "1.0"
    del m["evidence"]
    (old / "manifest.json").write_text(json.dumps(m))
    data = render.load(old)
    assert data["evidence"] is None and "evidence" not in data["manifest"]
    assert render.render(old).startswith("<!DOCTYPE html>") or "<html" in render.render(old)
    data = render.load(with_evidence)
    assert {r["source_id"] for r in data["evidence"]["sources"]} == {"sj_a", "sj_copy", "sj_missing", "models"}
    assert not any("support" in k for r in data["evidence"]["sources"] for k in r)
    page = render.render(with_evidence)
    assert "Biological evidence" in page and "biological assessment not yet implemented" in page


def test_top_level_cli_is_unchanged():
    # cli.py is in the comparator's scheme-2 identity: the evidence check is a module entry point instead
    from ensembl.genes.annotation_qc import cli
    assert "evidence" not in {name for name, *_ in cli.COMMANDS}


def test_evidence_check_command(d0, evidence_manifest, tmp_path, capsys):
    out = tmp_path / "check"
    with pytest.raises(SystemExit) as info:  # one source fails registration -> exit 2
        evidence_main(["check", "--evidence", str(evidence_manifest), "--genome", str(d0.fasta),
                  "--annotation", str(d0.gff3), "--outdir", str(out)])
    assert info.value.code == 2
    record = json.loads((out / "evidence_check.json").read_text())
    assert record["summary"]["counts"]["registration_failed"] == 1
    assert sorted(p.name for p in (out / "evidence").iterdir()) == [
        "checks.tsv", "evidence_definitions.json", "evidence_set.json", "observations", "relations.tsv",
        "sequence_compatibility.tsv.gz", "source_profiles.tsv", "sources.tsv"]  # M2.1a: STAR sources read
    ev = tmp_path / "ok"
    _sj(ev, "a.sj.tab")
    good = _manifest(ev, [{"id": "a", "type": "splice_junctions", "format": "star_sj", "path": "a.sj.tab"}])
    evidence_main(["check", "--evidence", str(good)])  # no exit: all registered
    assert "registered" in capsys.readouterr().out
    with pytest.raises(SystemExit) as info:
        evidence_main(["check", "--evidence", str(_write(tmp_path / "bad.json", "{"))])
    assert "not valid JSON" in str(info.value.code)
