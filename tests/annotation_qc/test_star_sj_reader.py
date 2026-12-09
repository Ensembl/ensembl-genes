"""M2.1a: STAR SJ.out.tab reader, content validation and content-level assembly compatibility."""

import bz2
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from ensembl.genes.annotation_qc.assessment import components, contract
from ensembl.genes.annotation_qc.assessment.evidence import compatibility, manifest, reading, registration
from ensembl.genes.annotation_qc.assessment.evidence.cli import main as evidence_main
from ensembl.genes.annotation_qc.assessment.evidence.readers import star_sj
from ensembl.genes.annotation_qc.cli import main as cli_main
from ensembl.genes.annotation_qc.report import render

from .synthetic_d0 import write_d0

SEQ = {"chrA": ("ACGT" * 250).encode(), "chrB": ("GATTACA" * 70 + "GATTACAGAT").encode()}  # 1000 bp, 500 bp
LABELS = {"star_sj": "ev_star_sj@test"}
LINES = [  # seqname, first, last, strand, motif, annotated, unique, multi, overhang
    "chrA\t101\t200\t1\t1\t1\t5\t0\t40",   # + GT/AG
    "chrA\t301\t420\t2\t2\t0\t3\t1\t38",   # - CT/AC
    "chrB\t51\t140\t0\t0\t0\t2\t0\t30",    # undefined strand, non-canonical
    "chrB\t201\t260\t1\t3\t1\t0\t4\t12",   # + GC/AG, multimapping only
]


def _write(path: Path, text: str | bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text if isinstance(text, bytes) else text.encode())
    return path


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _fasta(directory: Path) -> Path:
    return _write(directory / "g.fa", "".join(f">{k}\n{v.decode()}\n" for k, v in SEQ.items()))


def _assembly(fasta: Path, md5: bool = True, sha: str | None = None) -> compatibility.Assembly:
    return compatibility.Assembly("g.fa", sha or _sha(fasta), {k: len(v) for k, v in SEQ.items()},
                                  {k: compatibility.sequence_md5(v) for k, v in SEQ.items()} if md5 else None)


def _manifest(directory: Path, sources: list[dict], name="m.json") -> Path:
    for src in sources:
        src.setdefault("type", "splice_junctions")
        src.setdefault("format", "star_sj")
    return _write(directory / name, json.dumps({"evidence_manifest": "1.0", "sources": sources}))


def _read(directory: Path, sources: list[dict], assembly=None):
    reg = registration.register(manifest.load([_manifest(directory, sources)]),
                                genome={"name": "g.fa", "sha256": assembly.sha256} if assembly else None)
    return reg, reading.read(reg, assembly, LABELS)


def _src(reg, sid):
    return {s.id: s for s in reg.sources}[sid]


def _check(src, check):
    return {c.check: c for c in src.checks}[check]


# -- the reader ------------------------------------------------------------------------------


def test_all_nine_star_fields_are_preserved_and_coordinates_converted(tmp_path):
    path = _write(tmp_path / "a.tab", "\n".join(LINES) + "\n")
    parsed = star_sj.parse(str(path))
    obs = parsed.observations
    assert list(obs["start0"]) == [100, 300, 50, 200]  # internal zero-based half-open: start0 = column 2 - 1
    assert list(obs["end"]) == [200, 420, 140, 260]  # = column 3 (inclusive end == half-open end)
    table = star_sj.observation_table(obs)
    written = table[["seqname", "start", "end", "strand_code", "motif_code", "star_annotated",
                     "unique_reads", "multimapping_reads", "max_overhang"]].astype(str)
    assert ["\t".join(row) for row in written.itertuples(index=False)] == LINES  # one-based output = STAR columns
    assert list(table["strand"]) == ["+", "-", ".", "+"]
    assert list(table["motif"]) == ["GT/AG", "CT/AC", "non_canonical", "GC/AG"]
    assert list(table["intron_length"]) == [100, 120, 90, 60]


def test_strands_positive_negative_and_undefined(tmp_path):
    text = "\n".join(LINES + ["chrA\t501\t560\t0\t1\t0\t1\t0\t20",   # canonical motif with undefined strand
                              "chrA\t601\t660\t2\t5\t0\t1\t0\t20"]) + "\n"  # AT/AC (+) reported on -
    fasta = _fasta(tmp_path)
    reg, rd = _read(tmp_path, [{"id": "s", "path": _write(tmp_path / "s.tab", text).name}], _assembly(fasta))
    obs = rd.by_source["s"].observations.set_index("start")
    assert len(obs) == 6  # an undefined-strand junction is one row: never copied to both strands
    assert obs.loc[51, "strand"] == "." and obs.loc[51, "record_status"] == "accepted"
    assert obs.loc[501, "reason"] == "motif_strand_inconsistent" and obs.loc[601, "reason"] == "motif_strand_inconsistent"
    assert set(obs.loc[[501, 601], "record_status"]) == {"rejected"}
    assert obs.loc[501, "strand"] == "."  # kept as reported
    s = _src(reg, "s")
    assert _check(s, "motif_strand_consistency").result == "warn"
    assert s.usability == "usable_with_limitations" and "motif_strand_inconsistent" in s.usability_reason


def test_malformed_lines_are_recorded_not_dropped(tmp_path):
    bad = [
        "chrA\t101\t200\t1\t1\t1\t5\t0",          # 8 columns
        "chrA\t101\t200\t1\t1\t1\t5\t0\t40\tx",    # 10 columns
        "chrA\t1o1\t200\t1\t1\t1\t5\t0\t40",       # non-integer start
        "chrA\t101\t200\t1\t1\t1\t-5\t0\t40",      # negative count
        "chrA\t0\t200\t1\t1\t1\t5\t0\t40",         # start below 1
        "chrA\t300\t200\t1\t1\t1\t5\t0\t40",       # end before start
        "chrA\t101\t200\t3\t9\t2\t5\t0\t40",       # strand, motif and annotated codes
        "\t101\t200\t1\t1\t1\t5\t0\t40",           # empty seqname
        "",                                         # blank line
    ]
    fasta = _fasta(tmp_path)
    path = _write(tmp_path / "bad.tab", "\n".join(LINES[:2] + bad) + "\n")
    reg, rd = _read(tmp_path, [{"id": "bad", "path": path.name}], _assembly(fasta))
    s = _src(reg, "bad")
    assert (s.records_read, s.records_valid, s.records_invalid) == (11, 2, 9)
    assert (s.records_accepted, s.records_rejected, s.records_unresolved) == (2, 9, 0)
    invalid = rd.by_source["bad"].invalid
    reasons = dict(zip(invalid["line"], invalid["reason"]))
    assert reasons[3] == "column_count:8" and reasons[4] == "column_count:10"
    assert reasons[5] == "non_integer:start" and reasons[6] == "negative:unique_reads"
    assert reasons[7] == "start_below_one" and reasons[8] == "end_before_start"
    assert reasons[9] == "strand_code;motif_code;annotated_flag" and reasons[10] == "seqname_invalid"
    assert reasons[11] == "blank_line"
    assert all(len(h) == 64 for h in invalid["raw_sha256"])
    assert _check(s, "field_values").result == "warn" and "invalid_records" in s.limitations_derived
    assert s.usability == "usable_with_limitations"


def test_unterminated_last_line_is_read_and_flagged(tmp_path):
    fasta = _fasta(tmp_path)
    path = _write(tmp_path / "t.tab", "\n".join(LINES))  # no final newline
    reg, _ = _read(tmp_path, [{"id": "t", "path": path.name}], _assembly(fasta))
    s = _src(reg, "t")
    assert s.records_accepted == 4 and _check(s, "final_newline").result == "warn"
    assert "final_newline_missing" in s.limitations_derived


def test_empty_files(tmp_path):
    fasta = _fasta(tmp_path)
    empty = _write(tmp_path / "empty.tab", b"")
    gz_empty = tmp_path / "empty.tab.gz"
    with gzip.open(gz_empty, "wb") as handle:
        handle.write(b"")
    reg, rd = _read(tmp_path, [{"id": "e", "path": empty.name, "assembly": {"fasta": {"sha256": _sha(fasta)}}},
                               {"id": "z", "path": gz_empty.name}], _assembly(fasta))
    e, z = _src(reg, "e"), _src(reg, "z")
    assert (e.processing_state, e.usability, e.usability_reason) == ("compatibility_checked", "unusable", "empty_file")
    assert (z.usability, z.usability_reason) == ("unusable", "no_records")  # compressed, but no records
    assert e.records_read == 0 and e.assembly_compatibility == "not_applicable"
    assert _check(e, "record_count").result == "warn" and "no_observations" in e.limitations_derived
    # an empty file cannot tell a failed run from zero junctions: never 'searched, none observed'
    assert set(rd.by_source["e"].sequences["search_status"]) == {"unknown_none_observed"}
    assert e.content_sha256 == z.content_sha256 != e.sha256


def test_duplicate_observations_are_never_summed(tmp_path):
    fasta = _fasta(tmp_path)
    text = "\n".join([LINES[0], LINES[1], LINES[0],              # exact copy of line 1
                      "chrA\t301\t420\t2\t2\t0\t9\t1\t38",       # same junction as line 2, other count
                      LINES[2]]) + "\n"
    reg, rd = _read(tmp_path, [{"id": "d", "path": _write(tmp_path / "d.tab", text).name}], _assembly(fasta))
    obs = rd.by_source["d"].observations.set_index("line")
    assert obs.loc[1, "record_status"] == "accepted" and obs.loc[3, "reason"] == "duplicate_exact"
    assert set(obs.loc[[2, 4], "reason"]) == {"duplicate_conflicting"}
    assert list(obs.loc[[2, 4], "unique_reads"]) == [3, 9]  # both kept as written, not summed
    s = _src(reg, "d")
    assert (s.records_accepted, s.records_rejected) == (2, 3)
    assert _check(s, "duplicate_records").observed == "1 exact copies rejected; 2 conflicting records rejected"
    prof = {(sec, key): v for _, _, sec, key, v in rd.by_source["d"].profile}
    assert prof[("content", "distinct_junctions")] == "3" and prof[("content", "duplicated_junctions")] == "2"


def test_no_threshold_is_applied(tmp_path):
    fasta = _fasta(tmp_path)
    text = "chrA\t101\t200\t1\t1\t0\t0\t0\t1\nchrA\t301\t305\t1\t1\t0\t1\t0\t0\n"  # zero reads; 5 bp intron; overhang 0
    reg, rd = _read(tmp_path, [{"id": "n", "path": _write(tmp_path / "n.tab", text).name}], _assembly(fasta))
    assert set(rd.by_source["n"].observations["record_status"]) == {"accepted"}


# -- assembly compatibility ---------------------------------------------------------------------


def test_sequence_name_mapping(tmp_path):
    fasta = _fasta(tmp_path)
    text = "\n".join(line.replace("chrA", "1").replace("chrB", "2") for line in LINES) + "\n"
    _write(tmp_path / "map.tsv", "# evidence\tfasta\n1\tchrA\n2,chrB\n")
    reg, rd = _read(tmp_path, [{"id": "m", "path": _write(tmp_path / "m.tab", text).name,
                                "assembly": {"seqname_map": "map.tsv"}}], _assembly(fasta))
    obs = rd.by_source["m"].observations
    assert list(obs["seqname"]) == ["1", "1", "2", "2"] and list(obs["seqid"]) == ["chrA", "chrA", "chrB", "chrB"]
    s = _src(reg, "m")
    assert _check(s, "seqname_map").result == "pass" and s.assembly_compatibility == "coordinates_compatible"
    unmapped, _ = _read(tmp_path / "u", [{"id": "u", "path": str(_write(tmp_path / "m.tab", text))}], _assembly(fasta))
    assert _src(unmapped, "u").assembly_compatibility == "incompatible"
    assert _src(unmapped, "u").usability == "incompatible"


def test_missing_sequences_and_out_of_bounds(tmp_path):
    fasta = _fasta(tmp_path)
    text = "\n".join(LINES + ["chrZ\t11\t50\t1\t1\t0\t2\t0\t20",    # sequence not in the FASTA
                              "chrB\t451\t520\t1\t1\t0\t2\t0\t20"]) + "\n"  # passes the end of chrB (500 bp)
    reg, rd = _read(tmp_path, [{"id": "p", "path": _write(tmp_path / "p.tab", text).name,
                                "assembly": {"fasta": {"sha256": _sha(fasta)}}}], _assembly(fasta))
    s = _src(reg, "p")
    obs = rd.by_source["p"].observations.set_index("line")
    assert (obs.loc[5, "placement"], obs.loc[5, "record_status"], obs.loc[5, "reason"]) == \
        ("not_in_assembly", "unresolved", "sequence_not_in_assembly")
    assert (obs.loc[6, "placement"], obs.loc[6, "record_status"]) == ("out_of_bounds", "rejected")
    assert (s.records_accepted, s.records_rejected, s.records_unresolved) == (4, 1, 1)
    assert s.assembly_compatibility == "partial" and s.usability == "usable_with_limitations"
    assert _check(s, "sequence_names").result == "warn" and _check(s, "coordinate_bounds").result == "fail"
    # a verified FASTA declaration contradicted by content is kept and flagged, not overridden
    assert _check(s, "declared_fasta_sha256").result == "pass"
    assert "assembly_declaration_contradicted" in s.limitations_derived
    seqs = rd.by_source["p"].sequences.set_index("evidence_seqname")
    assert seqs.loc["chrZ", "search_status"] == "observed_not_in_assembly" and seqs.loc["chrZ", "unresolved"] == 1


def test_search_status_distinguishes_unobserved_from_unsearched(tmp_path):
    fasta = _fasta(tmp_path)
    path = _write(tmp_path / "a.tab", LINES[0] + "\n")  # only chrA observed
    declared, rd1 = _read(tmp_path / "d", [{"id": "a", "path": str(path),
                                            "detection_limits": {"sequences_searched": ["chrA"]}}], _assembly(fasta))
    assert rd1.by_source["a"].sequences.set_index("seqid")["search_status"].to_dict() == {
        "chrA": "observed", "chrB": "not_searched"}
    verified, rd2 = _read(tmp_path / "v", [{"id": "a", "path": str(path),
                                            "assembly": {"fasta": {"sha256": _sha(fasta)}}}], _assembly(fasta))
    assert rd2.by_source["a"].sequences.set_index("seqid").loc["chrB", "search_status"] == "searched_none_observed"
    unknown, rd3 = _read(tmp_path / "x", [{"id": "a", "path": str(path)}], _assembly(fasta))
    assert rd3.by_source["a"].sequences.set_index("seqid").loc["chrB", "search_status"] == "unknown_none_observed"


def test_compatibility_levels_and_conflicting_assembly_declarations(tmp_path):
    fasta = _fasta(tmp_path)
    asm = _assembly(fasta)
    path = _write(tmp_path / "a.tab", "\n".join(LINES) + "\n")
    good = "".join(f"{k}\t{len(v)}\t{compatibility.sequence_md5(v)}\n" for k, v in SEQ.items())
    _write(tmp_path / "digests.tsv", "name\tlength\tmd5\n" + good)
    _write(tmp_path / "dict.tsv", "".join(f"{k}\t{len(v)}\t\n" for k, v in SEQ.items()))
    _write(tmp_path / "wrong.tsv", good.replace(compatibility.sequence_md5(SEQ["chrB"]), "0" * 32))
    other = "e" * 64
    reg, _ = _read(tmp_path, [
        {"id": "fasta", "path": path.name, "assembly": {"fasta": {"sha256": asm.sha256}}},
        {"id": "digest", "path": path.name, "assembly": {"fasta": {"sha256": other}, "sequence_digests": "digests.tsv"}},
        {"id": "dictionary", "path": path.name, "assembly": {"sequence_digests": "dict.tsv"}},
        {"id": "coords", "path": path.name},
        {"id": "contradiction", "path": path.name,
         "assembly": {"fasta": {"sha256": asm.sha256}, "sequence_digests": "wrong.tsv"}},
    ], asm)
    level = {s.id: s.assembly_compatibility for s in reg.sources}
    assert level == {"fasta": "fasta_identity_verified", "digest": "sequence_identity_verified",
                     "dictionary": "sequence_dictionary_compatible", "coords": "coordinates_compatible",
                     "contradiction": "partial"}
    usability = {s.id: s.usability for s in reg.sources}
    assert usability["fasta"] == usability["digest"] == "usable"
    assert usability["dictionary"] == usability["coords"] == "usable_with_limitations"
    digest = _src(reg, "digest")
    assert _check(digest, "declared_fasta_sha256").result == "warn"  # declared for another file: kept, not overridden
    assert "assembly_declaration_differs" in digest.limitations_derived
    assert "assembly_matched_by_names_and_lengths" in _src(reg, "dictionary").limitations_derived
    assert "assembly_matched_by_coordinates_only" in _src(reg, "coords").limitations_derived
    c = _src(reg, "contradiction")
    assert _check(c, "sequence_digests").result == "fail" and _check(c, "declared_fasta_sha256").result == "pass"
    assert (c.records_accepted, c.records_rejected) == (2, 2)  # chrB observations: declared_sequence_differs
    assert "assembly_declaration_contradicted" in c.limitations_derived


def test_sample_strain_is_kept_apart_from_the_alignment_assembly(tmp_path):
    fasta = _fasta(tmp_path)
    path = _write(tmp_path / "a.tab", "\n".join(LINES) + "\n")
    reg, _ = _read(tmp_path, [{"id": "ref", "path": path.name, "sample": {"strain": "REF"},
                               "assembly": {"fasta": {"sha256": _sha(fasta)}}},
                              {"id": "other", "path": path.name, "sample": {"strain": "OTHER"},
                               "assembly": {"fasta": {"sha256": _sha(fasta)}}, "limitations": ["non_reference_strain"]}],
                   _assembly(fasta))
    a, b = _src(reg, "ref"), _src(reg, "other")
    assert a.assembly_compatibility == b.assembly_compatibility == "fasta_identity_verified"
    assert a.usability == b.usability == "usable"
    table = registration.sources_table(reg).set_index("source_id")
    assert table.loc["other", "strain"] == "OTHER" and "non_reference_strain" in table.loc["other", "limitations_declared"]


def test_without_a_fasta_compatibility_is_not_checked(tmp_path):
    path = _write(tmp_path / "a.tab", "\n".join(LINES) + "\n")
    reg, rd = _read(tmp_path, [{"id": "a", "path": path.name}], None)
    s = _src(reg, "a")
    assert (s.processing_state, s.usability, s.assembly_compatibility) == ("read", "not_determined", "not_checked")
    assert (s.records_accepted, s.records_unresolved) == (0, 4)
    assert set(rd.by_source["a"].observations["reason"]) == {"assembly_not_checked"}
    assert _check(s, "coordinate_bounds").result == "not_performed"


# -- identities and determinism ----------------------------------------------------------------


def test_file_and_content_digests_are_distinct_and_independent_of_encoding(tmp_path):
    text = "\n".join(LINES) + "\n"
    plain = _write(tmp_path / "plain.tab", text)
    gz = tmp_path / "comp.tab.gz"
    with gzip.open(gz, "wb") as handle:
        handle.write(text.encode())
    shuffled = _write(tmp_path / "shuffled.tab", "\n".join(reversed(LINES)) + "\n")
    crlf = _write(tmp_path / "crlf.tab", text.replace("\n", "\r\n"))
    changed = _write(tmp_path / "changed.tab", text.replace("\t5\t0\t40", "\t6\t0\t40"))
    digests = {p.name: star_sj.parse(str(p)).content_sha256 for p in (plain, gz, shuffled, crlf, changed)}
    assert len({digests[n] for n in ("plain.tab", "comp.tab.gz", "shuffled.tab", "crlf.tab")}) == 1
    assert digests["changed.tab"] != digests["plain.tab"]
    assert len({_sha(p) for p in (plain, gz, shuffled, crlf)}) == 4
    assert digests["plain.tab"] != _sha(plain)
    assert star_sj.parse(str(gz)).compression == "gzip"
    # recomputable from the written observation table
    table = star_sj.observation_table(star_sj.parse(str(shuffled)).observations)
    lines = ["\t".join(map(str, r)) for r in table[["seqname", "start", "end", "strand_code", "motif_code",
                                                     "star_annotated", "unique_reads", "multimapping_reads",
                                                     "max_overhang"]].itertuples(index=False)]
    assert star_sj.canonical_digest(lines) == digests["plain.tab"]


def test_same_records_in_different_files_are_flagged(tmp_path):
    fasta = _fasta(tmp_path)
    text = "\n".join(LINES) + "\n"
    _write(tmp_path / "plain.tab", text)
    with gzip.open(tmp_path / "copy.tab.gz", "wb") as handle:
        handle.write(text.encode())
    reg, _ = _read(tmp_path, [{"id": "a_plain", "path": "plain.tab"}, {"id": "b_gzip", "path": "copy.tab.gz"}],
                   _assembly(fasta))
    a, b = _src(reg, "a_plain"), _src(reg, "b_gzip")
    assert a.sha256 != b.sha256 and a.content_sha256 == b.content_sha256 and not b.duplicate_of
    assert _check(b, "duplicate_normalised_content").observed == "a_plain"
    assert "duplicate_normalised_content" in b.limitations_derived
    assert _check(a, "duplicate_normalised_content").result == "warn"


def test_reading_is_deterministic(tmp_path):
    fasta = _fasta(tmp_path)
    path = _write(tmp_path / "a.tab", "\n".join(LINES + ["chrZ\t1\t9\t1\t1\t0\t1\t0\t5"]) + "\n")
    outputs = []
    for run in ("one", "two"):
        reg, rd = _read(tmp_path, [{"id": "a", "path": path.name}], _assembly(fasta))
        out = tmp_path / run
        reading.write(rd, out)
        registration.write(reg, out)
        outputs.append({p.relative_to(out).as_posix(): p.read_bytes() for p in sorted(out.rglob("*")) if p.is_file()})
    assert outputs[0] == outputs[1]


# -- isolation ---------------------------------------------------------------------------------


def test_failure_isolation_between_sources(tmp_path, monkeypatch):
    fasta = _fasta(tmp_path)
    good = _write(tmp_path / "good.tab", "\n".join(LINES) + "\n")
    _write(tmp_path / "boom.tab", "\n".join(LINES) + "\n")
    truncated = gzip.compress(("\n".join(LINES * 50) + "\n").encode())[:-30]
    _write(tmp_path / "trunc.tab.gz", truncated)
    _write(tmp_path / "x.tab.bz2", bz2.compress(("\n".join(LINES) + "\n").encode()))
    original = star_sj.parse

    def parse(path):
        if path.endswith("boom.tab"):
            raise RuntimeError("synthetic reader failure")
        return original(path)

    monkeypatch.setattr(star_sj, "parse", parse)
    reg, rd = _read(tmp_path, [{"id": "good", "path": good.name}, {"id": "boom", "path": "boom.tab"},
                               {"id": "trunc", "path": "trunc.tab.gz"}, {"id": "bz", "path": "x.tab.bz2"}],
                    _assembly(fasta))
    state = {s.id: (s.processing_state, s.usability) for s in reg.sources}
    assert state["good"] == ("compatibility_checked", "usable_with_limitations")  # coordinates only
    for sid in ("boom", "trunc", "bz"):
        assert state[sid] == ("read_failed", "unusable"), sid
        assert "read_failed" in _src(reg, sid).limitations_derived
    assert "reader_error:RuntimeError" in _check(_src(reg, "boom"), "parse").detail
    assert "unsupported_compression:bzip2" in _check(_src(reg, "bz"), "parse").detail
    assert list(rd.errors) == ["boom"]
    summary = reading.summary(reg, rd)
    assert summary["read_failed"] == ["boom", "bz", "trunc"] and summary["records"]["accepted"] == 4


# -- bundles -----------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def d0(tmp_path_factory):
    return write_d0(tmp_path_factory.mktemp("d0star"))


@pytest.fixture(scope="module")
def star_manifest(d0, tmp_path_factory):
    ev = tmp_path_factory.mktemp("star")
    good = _write(ev / "good.tab", "chr1\t100\t200\t1\t1\t1\t5\t0\t40\nchr2\t51\t140\t0\t0\t0\t2\t0\t30\n"
                                   "chrUn\t5\t50\t1\t1\t0\t1\t0\t10\n")
    _write(ev / "bad.tab", "not a star file\n")
    return _write(ev / "m.json", json.dumps({"evidence_manifest": "1.0", "sources": [
        {"id": "good", "type": "splice_junctions", "format": "star_sj", "path": good.name,
         "assembly": {"fasta": {"sha256": _sha(d0.fasta)}}},
        {"id": "bad", "type": "splice_junctions", "format": "star_sj", "path": "bad.tab"},
    ]}))


def _assess(d0, outdir, *extra, annotation=None):
    cli_main(["assess", "--genome", str(d0.fasta), "--annotation", str(annotation or d0.gff3), "--outdir", str(outdir),
              "--genetic-code-override", "chrM=2", "--no-report", *extra])
    return outdir


@pytest.fixture(scope="module")
def plain(d0, tmp_path_factory):
    return _assess(d0, tmp_path_factory.mktemp("s") / "plain")


@pytest.fixture(scope="module")
def gff3_star(d0, star_manifest, tmp_path_factory):
    return _assess(d0, tmp_path_factory.mktemp("s") / "gff3", "--evidence", str(star_manifest))


def test_bundle_with_star_evidence(d0, plain, gff3_star):
    a = json.loads((plain / "manifest.json").read_text())
    b = json.loads((gff3_star / "manifest.json").read_text())
    assert {k: v for k, v in b["outputs"].items() if not k.startswith("evidence/")} == a["outputs"]
    assert a["modules"] == b["modules"]
    ev = b["evidence"]
    assert ev["biological_assessment"] == "star_junction_support"  # M2.1b
    assert ev["reading"]["records"] == {"read": 4, "valid": 3, "invalid": 1, "accepted": 2, "rejected": 1, "unresolved": 1}
    assert ev["reading"]["usability"] == {"unusable": 1, "usable_with_limitations": 1}
    assert ev["reader_implementations"]["star_sj"]["fingerprint"] == components.component("ev_star_sj")["fingerprint"]
    sources = contract.read_tsv(gff3_star / "evidence" / "sources.tsv").set_index("source_id")
    assert sources.loc["good", "assembly_compatibility"] == "partial"  # chrUn is not in the D0 FASTA
    assert sources.loc["bad", "usability_reason"] == "no_valid_records"
    assert b["file_schemas"]["evidence/sources.tsv"] == "evidence_sources/1.1"
    metrics = contract.read_tsv(gff3_star / "metrics.tsv")
    assert set(metrics["module"]) <= set(components.MODULES)  # no evidence metric rows


def test_star_observations_identical_across_annotations(d0, star_manifest, gff3_star, tmp_path):
    gtf = _assess(d0, tmp_path / "gtf", "--evidence", str(star_manifest), annotation=d0.gtf)
    for rel in ("sources.tsv", "checks.tsv", "source_profiles.tsv", "sequence_compatibility.tsv.gz",
                "observations/star_sj.tsv.gz", "observations/star_sj.invalid.tsv", "evidence_set.json"):
        assert (gtf / "evidence" / rel).read_bytes() == (gff3_star / "evidence" / rel).read_bytes(), rel


def test_a_failing_reader_never_stops_the_assessment(d0, star_manifest, plain, tmp_path, monkeypatch):
    def boom(path):
        raise RuntimeError("synthetic")

    monkeypatch.setattr(star_sj, "parse", boom)
    out = _assess(d0, tmp_path / "boom", "--evidence", str(star_manifest))
    a = json.loads((plain / "manifest.json").read_text())
    b = json.loads((out / "manifest.json").read_text())
    assert {k: v for k, v in b["outputs"].items() if not k.startswith("evidence/")} == a["outputs"]
    assert b["evidence"]["reading"]["read_failed"] == ["bad", "good"]
    run_info = json.loads((out / "run_info.json").read_text())
    assert set(run_info["module_errors"]) == {"evidence_reader:bad", "evidence_reader:good"}


def test_report_shows_read_sources(gff3_star):
    data = render.load(gff3_star)
    assert {p["source_id"] for p in data["evidence"]["profiles"]} == {"good", "bad"}
    assert {s["source_id"]: s["records_read"] for s in data["evidence"]["sources"]} == {"bad": "1", "good": "3"}
    page = render.render(gff3_star)
    assert "Source content (descriptive)" in page and "Evidence registered and read" in page


def test_check_command_reads_sources(d0, star_manifest, tmp_path, capsys):
    out = tmp_path / "check"
    evidence_main(["check", "--evidence", str(star_manifest), "--genome", str(d0.fasta), "--outdir", str(out)])
    record = json.loads((out / "evidence_check.json").read_text())
    assert record["summary"]["reading"]["records"]["accepted"] == 2
    assert (out / "evidence" / "observations" / "star_sj.tsv.gz").exists()
    nofasta = tmp_path / "nofasta"
    evidence_main(["check", "--evidence", str(star_manifest), "--outdir", str(nofasta)])
    sources = contract.read_tsv(nofasta / "evidence" / "sources.tsv").set_index("source_id")
    assert sources.loc["good", "processing_state"] == "read" and sources.loc["good", "usability"] == "not_determined"
    assert not (nofasta / "evidence" / "sequence_compatibility.tsv.gz").exists()


def test_reader_is_its_own_component_outside_the_m1_closures():
    reader = components.component("ev_star_sj")
    files = set(reader["source_files"])
    assert {"assessment/evidence/readers/star_sj.py", "assessment/evidence/compatibility.py",
            "assessment/evidence/reading.py"} <= files
    assert "ev_star_sj" not in components.MODULES
    for module in components.MODULES:
        assert not any("evidence/" in f for f in components.component(module)["source_files"]), module
    spec = manifest.spec()
    assert spec["formats"]["star_sj"]["reader"] == "star_sj/1" and spec["definition_version"] == "2026-12.e2"
    assert set(pd.Series(spec["vocabularies"]["usability"]).index) >= {"usable", "usable_with_limitations", "incompatible"}
