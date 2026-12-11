"""Regression tests for RefSeq orphan pseudogene mRNAs from GCF_000002445.2.

Run from the ensembl-genes virtual environment:
  python -m unittest discover -s tests/python -p 'test_refseq_orphan_pseudogene_mrnas.py' -v

Optional integration against the actual converted GFF3:
  REFSEQ_ORPHAN_GFF=/path/to/GCF_000002445.2_ASM244v1_ensembl.gff3 \
    python -m unittest discover -s tests/python -p 'test_refseq_orphan_pseudogene_mrnas.py' -v
"""

from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path

from ensembl.genes.ensembl_loading.gff_annotation import (
    _orphan_refseq_pseudogene_mrnas,
)


# Real parentless transcript IDs from the converted GFF3 for GCF_000002445.2.
# The last transcript has seven CDS segments; the others have one each.
ORPHANS = (
    ("rna-NC_008409.1:50428..52205", 1),
    ("rna-NC_008409.1:75424..77915", 1),
    ("rna-NC_008409.1:91365..99081", 1),
    ("rna-NC_008409.1:122050..128711", 1),
    ("rna-NC_008409.1:133484..135438", 1),
    ("rna-NC_008409.1:159343..166610", 1),
    ("rna-NC_008409.1:167799..174089", 1),
    ("rna-NC_008409.1:190759..196430", 1),
    ("rna-NC_008409.1:984460..985912", 1),
    ("rna-NC_008409.1:989446..989637", 1),
    ("rna-NC_008409.1:1058269..1059325", 7),
)


def feature(kind: str, start: int, end: int, attrs: str) -> str:
    return f"1\tRefSeq\t{kind}\t{start}\t{end}\t.\t-\t0\t{attrs}\n"


def transcript_with_cds(
    transcript_id: str,
    cds_count: int,
    *,
    missing_parent: bool = True,
    pseudo_segments: tuple[bool, ...] | None = None,
) -> str:
    if pseudo_segments is None:
        pseudo_segments = (True,) * cds_count
    if len(pseudo_segments) != cds_count:
        raise ValueError("Number of CDS flags must match CDS count")
    fields = [f"ID={transcript_id}", "gbkey=mRNA"]
    if not missing_parent:
        fields.append("Parent=gene-EXAMPLE")
    rows = [feature("mRNA", 100, 100 + cds_count * 50, ";".join(fields))]
    for index, pseudo in enumerate(pseudo_segments):
        start = 100 + index * 50
        attrs = f"ID=cds-{index}-{transcript_id};Parent={transcript_id};gbkey=CDS"
        if pseudo:
            attrs += ";pseudo=true"
        rows.append(feature("CDS", start, start + 30, attrs))
    return "".join(rows)


class OrphanRefseqPseudogeneMrnaTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.gff = Path(self.tmp.name) / "annotation.gff3"

    def detected(self, text: str) -> set[str]:
        self.gff.write_text("##gff-version 3\n" + text, encoding="utf-8")
        return set(_orphan_refseq_pseudogene_mrnas(str(self.gff)))

    def test_all_eleven_real_ids_including_seven_segment_cds(self) -> None:
        text = "".join(transcript_with_cds(tid, count) for tid, count in ORPHANS)
        self.assertEqual(self.detected(text), {tid for tid, _ in ORPHANS})

    def test_parented_transcript_is_not_selected(self) -> None:
        self.assertEqual(
            self.detected(transcript_with_cds("rna-parented", 1, missing_parent=False)),
            set(),
        )

    def test_parentless_functional_mrna_is_not_selected(self) -> None:
        self.assertEqual(
            self.detected(
                transcript_with_cds("rna-functional", 1, pseudo_segments=(False,))
            ),
            set(),
        )

    def test_parentless_mrna_with_mixed_cds_pseudo_flags_is_not_selected(self) -> None:
        self.assertEqual(
            self.detected(
                transcript_with_cds("rna-mixed", 3, pseudo_segments=(True, False, True))
            ),
            set(),
        )

    def test_parentless_mrna_with_no_cds_is_not_selected(self) -> None:
        self.assertEqual(
            self.detected(feature("mRNA", 100, 200, "ID=rna-no-cds;gbkey=mRNA")),
            set(),
        )

    def test_real_converted_refseq_gff_when_supplied(self) -> None:
        path = os.environ.get("REFSEQ_ORPHAN_GFF")
        if not path:
            self.skipTest("Set REFSEQ_ORPHAN_GFF for the real converted GFF3 check")
        self.assertEqual(
            set(_orphan_refseq_pseudogene_mrnas(path)),
            {tid for tid, _ in ORPHANS},
        )


if __name__ == "__main__":
    unittest.main()
