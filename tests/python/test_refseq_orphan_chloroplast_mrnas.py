"""Regression tests for parentless RefSeq chloroplast coding transcripts."""

import os
import tempfile
import unittest
from pathlib import Path
from ensembl.genes.ensembl_loading.gff_annotation import (
    _orphan_refseq_chloroplast_coding_mrnas,
    _orphan_refseq_pseudogene_mrnas,
    parse_converted_gff3,
    reconcile_annotation,
)


def region(seq: str, genome: str) -> str:
    return (
        f"{seq}\tRefSeq\tregion\t1\t72585\t.\t+\t.\t"
        f"ID=region-{seq};genome={genome}\n"
    )


def coding_transcript(
    seq: str, index: int, *, parent: bool = False, pseudo: bool = False
) -> str:
    start = 29 + index * 1200
    end = start + 1199
    tid = f"rna-{seq}:{start}..{end}"
    parent_field = ";Parent=gene-existing" if parent else ""
    cds_pseudo = ";pseudo=true" if pseudo else ""
    return (
        f"{seq}\tRefSeq\tmRNA\t{start}\t{end}\t.\t+\t.\t"
        f"ID={tid};gbkey=mRNA{parent_field}\n"
        f"{seq}\tRefSeq\texon\t{start}\t{end}\t.\t+\t.\t"
        f"ID=exon-{index};Parent={tid};gbkey=mRNA\n"
        f"{seq}\tRefSeq\tCDS\t{start}\t{end}\t.\t+\t0\t"
        f"ID=cds-{index};Parent={tid};gbkey=CDS;"
        f"protein_id=YP_{index:07d}.1;transl_table=11{cds_pseudo}\n"
    )


class RefseqChloroplastOrphansTest(unittest.TestCase):
    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.gff = Path(tmp.name) / "test.gff3"

    def write_gff(self, content: str) -> str:
        self.gff.write_text("##gff-version 3\n" + content, encoding="utf-8")
        return str(self.gff)

    def test_all_57_chloroplast_coding_mrnas_are_recognized(self) -> None:
        text = region("Pltd", "chloroplast")
        text += "".join(coding_transcript("Pltd", index) for index in range(57))
        path = self.write_gff(text)
        self.assertEqual(len(_orphan_refseq_chloroplast_coding_mrnas(path)), 57)
        self.assertEqual(_orphan_refseq_pseudogene_mrnas(path), frozenset())

    def test_nuclear_orphan_remains_rejected(self) -> None:
        path = self.write_gff(region("Nuc", "chromosome") + coding_transcript("Nuc", 0))
        self.assertEqual(_orphan_refseq_chloroplast_coding_mrnas(path), frozenset())
        with self.assertRaisesRegex(ValueError, "Parent"):
            parse_converted_gff3(path)

    def test_pseudogene_orphan_not_classified_as_coding(self) -> None:
        path = self.write_gff(
            region("Pltd", "chloroplast") + coding_transcript("Pltd", 0, pseudo=True)
        )
        self.assertEqual(_orphan_refseq_chloroplast_coding_mrnas(path), frozenset())
        self.assertEqual(len(_orphan_refseq_pseudogene_mrnas(path)), 1)

    def test_parented_mrna_not_classified_as_orphan(self) -> None:
        path = self.write_gff(
            region("Pltd", "chloroplast") + coding_transcript("Pltd", 0, parent=True)
        )
        self.assertEqual(_orphan_refseq_chloroplast_coding_mrnas(path), frozenset())

    def test_parentless_chloroplast_mrna_retains_coding_biotype(self) -> None:
        path = self.write_gff(
            region("Pltd", "chloroplast") + coding_transcript("Pltd", 0)
        )
        annotation = reconcile_annotation(parse_converted_gff3(path))
        self.assertEqual(len(annotation.transcripts), 1)
        transcript = next(iter(annotation.transcripts.values()))
        self.assertEqual(transcript.biotype, "protein_coding")
        self.assertTrue(transcript.gene_id.startswith("synthetic_gene_"))
        self.assertEqual(annotation.genes[transcript.gene_id].biotype, "protein_coding")

    def test_real_micromonas_gff_when_supplied(self) -> None:
        path = os.environ.get("REFSEQ_CHLOROPLAST_GFF")
        if not path:
            self.skipTest("Set REFSEQ_CHLOROPLAST_GFF for real GCF_000090985.2 GFF3")
        self.assertEqual(len(_orphan_refseq_chloroplast_coding_mrnas(path)), 57)


if __name__ == "__main__":
    unittest.main()
