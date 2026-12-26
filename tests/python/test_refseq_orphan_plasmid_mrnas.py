"""Parentless coding mRNAs on RefSeq plasmids."""

from pathlib import Path

import pytest

from ensembl.genes.ensembl_loading.gff_annotation import (
    parse_converted_gff3,
    prepare_annotation_for_load,
)
from ensembl.genes.ensembl_loading.gff_source_config import GENERIC_GFF_CONFIG

SEQ = "NC_001889.1"
REGION = f"{SEQ}\tRefSeq\tregion\t1\t12000\t.\t+\t.\tID=region-1;genome=plasmid\n"


def test_ddp5_opposite_strand_genes(tmp_path: Path) -> None:
    """Use representative exon and CDS rows at the two Ddp5 mRNA loci."""
    path = tmp_path / "ddp5.gff3"
    loci = [("d2", 3154, 5760), ("g6", 10509, 11024)]
    rows = REGION
    for gene, start, end in loci:
        tid = f"rna-{SEQ}:{start}..{end}"
        rows += (
            f"{SEQ}\tRefSeq\tgene\t{start}\t{end}\t.\t+\t.\tID=gene-{gene}\n"
            f"{SEQ}\tRefSeq\tmRNA\t{start}\t{end}\t.\t-\t.\tID={tid};gbkey=mRNA\n"
            f"{SEQ}\tRefSeq\texon\t{start}\t{end}\t.\t-\t.\tID=exon-test_{start};Parent={tid}\n"
            f"{SEQ}\tRefSeq\tCDS\t{start}\t{end}\t.\t-\t0\tParent={tid};protein_id=test_{start}\n"
        )
    path.write_text(rows, encoding="utf-8")
    annotation = prepare_annotation_for_load(path)
    for gene, start, end in loci:
        key = f"{SEQ}:{start}..{end}"
        transcript = annotation.transcripts[key]
        assert annotation.genes[gene].strand == 1
        assert transcript.gene_id == f"synthetic_gene_{key}"
        for record in (transcript, annotation.genes[transcript.gene_id]):
            assert record.biotype == "protein_coding"
            assert record.seq_name == SEQ
            assert (record.start, record.end, record.strand) == (start, end, -1)
        assert transcript.exons[0].stable_id == f"test_{start}"
        assert transcript.protein_id == f"test_{start}"
        for features in (transcript.exons, annotation.cds_segments[key]):
            (feature,) = features
            assert (feature.start, feature.end, feature.strand) == (start, end, -1)


MRNA = f"{SEQ}\tRefSeq\tmRNA\t1\t90\t.\t-\t.\tID=rna-x;gbkey=mRNA\n"
CDS = f"{SEQ}\tRefSeq\tCDS\t1\t90\t.\t-\t0\tParent=rna-x\n"


@pytest.mark.parametrize(
    "rows",
    [
        MRNA + CDS,
        REGION.replace(SEQ, "other") + MRNA + CDS,
        REGION + MRNA,
        REGION + MRNA + CDS.replace("rna-x", "rna-y"),
        REGION + MRNA + CDS + CDS.rstrip() + ";pseudo=true\n",
    ],
)
def test_missing_parent_remains_invalid(tmp_path: Path, rows: str) -> None:
    path = tmp_path / "invalid.gff3"
    path.write_text(rows, encoding="utf-8")
    with pytest.raises(
        ValueError, match="mRNA row is missing required attribute 'Parent'"
    ):
        parse_converted_gff3(path)


def test_generic_plasmid_requires_parent(tmp_path: Path) -> None:
    path = tmp_path / "generic.gff3"
    path.write_text(REGION + MRNA + CDS, encoding="utf-8")
    with pytest.raises(ValueError, match="Parent"):
        parse_converted_gff3(path, source_config=GENERIC_GFF_CONFIG)
