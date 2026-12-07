"""Regression tests for RefSeq tRNAs without explicit parent genes."""

from ensembl.genes.ensembl_loading.gff_annotation import (
    parse_converted_gff3,
    reconcile_annotation,
)


def test_refseq_orphan_trna_creates_synthetic_gene(tmp_path):
    """A RefSeq tRNA without Parent retains its transcript and exon."""

    gff = tmp_path / "orphan_trna.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "1\tRefSeq\ttRNA\t18353\t18424\t.\t-\t.\t"
        "ID=rna-NC_011129.2:18353..18424;gbkey=tRNA\n"
        "1\tRefSeq\texon\t18353\t18424\t.\t-\t.\t"
        "ID=exon-NC_011129.2:18353..18424-1;"
        "Parent=rna-NC_011129.2:18353..18424;gbkey=tRNA\n"
    )

    annotation = parse_converted_gff3(gff)
    annotation = reconcile_annotation(annotation)

    assert len(annotation.genes) == 1
    assert len(annotation.transcripts) == 1

    transcript = next(iter(annotation.transcripts.values()))
    gene = annotation.genes[transcript.gene_id]

    assert transcript.biotype == "tRNA"
    assert gene.biotype == "tRNA"

    assert gene.start == 18353
    assert gene.end == 18424
    assert gene.strand == -1

    assert len(transcript.exons) == 1
    assert transcript.exons[0].start == 18353
    assert transcript.exons[0].end == 18424


def test_refseq_trna_with_parent_preserves_existing_gene(tmp_path):
    """A tRNA with an explicit parent must not create a synthetic gene."""

    gff = tmp_path / "parented_trna.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "1\tRefSeq\tgene\t100\t170\t.\t+\t.\t"
        "ID=gene-TRNA001;gene_biotype=tRNA\n"
        "1\tRefSeq\ttRNA\t100\t170\t.\t+\t.\t"
        "ID=rna-TRNA001;Parent=gene-TRNA001;gbkey=tRNA\n"
        "1\tRefSeq\texon\t100\t170\t.\t+\t.\t"
        "ID=exon-TRNA001-1;Parent=rna-TRNA001;gbkey=tRNA\n"
    )

    annotation = reconcile_annotation(parse_converted_gff3(gff))

    assert len(annotation.genes) == 1
    assert len(annotation.transcripts) == 1

    transcript = next(iter(annotation.transcripts.values()))

    assert transcript.gene_id in annotation.genes
    assert not transcript.gene_id.startswith("synthetic_gene_")
    assert transcript.biotype == "tRNA"
    assert len(transcript.exons) == 1
