"""RefSeq generic transcript biotype regression tests."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from ensembl.genes.ensembl_loading.gff_annotation import (
    prepare_annotation_for_load,
    resolve_biotype,
)
from ensembl.genes.ensembl_loading.gff_source_config import (
    GENERIC_GFF_CONFIG,
    REFSEQ_CONFIG,
)


class TestRefseqGenericTranscript(TestCase):
    """Check RNA evidence and the existing fallback rules."""

    def test_cgd3_1670(self) -> None:
        """Reduced GCF_000165345.1 example with synthetic coordinates and row IDs."""
        # Reported attributes are gene_biotype=misc_RNA and transcript gbkey=misc_RNA.
        # The original coordinates, strand and ID/Parent strings were unavailable.
        with TemporaryDirectory() as directory:
            path = Path(directory) / "GCF_000165345.1.gff3"
            path.write_text(
                "##gff-version 3\n"
                "3\tRefSeq\tgene\t1\t100\t.\t+\t.\t"
                "ID=gene-cgd3_1670;gbkey=Gene;gene_biotype=misc_RNA\n"
                "3\tRefSeq\ttranscript\t1\t100\t.\t+\t.\t"
                "ID=rna-cgd3_1670;Parent=gene-cgd3_1670;gbkey=misc_RNA\n"
                "3\tRefSeq\texon\t1\t100\t.\t+\t.\t"
                "ID=exon-cgd3_1670-1;Parent=rna-cgd3_1670;gbkey=misc_RNA\n",
                encoding="utf-8",
            )
            annotation = prepare_annotation_for_load(path)

        self.assertEqual(len(annotation.transcripts), 1)
        transcript = next(iter(annotation.transcripts.values()))
        self.assertEqual(annotation.genes[transcript.gene_id].biotype, "misc_RNA")
        self.assertEqual(len(transcript.exons), 1)
        self.assertFalse(annotation.cds_segments)
        self.assertEqual(transcript.biotype, "misc_RNA")

    def test_configured_rna_keys(self) -> None:
        """Each recognized RNA key wins over the accession fallback."""
        for key, expected in REFSEQ_CONFIG.transcript_biotype_overrides.items():
            if key.endswith("RNA"):
                with self.subTest(key=key):
                    self.assertEqual(
                        resolve_biotype("transcript", {"gbkey": key}, "XR_1"), expected
                    )

    def test_missing_parent(self) -> None:
        """Generic transcripts still require a parent, even with an RNA key."""
        with TemporaryDirectory() as directory:
            path = Path(directory) / "orphan.gff3"
            path.write_text(
                "##gff-version 3\n"
                "3\tRefSeq\ttranscript\t1\t100\t.\t+\t.\tID=rna-tx;gbkey=misc_RNA\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "missing required .*Parent"):
                prepare_annotation_for_load(path)

    def test_generic_rna_keys_and_fallbacks(self) -> None:
        """Use configured RNA names and preserve unsupported-key heuristics."""
        for key, identifier, expected in [
            ("misc_RNA", "NR_1", "misc_RNA"),
            ("ncRNA", "tx", "misc_RNA"),
            ("precursor_RNA", "tx", "misc_RNA"),
            ("lnc_RNA", "tx", "lncRNA"),
            ("rRNA", "tx", "rRNA"),
            ("tRNA", "tx", "tRNA"),
            ("snRNA", "tx", "snRNA"),
            ("snoRNA", "tx", "snoRNA"),
            ("miRNA", "tx", "miRNA"),
            ("mRNA", "tx", "protein_coding"),
            ("unknown_RNA", "tx", "protein_coding"),
            ("", "NR_1", "lncRNA"),
            ("", "XR_1", "lncRNA"),
            ("", "tx", "protein_coding"),
        ]:
            with self.subTest(key=key, identifier=identifier):
                self.assertEqual(
                    resolve_biotype("transcript", {"gbkey": key}, identifier), expected
                )

    def test_precedence_and_scope(self) -> None:
        """Explicit annotations and other source configurations retain priority."""
        config = GENERIC_GFF_CONFIG
        attrs = {"gbkey": "misc_RNA"}
        self.assertEqual(
            resolve_biotype("transcript", dict(attrs, transcript_biotype="tRNA"), "tx"),
            "tRNA",
        )
        self.assertEqual(
            resolve_biotype("transcript", dict(attrs, pseudo="true"), "tx"),
            "pseudogene",
        )
        pseudo = {"pseudo": "true", "transcript_biotype": "tRNA", **attrs}
        self.assertEqual(resolve_biotype("transcript", pseudo, "tx"), "pseudogene")
        pseudo["gbkey"] = "Transcribed_Pseudogene"
        self.assertEqual(
            resolve_biotype("transcript", pseudo, "tx"), "transcribed_pseudogene"
        )
        self.assertEqual(resolve_biotype("mRNA", attrs, "tx"), "protein_coding")
        self.assertEqual(
            resolve_biotype("transcript", attrs, "tx", source_config=config),
            resolve_biotype("transcript", {}, "tx", source_config=config),
        )
