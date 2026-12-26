"""Regression checks for accession-specific NCBI metadata and ENA fallback."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

from ensembl.genes.ensembl_loading.gff_metadata import (
    normalize_assembly_report_date,
    parse_assembly_report_metadata,
)
from ensembl.genes.metadata.core_meta_data import (
    get_assembly_metadata_with_fallback,
    get_ncbi_datasets_assembly_metadata,
)

MODULE = "ensembl.genes.metadata.core_meta_data"
METADATA_MODULE = "ensembl.genes.ensembl_loading.gff_metadata"


class RefseqAssemblyMetadataTests(unittest.TestCase):
    """Protect historical organism-name handling and NCBI identity."""

    def _response(self, accession, name, tax_id, level, date, biosample):
        response = Mock()
        response.json.return_value = {
            "reports": [
                {
                    "accession": accession,
                    "organism": {"tax_id": tax_id},
                    "assembly_info": {
                        "assembly_name": name,
                        "assembly_level": level,
                        "release_date": date,
                        "biosample": {"accession": biosample},
                    },
                }
            ]
        }
        return response

    def test_heterostelium_uses_assembly_taxid_not_historical_name(self):
        response = self._response(
            "GCF_000004825.1",
            "PolPal_Dec2009",
            670386,
            "Scaffold",
            "2010-01-29",
            "SAMN02953767",
        )
        with patch(f"{MODULE}.requests.get", return_value=response) as get:
            result = get_ncbi_datasets_assembly_metadata("GCF_000004825.1", {})
        self.assertEqual(result["organism.taxonomy_id"], "670386")
        self.assertEqual(result["organism.biosample_id"], "SAMN02953767")
        self.assertEqual(result["assembly.date"], "2010-01")
        self.assertEqual(result["assembly.level"], "Scaffold")
        self.assertEqual(get.call_args.kwargs["timeout"], (5, 20))

    def test_leishmania_has_correct_strain_taxid_and_biosample(self):
        response = self._response(
            "GCF_000002875.2",
            "ASM287v2",
            435258,
            "Chromosome",
            "2011-11-08",
            "SAMEA3138175",
        )
        with patch(f"{MODULE}.requests.get", return_value=response):
            result = get_ncbi_datasets_assembly_metadata("GCF_000002875.2", {})
        self.assertEqual(result["organism.taxonomy_id"], "435258")
        self.assertEqual(result["organism.biosample_id"], "SAMEA3138175")
        self.assertEqual(result["assembly.date"], "2011-11")

    def test_wrong_assembly_report_is_rejected(self):
        response = self._response(
            "GCF_999999999.1", "wrong", 1, "Contig", "2011-01-01", "SAMN1"
        )
        with patch(f"{MODULE}.requests.get", return_value=response):
            with self.assertRaises(ValueError):
                get_ncbi_datasets_assembly_metadata("GCF_000004825.1", {})

    def test_ena_not_called_when_ncbi_succeeds(self):
        with patch(
            f"{MODULE}.get_ncbi_datasets_assembly_metadata",
            return_value={"assembly.name": "OK"},
        ):
            with patch(f"{MODULE}.get_ena_metadata") as ena:
                result = get_assembly_metadata_with_fallback("GCF_A", "GCA_A", {})
        self.assertEqual(result, {"assembly.name": "OK"})
        ena.assert_not_called()

    def test_ena_fallback_after_ncbi_failure(self):
        with patch(
            f"{MODULE}.get_ncbi_datasets_assembly_metadata",
            side_effect=ValueError("unavailable"),
        ):
            with patch(
                f"{MODULE}.get_ena_metadata", return_value={"assembly.name": "ENA"}
            ):
                result = get_assembly_metadata_with_fallback("GCF_A", "GCA_A", {})
        self.assertEqual(result, {"assembly.name": "ENA"})

    def test_both_sources_fail_loudly(self):
        with patch(
            f"{MODULE}.get_ncbi_datasets_assembly_metadata",
            side_effect=ValueError("no NCBI"),
        ):
            with patch(f"{MODULE}.get_ena_metadata", side_effect=ValueError("no ENA")):
                with self.assertRaisesRegex(
                    RuntimeError, "Neither NCBI Datasets nor ENA"
                ):
                    get_assembly_metadata_with_fallback("GCF_A", "GCA_A", {})

    def test_report_date_month_precision(self):
        self.assertEqual(normalize_assembly_report_date("2010-01-29"), "2010-01-29")
        self.assertEqual(normalize_assembly_report_date("2010/01/29"), "2010-01-29")

    def test_production_name_uses_requested_species_not_historical_header(self):
        with TemporaryDirectory() as temporary:
            report = Path(temporary) / "assembly_report.txt"
            report.write_text(
                "# Assembly name: PolPal_Dec2009\n"
                "# Organism name: Heterostelium pallidum\n"
                "# Taxid: 13642\n"
                "# Date: 2010-01-29\n"
                "# GenBank assembly accession: GCA_000004825.1\n"
                "#\n"
            )
            with patch(f"{METADATA_MODULE}.get_annotation_report_url", return_value=""):
                result = parse_assembly_report_metadata(
                    report, "Heterostelium album", "GCF_000004825.1"
                )
        self.assertEqual(
            result["species.production_name"],
            "heterostelium_album_gcf000004825v1",
        )
        self.assertEqual(result["assembly.date"], "2010-01")
        self.assertEqual(result["genebuild.start_date"], "2010-01-29")
        self.assertEqual(result["species.scientific_name"], "Heterostelium pallidum")


if __name__ == "__main__":
    unittest.main()
