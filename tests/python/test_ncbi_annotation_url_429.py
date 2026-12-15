"""Rate-limit handling for non-critical NCBI annotation provenance URLs."""

import unittest
from unittest.mock import Mock

from requests import HTTPError

from ensembl.genes.ensembl_loading.ncbi_annotation_report import (
    NCBI_DATASETS_GENOME_URL,
    get_annotation_report_url,
)


class AnnotationReportRateLimitTest(unittest.TestCase):
    def test_429_uses_canonical_genome_page(self) -> None:
        session = Mock()
        response = session.get.return_value
        response.status_code = 429
        accession = "GCF_000147415.1"
        result = get_annotation_report_url(accession, session=session)
        self.assertEqual(result, NCBI_DATASETS_GENOME_URL.format(accession=accession))
        response.raise_for_status.assert_not_called()

    def test_other_http_failures_are_not_hidden(self) -> None:
        session = Mock()
        response = session.get.return_value
        response.status_code = 500
        response.raise_for_status.side_effect = HTTPError("server failure")
        with self.assertRaises(HTTPError):
            get_annotation_report_url("GCF_000208865.1", session=session)


if __name__ == "__main__":
    unittest.main()
