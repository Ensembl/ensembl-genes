"""The developer catalogues (docs/annotation_qc/catalogues) are internally consistent.

Runs docs/annotation_qc/catalogues/validate_catalogues.py: ids unique, every cross-reference resolves, no
dependency cycles, implemented paths exist and PROPOSED paths do not, no proposed item marked implemented.
"""

import runpy
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "docs/annotation_qc/catalogues/validate_catalogues.py"

pytestmark = pytest.mark.skipif(not SCRIPT.is_file(), reason="needs the source checkout")


def test_catalogues_are_consistent(capsys):
    main = runpy.run_path(str(SCRIPT))["main"]
    status = main([])
    out = capsys.readouterr().out
    assert status == 0, out
