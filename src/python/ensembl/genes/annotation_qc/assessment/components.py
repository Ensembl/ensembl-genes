"""
Analytical components of the standalone assessment and their scheme-3 identity.

Each module's identity is the static import closure of its entry files plus the
data files it reads (identity.component_identity): a change to the code that
computes a module's values, to a definition or to a dependency version changes
the fingerprint; a change to the report (report/) or to the CLI does not. The
report has its own identity, recorded separately in report.html.
"""

from __future__ import annotations

from functools import lru_cache

from ensembl.genes.annotation_qc import identity
from ensembl.genes.annotation_qc.assessment.definitions import CLASSES_FILE, SPEC_FILE

EVIDENCE_SPEC_FILE = "assessment/data/evidence_spec.json"
EVIDENCE_SCHEMA_FILE = "assessment/data/evidence_manifest.schema.json"
EVIDENCE_DATA = (EVIDENCE_SPEC_FILE, EVIDENCE_SCHEMA_FILE)
JUNCTION_SUPPORT_FILE = "assessment/data/junction_support.json"

MODEL = ("assessment/model.py",)
SEQUENCE = ("assessment/genome.py",)

COMPONENTS: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "assembly": (("assessment/assembly.py",) + SEQUENCE, (SPEC_FILE,)),
    "composition": (("assessment/composition.py",) + MODEL, (SPEC_FILE, CLASSES_FILE)),
    "validity": (("assessment/validity.py",) + MODEL, (SPEC_FILE, CLASSES_FILE)),
    "cds_integrity": (("assessment/cds_integrity.py",) + MODEL + SEQUENCE, (SPEC_FILE, CLASSES_FILE)),
    "gaps": (("assessment/gaps.py",) + MODEL + SEQUENCE, (SPEC_FILE, CLASSES_FILE)),
    "reference": (("assessment/reference.py", "runners/pairwise_compare.py"), (SPEC_FILE,)),
    "bundle": (("assessment/runner.py",), (SPEC_FILE, CLASSES_FILE) + EVIDENCE_DATA + (JUNCTION_SUPPORT_FILE,)),
    # common evidence layer (manifests + source registration); not a metric module: never in MODULES
    "evidence_registration": (("assessment/evidence/registration.py",), EVIDENCE_DATA),
    # content readers: the reader, assembly placement and the reading stage (never in MODULES)
    "ev_star_sj": (("assessment/evidence/readers/star_sj.py", "assessment/evidence/compatibility.py",
                    "assessment/evidence/reading.py"), EVIDENCE_DATA),
    # support assessments on read evidence (never in MODULES; distinct from the readers)
    "ev_junction_support": (("assessment/evidence/support/junctions.py",), (JUNCTION_SUPPORT_FILE,)),
}
READER_COMPONENTS = {"star_sj": "ev_star_sj"}  # format -> component
SUPPORT_COMPONENTS = {"junction_support": "ev_junction_support"}
MODULES = ("assembly", "composition", "validity", "cds_integrity", "gaps", "reference")
REPORT = (("report/render.py",), ("report/templates/report.html", "report/templates/report.css",
                                    "report/templates/report.js"))


@lru_cache(maxsize=None)
def component(name: str) -> dict:
    entries, data = COMPONENTS[name]
    return identity.component_identity(name, entries, data)


def short(name: str) -> str:
    """Compact implementation label written on every metric row."""
    return f"{name}@{component(name)['fingerprint'][:16]}"


def report_identity() -> dict:
    entries, data = REPORT
    return identity.component_identity("report", entries, data)
