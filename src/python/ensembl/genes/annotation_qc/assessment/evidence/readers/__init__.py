"""
Evidence format readers (format -> module). Each module exposes parse(),
content_outcomes() and profile(); assessment/evidence/reading.py drives them,
places their observations on the assembly (compatibility.py) and writes them.
"""

from ensembl.genes.annotation_qc.assessment.evidence.readers import star_sj

READERS = {star_sj.FORMAT: star_sj}
