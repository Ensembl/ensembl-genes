"""
D0: a synthetic genome and annotation with known structure, written as an
equivalent GFF3 (Ensembl style, stop codon inside the CDS) and GTF (Ensembl
style, stop codon excluded from the CDS and given as a stop_codon feature),
plus a CDS-only GTF. Every coordinate is produced here, so tests compare module
outputs with values that are true by construction.

Transcripts (ids are the test's vocabulary):

  chr1 +  t_full          canonical 3-exon coding model with UTRs (GT-AG, GC-AG)
  chr1 +  t_alt           same gene, middle exon skipped (exons 1/3 shared:
                          multiple parents in GFF3)
  chr1 -  t_minus         2-exon coding model on the minus strand
  chr1 +  t_partial5      cds_start_NF, first CDS phase 2, no start codon
  chr1 +  t_partial3      cds_end_NF, no stop, CDS length 3n+1
  chr1 +  t_alt_start     CTG start (listed initiator of table 1)
  chr1 +  t_near_start    ACG start (near-cognate, not listed)
  chr1 +  t_gap1          1 bp CDS gap inside one exon (suspected correction)
  chr1 +  t_gap1_doc      same, with an exception attribute (documented)
  chr1 -  t_gap3_stop     3 bp CDS gap inside one exon that excises TGA
  chr1 +  t_intron3       3 bp exon gap (annotated intron, non-canonical)
  chr1 +  t_intron24      24 bp GT-AG intron
  chr1 +  t_intron30      30 bp CT-AC intron (non-canonical motif)
  chr1 +  t_intron60      60 bp GT-AG intron
  chr1 +  t_bad_phase     second CDS phase written wrong
  chr1 +  t_no_phase      CDS phase "."
  chr2 +  t_lnc           2-exon lncRNA
  chr2 +  t_single        single-exon coding, no UTR
  chr2 -  t_pseudo        processed pseudogene (no CDS)
  chr2 +  t_internal_stop undocumented in-frame TAA
  chr2 -  t_selenoprotein in-frame TGA documented by transl_except (Sec)
  chr2 +  t_overlap       overlapping exons (noncoding)
  chr2 +  t_cds_outside   CDS extends 5 bp past its exon
  chr2 +  t_out_of_bounds exon passes the end of chr2
  chrUn   t_unknown_seq   sequence absent from the FASTA
  chrM +  t_mito          table 2: ATA start, internal TGA (Trp), AGA stop
  scaf1 + t_ambiguous     R (ambiguity code) inside the CDS; scaffold has soft
                          masking and a 20 bp N run

CDS-only GTF (no exon/transcript rows, phase ".", stop codon excluded):

  chr1 +  c_complete      contiguous CDS
  chr1 +  c_gap1          two CDS segments 1 bp apart (unresolved CDS gap)
  chr1 +  c_intron        two CDS segments separated by a 100 bp GT-AG gap
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field
from pathlib import Path

BASES = "ACGT"
# Avoid stops of table 1 and table 2 so ORFs are valid under either code.
AVOID = {"TAA", "TAG", "TGA", "AGA", "AGG"}
_RC = str.maketrans("ACGTNacgtnRYry", "TGCANtgcanYRyr")


def rc(seq: str) -> str:
    return seq.translate(_RC)[::-1]


@dataclass
class Tx:
    tid: str
    gid: str
    seqid: str
    strand: str
    biotype: str
    exons: list  # genomic (start, end) zero-based half-open, transcript order
    cds: list  # genomic, transcript order; includes the stop codon when has_stop
    phases: list  # per CDS segment (int or "."), transcript order
    has_stop: bool = True
    start_complete: bool = True
    tags: list = field(default_factory=list)
    cds_attrs: dict = field(default_factory=dict)
    gene_biotype: str = ""
    expect: dict = field(default_factory=dict)

    @property
    def span(self):
        coords = [c for iv in self.exons + self.cds for c in iv]
        return min(coords), max(coords)


def phases_for(lengths: list[int], p0: int = 0) -> list[int]:
    out, phase = [], p0
    for length in lengths:
        out.append(phase)
        phase = (3 - ((length - phase) % 3)) % 3
    return out


class Genome:
    def __init__(self, seed: int = 7):
        self.rng = random.Random(seed)
        self.seqs: dict[str, list[str]] = {}

    def bases(self, n: int) -> str:
        return "".join(self.rng.choice(BASES) for _ in range(n))

    def codons(self, n: int) -> str:
        out = []
        while len(out) < n:
            c = self.bases(3)
            if c not in AVOID:
                out.append(c)
        return "".join(out)

    def intron(self, n: int, donor: str = "GT", acceptor: str = "AG") -> str:
        return donor + self.bases(n - 4) + acceptor

    def length(self, seqid: str) -> int:
        return sum(len(p) for p in self.seqs.setdefault(seqid, []))

    def append(self, seqid: str, seq: str) -> int:
        start = self.length(seqid)
        self.seqs[seqid].append(seq)
        return start

    def place(self, seqid: str, strand: str, pieces: list[tuple[str, str]]):
        """
        Place a locus given in transcript orientation as (kind, sequence) pieces:
        utr / cds (exonic), gap (exonic, splits the CDS), intron (splits exons).
        Returns genomic exons and CDS segments in transcript order.
        """
        self.append(seqid, self.bases(150))
        locus = "".join(seq for _, seq in pieces)
        exons, cds, pos = [], [], 0
        in_exon = in_cds = False
        for kind, seq in pieces:
            end = pos + len(seq)
            if kind == "intron":
                in_exon = in_cds = False
            else:
                if in_exon:
                    exons[-1][1] = end
                else:
                    exons.append([pos, end])
                    in_exon = True
                if kind == "cds":
                    if in_cds:
                        cds[-1][1] = end
                    else:
                        cds.append([pos, end])
                        in_cds = True
                else:
                    in_cds = False
            pos = end
        start = self.append(seqid, locus if strand == "+" else rc(locus))
        length = len(locus)

        def genomic(iv):
            s, e = iv
            return (start + s, start + e) if strand == "+" else (start + length - e, start + length - s)

        return [genomic(iv) for iv in exons], [genomic(iv) for iv in cds]


def _coding(genome, seqid, strand, tid, gid, pieces, p0=0, **kw) -> Tx:
    exons, cds = genome.place(seqid, strand, pieces)
    phases = phases_for([e - s for s, e in cds], p0)
    return Tx(tid, gid, seqid, strand, kw.pop("biotype", "protein_coding"), exons, cds, phases, **kw)


def build_d0() -> tuple[Genome, list[Tx], list[Tx]]:
    g = Genome()
    txs: list[Tx] = []
    # ---- chr1 ----------------------------------------------------------
    e1, e2, e3 = "ATG" + g.codons(29), g.codons(40), g.codons(20) + "TAA"
    full = _coding(
        g, "chr1", "+", "t_full", "g_full",
        [("utr", g.bases(30)), ("cds", e1), ("intron", g.intron(100)), ("cds", e2),
         ("intron", g.intron(80, "GC")), ("cds", e3), ("utr", g.bases(50))],
        tags=["basic", "Ensembl_canonical"],
        expect={"introns": [("GT", "AG", 100), ("GC", "AG", 80)]},
    )
    txs.append(full)
    alt_exons = [full.exons[0], full.exons[2]]
    alt_cds = [full.cds[0], full.cds[2]]
    txs.append(
        Tx("t_alt", "g_full", "chr1", "+", "protein_coding", alt_exons, alt_cds,
           phases_for([e - s for s, e in alt_cds]), tags=["basic"])
    )
    a, b = "ATG" + g.codons(40) + "G", "CA" + g.codons(30) + "TAG"
    txs.append(_coding(
        g, "chr1", "-", "t_minus", "g_minus",
        [("utr", g.bases(20)), ("cds", a), ("intron", g.intron(90)), ("cds", b), ("utr", g.bases(30))],
    ))
    a, b = "GC" + g.codons(20), g.codons(15) + "TAA"
    txs.append(_coding(
        g, "chr1", "+", "t_partial5", "g_partial5",
        [("cds", a), ("intron", g.intron(70)), ("cds", b), ("utr", g.bases(20))],
        p0=2, start_complete=False, tags=["cds_start_NF", "mRNA_start_NF"],
    ))
    a, b = "ATG" + g.codons(20), g.codons(15) + "A"
    txs.append(_coding(
        g, "chr1", "+", "t_partial3", "g_partial3",
        [("utr", g.bases(15)), ("cds", a), ("intron", g.intron(70)), ("cds", b)],
        has_stop=False, tags=["cds_end_NF", "mRNA_end_NF"],
    ))
    txs.append(_coding(
        g, "chr1", "+", "t_alt_start", "g_alt_start",
        [("utr", g.bases(10)), ("cds", "CTG" + g.codons(30) + "TGA"), ("utr", g.bases(10))],
    ))
    txs.append(_coding(
        g, "chr1", "+", "t_near_start", "g_near_start",
        [("utr", g.bases(10)), ("cds", "ACG" + g.codons(30) + "TAG"), ("utr", g.bases(10))],
    ))
    orf = "ATG" + g.codons(40) + "TAA"
    txs.append(_coding(
        g, "chr1", "+", "t_gap1", "g_gap1",
        [("utr", g.bases(10)), ("cds", orf[:61]), ("gap", "C"), ("cds", orf[61:]), ("utr", g.bases(10))],
        expect={"gap": ("suspected_sequence_correction", 1)},
    ))
    orf = "ATG" + g.codons(40) + "TAA"
    txs.append(_coding(
        g, "chr1", "+", "t_gap1_doc", "g_gap1_doc",
        [("utr", g.bases(10)), ("cds", orf[:50]), ("gap", "T"), ("cds", orf[50:]), ("utr", g.bases(10))],
        cds_attrs={"exception": "unclassified translation discrepancy"},
        expect={"gap": ("documented_sequence_correction", 1)},
    ))
    orf = "ATG" + g.codons(40) + "TAG"
    txs.append(_coding(
        g, "chr1", "-", "t_gap3_stop", "g_gap3_stop",
        [("utr", g.bases(10)), ("cds", orf[:60]), ("gap", "TGA"), ("cds", orf[60:]), ("utr", g.bases(10))],
        expect={"gap": ("suspected_sequence_correction", 3), "excised": "TGA"},
    ))
    for tid, n, donor, acceptor in (
        ("t_intron3", 3, "", ""),
        ("t_intron24", 24, "GT", "AG"),
        ("t_intron30", 30, "CT", "AC"),
        ("t_intron60", 60, "GT", "AG"),
    ):
        orf = "ATG" + g.codons(30) + "TAA"
        gap = "CCC" if n == 3 else g.intron(n, donor, acceptor)
        txs.append(_coding(
            g, "chr1", "+", tid, "g" + tid[1:],
            [("utr", g.bases(10)), ("cds", orf[:45]), ("intron", gap), ("cds", orf[45:]), ("utr", g.bases(10))],
            expect={"gap": ("annotated_intron", n), "motif": (gap[:2], gap[-2:])},
        ))
    bad = _coding(
        g, "chr1", "+", "t_bad_phase", "g_bad_phase",
        [("cds", "ATG" + g.codons(20) + "C"), ("intron", g.intron(70)), ("cds", "GT" + g.codons(10) + "TAA")],
    )
    bad.expect = {"expected_phases": list(bad.phases)}
    bad.phases = [0, 0]
    txs.append(bad)
    nophase = _coding(
        g, "chr1", "+", "t_no_phase", "g_no_phase",
        [("cds", "ATG" + g.codons(20)), ("intron", g.intron(70)), ("cds", g.codons(10) + "TAA")],
    )
    nophase.phases = [".", "."]
    txs.append(nophase)

    # ---- chr2 ----------------------------------------------------------
    exons, _ = g.place("chr2", "+", [("utr", g.bases(300)), ("intron", g.intron(120)), ("utr", g.bases(200))])
    txs.append(Tx("t_lnc", "g_lnc", "chr2", "+", "lncRNA", exons, [], [], has_stop=False))
    txs.append(_coding(g, "chr2", "+", "t_single", "g_single", [("cds", "ATG" + g.codons(100) + "TGA")]))
    exons, _ = g.place("chr2", "-", [("utr", g.bases(400))])
    txs.append(Tx("t_pseudo", "g_pseudo", "chr2", "-", "processed_pseudogene", exons, [], [], has_stop=False))
    orf = "ATG" + g.codons(20) + "TAA" + g.codons(20) + "TAG"
    txs.append(_coding(
        g, "chr2", "+", "t_internal_stop", "g_internal_stop",
        [("utr", g.bases(10)), ("cds", orf[:90]), ("intron", g.intron(80)), ("cds", orf[90:])],
        expect={"internal_stop": "undocumented"},
    ))
    orf = "ATG" + g.codons(10) + "TGA" + g.codons(10) + "TAA"
    sel = _coding(
        g, "chr2", "-", "t_selenoprotein", "g_selenoprotein",
        [("utr", g.bases(10)), ("cds", orf), ("utr", g.bases(10))],
        expect={"internal_stop": "documented"},
    )
    # TGA at CDS positions 34-36 (1-based, transcript orientation) -> genomic
    s, e = sel.cds[0]
    sel.cds_attrs = {"transl_except": f"(pos:complement({e - 35}..{e - 33}),aa:Sec)"}
    txs.append(sel)
    exons, _ = g.place("chr2", "+", [("utr", g.bases(250))])
    s, e = exons[0]
    txs.append(Tx("t_overlap", "g_overlap", "chr2", "+", "lncRNA", [(s, s + 120), (s + 100, e)], [], [], has_stop=False))
    out = _coding(g, "chr2", "+", "t_cds_outside", "g_cds_outside", [("cds", "ATG" + g.codons(30) + "TAA")])
    (s, e) = out.exons[0]
    out.exons = [(s, e - 5)]
    txs.append(out)
    g.append("chr2", g.bases(100))
    end = g.length("chr2")
    txs.append(Tx("t_out_of_bounds", "g_out_of_bounds", "chr2", "+", "lncRNA",
                  [(end - 60, end + 40)], [], [], has_stop=False))
    txs.append(Tx("t_unknown_seq", "g_unknown_seq", "chrUn_missing", "+", "lncRNA",
                  [(1000, 1200)], [], [], has_stop=False))

    # ---- chrM (table 2) ------------------------------------------------
    txs.append(_coding(
        g, "chrM", "+", "t_mito", "g_mito",
        [("cds", "ATA" + g.codons(10) + "TGA" + g.codons(10) + "AGA")],
        expect={"table": 2},
    ))
    g.append("chrM", g.bases(50))

    # ---- scaf1: soft masking, N run, ambiguity code -------------------
    g.append("scaf1", g.bases(100).lower())
    g.append("scaf1", "N" * 20)
    orf = "ATG" + g.codons(10) + "ARC" + g.codons(10) + "TAA"
    txs.append(_coding(g, "scaf1", "+", "t_ambiguous", "g_ambiguous", [("cds", orf)]))
    g.append("scaf1", g.bases(80).lower())

    # ---- CDS-only models ----------------------------------------------
    cds_only: list[Tx] = []
    for tid, gap in (("c_complete", None), ("c_gap1", "A"), ("c_intron", g.intron(100))):
        orf = "ATG" + g.codons(40) + "TAA"
        pieces = [("cds", orf)] if gap is None else [("cds", orf[:60]), ("intron", gap), ("cds", orf[60:])]
        cds_only.append(_coding(g, "chr1", "+", tid, "g" + tid[1:], pieces))
    g.append("chr1", g.bases(200))
    return g, txs, cds_only


# -- writers -------------------------------------------------------------------


def _attrs_gff(pairs) -> str:
    return ";".join(f"{k}={v}" for k, v in pairs if v not in (None, ""))


def _attrs_gtf(pairs) -> str:
    out = []
    for k, v in pairs:
        if v in (None, ""):
            continue
        for item in v if isinstance(v, list) else [v]:
            out.append(f'{k} "{item}";')
    return " ".join(out)


def _gene_spans(txs: list[Tx]) -> dict:
    genes = {}
    for t in txs:
        s, e = t.span
        if t.gid in genes:
            gs, ge, _, _, _ = genes[t.gid]
            genes[t.gid] = (min(s, gs), max(e, ge), t.seqid, t.strand, t.gene_biotype or t.biotype)
        else:
            genes[t.gid] = (s, e, t.seqid, t.strand, t.gene_biotype or t.biotype)
    return genes


def _minus(intervals, cut):
    out = []
    for s, e in intervals:
        pieces = [(s, e)]
        for cs, ce in cut:
            nxt = []
            for ps, pe in pieces:
                if ce <= ps or cs >= pe:
                    nxt.append((ps, pe))
                    continue
                if ps < cs:
                    nxt.append((ps, cs))
                if ce < pe:
                    nxt.append((ce, pe))
            pieces = nxt
        out.extend(pieces)
    return out


def _utrs(t: Tx, coding: list) -> list:
    if not t.cds:
        return []
    lo = min(s for s, _ in coding)
    hi = max(e for _, e in coding)
    rows = []
    for s, e in _minus(t.exons, [(lo, hi)]):
        left = e <= lo
        side = "5" if (left == (t.strand == "+")) else "3"
        rows.append((s, e, side))
    return rows


def write_gff3(txs: list[Tx], path: Path, shared_exons: dict | None = None) -> None:
    lines = ["##gff-version 3"]
    genes = _gene_spans(txs)
    shared_exons = shared_exons or {}
    emitted_shared = set()
    by_gene: dict[str, list[Tx]] = {}
    for t in txs:
        by_gene.setdefault(t.gid, []).append(t)
    for gid, (s, e, seqid, strand, gbt) in genes.items():
        lines.append("\t".join([seqid, "synthetic", "gene", str(s + 1), str(e), ".", strand, ".",
                                _attrs_gff([("ID", f"gene:{gid}"), ("gene_id", gid), ("biotype", gbt)])]))
        for t in by_gene[gid]:
            ts, te = t.span
            kind = "mRNA" if t.cds else ("pseudogenic_transcript" if "pseudogene" in t.biotype else "lnc_RNA")
            lines.append("\t".join([t.seqid, "synthetic", kind, str(ts + 1), str(te), ".", t.strand, ".",
                                    _attrs_gff([("ID", f"transcript:{t.tid}"), ("Parent", f"gene:{gid}"),
                                                ("transcript_id", t.tid), ("biotype", t.biotype),
                                                ("tag", ",".join(t.tags))])]))
            for es, ee in t.exons:
                parents = shared_exons.get((t.seqid, es, ee))
                if parents:
                    if (t.seqid, es, ee) in emitted_shared:
                        continue
                    emitted_shared.add((t.seqid, es, ee))
                    parent = ",".join(f"transcript:{p}" for p in parents)
                else:
                    parent = f"transcript:{t.tid}"
                lines.append("\t".join([t.seqid, "synthetic", "exon", str(es + 1), str(ee), ".", t.strand, ".",
                                        _attrs_gff([("Parent", parent)])]))
            for (cs, ce), phase in zip(t.cds, t.phases):
                lines.append("\t".join([t.seqid, "synthetic", "CDS", str(cs + 1), str(ce), ".", t.strand, str(phase),
                                        _attrs_gff([("ID", f"CDS:p_{t.tid}"), ("Parent", f"transcript:{t.tid}")]
                                                   + [(k, v.replace(",", "%2C")) for k, v in t.cds_attrs.items()])]))
            for us, ue, side in _utrs(t, t.cds):
                kind = "five_prime_UTR" if side == "5" else "three_prime_UTR"
                lines.append("\t".join([t.seqid, "synthetic", kind, str(us + 1), str(ue), ".", t.strand, ".",
                                        _attrs_gff([("Parent", f"transcript:{t.tid}")])]))
    path.write_text("\n".join(lines) + "\n")


def gtf_cds(t: Tx) -> tuple[list, tuple | None]:
    """CDS segments without the stop codon, and the stop codon interval."""
    if not t.cds or not t.has_stop:
        return list(t.cds), None
    cds = list(t.cds)
    s, e = cds[-1]
    if t.strand == "+":
        cds[-1], stop = (s, e - 3), (e - 3, e)
    else:
        cds[-1], stop = (s + 3, e), (s, s + 3)
    return [iv for iv in cds if iv[1] > iv[0]], stop


def write_gtf(txs: list[Tx], path: Path, cds_only: bool = False) -> None:
    lines = []
    genes = _gene_spans(txs)
    by_gene: dict[str, list[Tx]] = {}
    for t in txs:
        by_gene.setdefault(t.gid, []).append(t)
    for gid, (s, e, seqid, strand, gbt) in genes.items():
        base = [("gene_id", gid)]
        if not cds_only:
            lines.append("\t".join([seqid, "synthetic", "gene", str(s + 1), str(e), ".", strand, ".",
                                    _attrs_gtf(base + [("gene_biotype", gbt)])]))
        for t in by_gene[gid]:
            ids = base + [("transcript_id", t.tid)]
            if not cds_only:
                ts, te = t.span
                lines.append("\t".join([t.seqid, "synthetic", "transcript", str(ts + 1), str(te), ".", t.strand, ".",
                                        _attrs_gtf(ids + [("gene_biotype", gbt), ("transcript_biotype", t.biotype),
                                                          ("tag", t.tags)])]))
                for es, ee in t.exons:
                    lines.append("\t".join([t.seqid, "synthetic", "exon", str(es + 1), str(ee), ".", t.strand, ".",
                                            _attrs_gtf(ids)]))
            cds, stop = gtf_cds(t)
            for (cs, ce), phase in zip(cds, t.phases):
                lines.append("\t".join([t.seqid, "synthetic", "CDS", str(cs + 1), str(ce), ".", t.strand,
                                        "." if cds_only else str(phase),
                                        _attrs_gtf(ids + list(t.cds_attrs.items()))]))
            if cds_only:
                continue
            if t.cds and t.start_complete:
                first = t.cds[0]
                start = (first[0], first[0] + 3) if t.strand == "+" else (first[1] - 3, first[1])
                lines.append("\t".join([t.seqid, "synthetic", "start_codon", str(start[0] + 1), str(start[1]), ".",
                                        t.strand, "0", _attrs_gtf(ids)]))
            if stop:
                lines.append("\t".join([t.seqid, "synthetic", "stop_codon", str(stop[0] + 1), str(stop[1]), ".",
                                        t.strand, "0", _attrs_gtf(ids)]))
            for us, ue, side in _utrs(t, t.cds):
                kind = "five_prime_utr" if side == "5" else "three_prime_utr"
                lines.append("\t".join([t.seqid, "synthetic", kind, str(us + 1), str(ue), ".", t.strand, ".",
                                        _attrs_gtf(ids)]))
    path.write_text("\n".join(lines) + "\n")


def write_fasta(genome: Genome, path: Path, width: int = 60) -> None:
    out = []
    for seqid, parts in genome.seqs.items():
        seq = "".join(parts)
        out.append(f">{seqid} synthetic")
        out.extend(seq[i : i + width] for i in range(0, len(seq), width))
    path.write_text("\n".join(out) + "\n")


@dataclass
class D0:
    genome: Genome
    txs: list
    cds_only: list
    fasta: Path
    gff3: Path
    gtf: Path
    cds_only_gtf: Path

    def tx(self, tid: str) -> Tx:
        return next(t for t in self.txs + self.cds_only if t.tid == tid)

    def sequence(self, seqid: str) -> str:
        return "".join(self.genome.seqs[seqid])


def write_d0(directory: Path) -> D0:
    directory.mkdir(parents=True, exist_ok=True)
    genome, txs, cds_only = build_d0()
    full = next(t for t in txs if t.tid == "t_full")
    shared = {("chr1", *full.exons[0]): ["t_full", "t_alt"], ("chr1", *full.exons[2]): ["t_full", "t_alt"]}
    d0 = D0(genome, txs, cds_only, directory / "genome.fa", directory / "annotation.gff3",
            directory / "annotation.gtf", directory / "cds_only.gtf")
    write_fasta(genome, d0.fasta)
    write_gff3(txs, d0.gff3, shared)
    write_gtf(txs, d0.gtf)
    write_gtf(cds_only, d0.cds_only_gtf, cds_only=True)
    return d0


if __name__ == "__main__":
    import sys

    write_d0(Path(sys.argv[1]))
