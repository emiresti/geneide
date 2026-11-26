"""Pre-mRNA Splicing PWM Scorer, Genetic Compiler & EJC-NMD Evaluator.

Implements:
1. Empirical human Position Weight Matrix (PWM) log-odds scoring (in bits):
   - 5' Donor Splice Site 9-mer [-3..-1 | +1..+6] around invariant GT
   - 3' Acceptor Splice Site 15-mer [-14..-1 | +1] (polypyrimidine tract + YAG|G)
   - Branch Point 7-mer YNYTRAY (RNA: YNYURAY) scanner 15-45 nt upstream of 3'SS
2. Mutation application (SNPs, insertions, deletions) with exact exon coordinate remapping.
3. The Genetic Compiler: canonical splicing, de novo cryptic splice-site activation
   (AG-scanning), canonical donor/acceptor loss resolution (cryptic rescue, exon
   skipping via Exon Definition collapse, or intron retention), mature mRNA assembly,
   Kozak/ATG ORF translation, and 50-55 nt Exon-Junction Complex (EJC) NMD evaluation.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any, Sequence

from .models import ExonAnnotation, GeneModel

VALID_BASES = frozenset("ACGT")

# Standard genetic code (DNA alphabet)
CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Empirical human 5' Donor Splice Site 9-mer PWM [-3, -2, -1 | +1, +2, +3, +4, +5, +6]
# Derived from human canonical GT-AG consensus frequencies (Shapiro & Senapathy / Yeo & Burge).
DONOR_5SS_FREQS: tuple[dict[str, float], ...] = (
    {"A": 0.34, "C": 0.37, "G": 0.18, "T": 0.11},  # -3 (C/A)
    {"A": 0.62, "C": 0.13, "G": 0.12, "T": 0.13},  # -2 (A)
    {"A": 0.10, "C": 0.03, "G": 0.80, "T": 0.07},  # -1 (G)
    {"A": 0.001, "C": 0.001, "G": 0.997, "T": 0.001},  # +1 (invariant G)
    {"A": 0.001, "C": 0.004, "G": 0.001, "T": 0.994},  # +2 (invariant T; minor GC)
    {"A": 0.55, "C": 0.04, "G": 0.35, "T": 0.06},  # +3 (A/G)
    {"A": 0.66, "C": 0.10, "G": 0.12, "T": 0.12},  # +4 (A)
    {"A": 0.09, "C": 0.05, "G": 0.80, "T": 0.06},  # +5 (G)
    {"A": 0.17, "C": 0.15, "G": 0.20, "T": 0.48},  # +6 (T)
)

# Empirical human 3' Acceptor Splice Site 15-mer PWM [-14..-1 | +1]
# Polypyrimidine tract [-14..-5], variable -4, Y -3, invariant AG [-2,-1], exonic +1
ACCEPTOR_3SS_FREQS: tuple[dict[str, float], ...] = (
    {"A": 0.11, "C": 0.33, "G": 0.11, "T": 0.45},  # -14
    {"A": 0.11, "C": 0.34, "G": 0.10, "T": 0.45},  # -13
    {"A": 0.10, "C": 0.35, "G": 0.09, "T": 0.46},  # -12
    {"A": 0.10, "C": 0.36, "G": 0.08, "T": 0.46},  # -11
    {"A": 0.09, "C": 0.36, "G": 0.08, "T": 0.47},  # -10
    {"A": 0.09, "C": 0.37, "G": 0.08, "T": 0.46},  # -9
    {"A": 0.09, "C": 0.37, "G": 0.07, "T": 0.47},  # -8
    {"A": 0.09, "C": 0.38, "G": 0.07, "T": 0.46},  # -7
    {"A": 0.10, "C": 0.38, "G": 0.07, "T": 0.45},  # -6
    {"A": 0.10, "C": 0.39, "G": 0.07, "T": 0.44},  # -5
    {"A": 0.25, "C": 0.28, "G": 0.22, "T": 0.25},  # -4 (N)
    {"A": 0.05, "C": 0.68, "G": 0.02, "T": 0.25},  # -3 (Y = C/T)
    {"A": 0.997, "C": 0.001, "G": 0.001, "T": 0.001},  # -2 (invariant A)
    {"A": 0.001, "C": 0.001, "G": 0.997, "T": 0.001},  # -1 (invariant G)
    {"A": 0.24, "C": 0.15, "G": 0.50, "T": 0.11},  # +1 (G preferred)
)

# Human Branch Point 7-mer PWM: Y N Y T R A Y (RNA: Y N Y U R A Y)
# Position index 5 (offset 0) is the branch-point Adenosine.
BRANCH_POINT_FREQS: tuple[dict[str, float], ...] = (
    {"A": 0.11, "C": 0.43, "G": 0.10, "T": 0.36},  # -5 (Y)
    {"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25},  # -4 (N)
    {"A": 0.10, "C": 0.46, "G": 0.09, "T": 0.35},  # -3 (Y)
    {"A": 0.03, "C": 0.06, "G": 0.03, "T": 0.88},  # -2 (T/U)
    {"A": 0.48, "C": 0.05, "G": 0.42, "T": 0.05},  # -1 (R = A/G)
    {"A": 0.96, "C": 0.015, "G": 0.015, "T": 0.01},  # 0 (Branch A)
    {"A": 0.06, "C": 0.52, "G": 0.06, "T": 0.36},  # +1 (Y)
)

# Precomputed log2-odds tables (bits vs uniform 0.25 background)
def _to_log_odds(freqs: tuple[dict[str, float], ...]) -> tuple[dict[str, float], ...]:
    return tuple(
        {base: math.log2(prob / 0.25) for base, prob in col.items()}
        for col in freqs
    )


DONOR_5SS_LOD = _to_log_odds(DONOR_5SS_FREQS)
ACCEPTOR_3SS_LOD = _to_log_odds(ACCEPTOR_3SS_FREQS)
BRANCH_POINT_LOD = _to_log_odds(BRANCH_POINT_FREQS)

# Biological compiler thresholds (in bits / nt)
DONOR_CANONICAL_THRESHOLD = 3.0
ACCEPTOR_CANONICAL_THRESHOLD = 3.0
BRANCH_POINT_THRESHOLD = 4.0
CRYPTIC_DONOR_THRESHOLD = 5.5
CRYPTIC_ACCEPTOR_THRESHOLD = 5.8
DE_NOVO_CRYPTIC_GAIN_MIN = 4.0
DE_NOVO_CRYPTIC_SCORE_MIN = 4.8
MIN_INTRON_LENGTH = 35
NMD_THRESHOLD_STRICT = 55
NMD_THRESHOLD_LOWER = 50


@dataclass(frozen=True)
class Mutation:
    """Single sequence edit in 1-based pre-mRNA coordinates.

    - Substitution: ``len(ref) == len(alt) > 0`` at 1-based ``pos``.
    - Deletion: ``len(ref) > len(alt)`` (commonly ``alt == ""``) starting at 1-based ``pos``.
    - Insertion: ``ref == ""`` and ``len(alt) > 0`` inserted *after* 1-based ``pos``
      (or VCF-style anchor where ``alt.startswith(ref)``).
    """

    pos: int  # 1-based pre-mRNA position
    ref: str
    alt: str

    def __post_init__(self) -> None:
        ref_u = self.ref.upper().replace("U", "T")
        alt_u = self.alt.upper().replace("U", "T")
        object.__setattr__(self, "ref", ref_u)
        object.__setattr__(self, "alt", alt_u)
        if self.pos < 1:
            raise ValueError(f"Mutation position must be >= 1, got {self.pos}")
        if not ref_u and not alt_u:
            raise ValueError("Mutation must specify at least ref or alt bases")
        for ch in ref_u + alt_u:
            if ch not in VALID_BASES:
                raise ValueError(f"Invalid nucleotide '{ch}' in mutation {self.label}")

    @property
    def kind(self) -> str:
        if len(self.ref) == len(self.alt):
            return "snp" if len(self.ref) == 1 else "mnp"
        if len(self.alt) < len(self.ref):
            return "del"
        return "ins"

    @property
    def label(self) -> str:
        if self.kind == "snp":
            return f"{self.pos}{self.ref}>{self.alt}"
        if self.kind == "del":
            if self.alt == "":
                return f"{self.pos}del{self.ref}"
            return f"{self.pos}{self.ref}>{self.alt}"
        if self.kind == "ins":
            if self.ref == "":
                return f"{self.pos}ins{self.alt}"
            return f"{self.pos}{self.ref}>{self.alt}"
        return f"{self.pos}{self.ref}>{self.alt}"

    def to_dict(self) -> dict[str, Any]:
        return {
            "pos": self.pos,
            "ref": self.ref,
            "alt": self.alt,
            "kind": self.kind,
            "label": self.label,
        }


def parse_mutation(spec: str | dict[str, Any] | Mutation, ref_seq: str | None = None) -> Mutation:
    """Parse a mutation string (e.g. ``112G>A``, ``86delAG``, ``100insT``) or dict."""
    if isinstance(spec, Mutation):
        return spec
    if isinstance(spec, dict):
        pos = int(spec["pos"])
        ref = str(spec.get("ref", ""))
        alt = str(spec.get("alt", ""))
        if not ref and ref_seq is not None and len(alt) == 1 and spec.get("kind") == "snp":
            ref = ref_seq[pos - 1]
        return Mutation(pos=pos, ref=ref, alt=alt)

    text = spec.strip().upper().replace("U", "T")
    # 1) SNP / MNP: 112G>A or 112:G>A
    m = re.fullmatch(r"(\d+):?([ACGT]+)>([ACGT]+)", text)
    if m:
        return Mutation(pos=int(m.group(1)), ref=m.group(2), alt=m.group(3))

    # 2) Deletion: 86delAG or 86_87delAG or 86_87del or del86-87
    m = re.fullmatch(r"(\d+)DEL([ACGT]+)", text)
    if m:
        return Mutation(pos=int(m.group(1)), ref=m.group(2), alt="")

    m = re.fullmatch(r"(?:DEL)?(\d+)[_-](\d+)(?:DEL)?([ACGT]*)", text)
    if m:
        start_1, end_1, bases = int(m.group(1)), int(m.group(2)), m.group(3)
        if end_1 < start_1:
            raise ValueError(f"Invalid deletion range in '{spec}'")
        if not bases:
            if ref_seq is None:
                raise ValueError(f"Deletion '{spec}' requires reference sequence to infer deleted bases")
            bases = ref_seq[start_1 - 1 : end_1]
        return Mutation(pos=start_1, ref=bases, alt="")

    # 3) Insertion: 100insATG or ins100:ATG
    m = re.fullmatch(r"(\d+)INS([ACGT]+)", text)
    if m:
        return Mutation(pos=int(m.group(1)), ref="", alt=m.group(2))

    m = re.fullmatch(r"INS(\d+):([ACGT]+)", text)
    if m:
        return Mutation(pos=int(m.group(1)), ref="", alt=m.group(2))

    raise ValueError(
        f"Cannot parse mutation '{spec}'. Expected formats like '112G>A', '86delAG', '100insT'."
    )


@dataclass(frozen=True)
class SpliceSiteScore:
    """PWM score result for a 5' donor or 3' acceptor candidate."""

    kind: str  # "donor" | "acceptor"
    pos: int   # 0-based exon|intron (donor) or intron|exon (acceptor) boundary
    motif: str
    dinucleotide: str
    score: float
    is_canonical_dinucleotide: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "pos": self.pos,
            "pos_1based": self.pos + 1,
            "motif": self.motif,
            "dinucleotide": self.dinucleotide,
            "score": round(self.score, 3),
            "is_canonical_dinucleotide": self.is_canonical_dinucleotide,
        }


@dataclass(frozen=True)
class BranchPointHit:
    """Best YNYTRAY (YNYURAY) branch-point motif upstream of a 3' splice site."""

    branch_a_pos: int  # 0-based position of the branch-point Adenosine
    motif: str
    score: float
    distance_to_acceptor: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "branch_a_pos": self.branch_a_pos,
            "branch_a_pos_1based": self.branch_a_pos + 1,
            "motif": self.motif,
            "score": round(self.score, 3),
            "distance_to_acceptor": self.distance_to_acceptor,
        }


@dataclass(frozen=True)
class SpliceEvent:
    """Single resolved splicing event (canonical, cryptic, exon-skip, or retention)."""

    intron_index: int  # 1-based intron index
    kind: str  # "canonical" | "cryptic_donor" | "cryptic_acceptor" | "exon_skip" | "intron_retention"
    donor_pos: int
    acceptor_pos: int
    canonical_donor_pos: int
    canonical_acceptor_pos: int
    donor_score: float
    acceptor_score: float
    wt_donor_score: float
    wt_acceptor_score: float
    donor_intact: bool
    acceptor_intact: bool
    branch_point: BranchPointHit | None
    skipped_exons: tuple[int, ...] = ()
    retained_length: int = 0
    delta_bases: int = 0
    note: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "intron_index": self.intron_index,
            "kind": self.kind,
            "donor_pos": self.donor_pos,
            "acceptor_pos": self.acceptor_pos,
            "donor_pos_1based": self.donor_pos + 1,
            "acceptor_pos_1based": self.acceptor_pos + 1,
            "canonical_donor_pos": self.canonical_donor_pos,
            "canonical_acceptor_pos": self.canonical_acceptor_pos,
            "donor_score": round(self.donor_score, 3),
            "acceptor_score": round(self.acceptor_score, 3),
            "wt_donor_score": round(self.wt_donor_score, 3),
            "wt_acceptor_score": round(self.wt_acceptor_score, 3),
            "donor_delta": round(self.donor_score - self.wt_donor_score, 3),
            "acceptor_delta": round(self.acceptor_score - self.wt_acceptor_score, 3),
            "donor_intact": self.donor_intact,
            "acceptor_intact": self.acceptor_intact,
            "branch_point": self.branch_point.to_dict() if self.branch_point else None,
            "skipped_exons": list(self.skipped_exons),
            "retained_length": self.retained_length,
            "delta_bases": self.delta_bases,
            "note": self.note,
        }


@dataclass(frozen=True)
class NMDVerdict:
    """Nonsense-Mediated Decay (NMD) evaluation under the 50-55 nt EJC rule."""

    status: str  # "NORMAL" | "NMD_TRIGGERED" | "NMD_BORDERLINE" | "NMD_ESCAPE" | "NONSTOP_DECAY" | "NO_ORF"
    triggers_nmd: bool
    is_ptc: bool
    stop_codon: str | None
    stop_codon_mrna: int | None
    stop_codon_prem: int | None
    last_ejc_mrna: int | None
    last_ejc_prem: int | None
    distance_to_last_ejc: int | None  # positive => upstream of final EJC
    nmd_boundary_50_mrna: int | None
    nmd_boundary_55_mrna: int | None
    nmd_boundary_50_prem: int | None
    nmd_boundary_55_prem: int | None
    explanation: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "status": self.status,
            "triggers_nmd": self.triggers_nmd,
            "is_ptc": self.is_ptc,
            "stop_codon": self.stop_codon,
            "stop_codon_mrna": self.stop_codon_mrna,
            "stop_codon_prem": self.stop_codon_prem,
            "last_ejc_mrna": self.last_ejc_mrna,
            "last_ejc_prem": self.last_ejc_prem,
            "distance_to_last_ejc": self.distance_to_last_ejc,
            "nmd_boundary_50_mrna": self.nmd_boundary_50_mrna,
            "nmd_boundary_55_mrna": self.nmd_boundary_55_mrna,
            "nmd_boundary_50_prem": self.nmd_boundary_50_prem,
            "nmd_boundary_55_prem": self.nmd_boundary_55_prem,
            "explanation": self.explanation,
        }


@dataclass
class CompileResult:
    """Complete output of compiling a pre-mRNA transcript."""

    gene_id: str
    prem_sequence: str
    exons: tuple[ExonAnnotation, ...]
    mutations: tuple[Mutation, ...]
    mutation_locations: list[dict[str, Any]]
    splice_events: list[SpliceEvent]
    spliced_segments: list[dict[str, Any]]
    included_exons: list[int]
    skipped_exons: list[int]
    retained_introns: list[int]
    mature_mrna: str
    junction_positions_mrna: list[int]
    mrna_to_prem: list[int]
    orf_start_mrna: int | None
    orf_start_prem: int | None
    stop_codon_mrna: int | None
    stop_codon_prem: int | None
    protein: str
    nmd: NMDVerdict
    warnings: list[str] = field(default_factory=list)

    @property
    def has_splicing_change(self) -> bool:
        return any(ev.kind != "canonical" for ev in self.splice_events)

    def to_dict(self, include_sequences: bool = True) -> dict[str, Any]:
        data: dict[str, Any] = {
            "gene_id": self.gene_id,
            "prem_length": len(self.prem_sequence),
            "exons": [e.to_dict() for e in self.exons],
            "mutations": [m.to_dict() for m in self.mutations],
            "mutation_locations": self.mutation_locations,
            "splice_events": [ev.to_dict() for ev in self.splice_events],
            "spliced_segments": self.spliced_segments,
            "included_exons": self.included_exons,
            "skipped_exons": self.skipped_exons,
            "retained_introns": self.retained_introns,
            "has_splicing_change": self.has_splicing_change,
            "mature_mrna_length": len(self.mature_mrna),
            "junction_positions_mrna": self.junction_positions_mrna,
            "orf_start_mrna": self.orf_start_mrna,
            "orf_start_prem": self.orf_start_prem,
            "stop_codon_mrna": self.stop_codon_mrna,
            "stop_codon_prem": self.stop_codon_prem,
            "protein_length": len(self.protein),
            "protein": self.protein,
            "nmd": self.nmd.to_dict(),
            "warnings": self.warnings,
        }
        if include_sequences:
            data["prem_sequence"] = self.prem_sequence
            data["mature_mrna"] = self.mature_mrna
            data["mature_rna"] = self.mature_mrna.replace("T", "U")
        return data


def score_donor_5ss(seq: str, donor_pos: int) -> SpliceSiteScore:
    """Score a 5' donor splice site at 0-based ``donor_pos`` (first base of intron).

    Extracts the 9-mer ``seq[donor_pos - 3 : donor_pos + 6]`` (``[-3..-1 | +1..+6]``)
    and computes the sum of log2-odds scores in bits.
    """
    start = donor_pos - 3
    end = donor_pos + 6
    if start < 0 or end > len(seq):
        return SpliceSiteScore("donor", donor_pos, "", "", -30.0, False)
    motif = seq[start:end]
    dinuc = motif[3:5]
    score = 0.0
    for idx, base in enumerate(motif):
        score += DONOR_5SS_LOD[idx].get(base, -8.0)
    return SpliceSiteScore(
        kind="donor",
        pos=donor_pos,
        motif=f"{motif[:3]}|{motif[3:]}",
        dinucleotide=dinuc,
        score=score,
        is_canonical_dinucleotide=(dinuc == "GT"),
    )


def score_acceptor_3ss(seq: str, acceptor_pos: int) -> SpliceSiteScore:
    """Score a 3' acceptor splice site at 0-based ``acceptor_pos`` (first base of exon).

    Extracts the 15-mer ``seq[acceptor_pos - 14 : acceptor_pos + 1]`` (``[-14..-1 | +1]``)
    and computes the sum of log2-odds scores in bits.
    """
    start = acceptor_pos - 14
    end = acceptor_pos + 1
    if start < 0 or end > len(seq):
        return SpliceSiteScore("acceptor", acceptor_pos, "", "", -30.0, False)
    motif = seq[start:end]
    dinuc = motif[12:14]
    score = 0.0
    for idx, base in enumerate(motif):
        score += ACCEPTOR_3SS_LOD[idx].get(base, -8.0)
    return SpliceSiteScore(
        kind="acceptor",
        pos=acceptor_pos,
        motif=f"{motif[:14]}|{motif[14:]}",
        dinucleotide=dinuc,
        score=score,
        is_canonical_dinucleotide=(dinuc == "AG"),
    )


def scan_branch_point(
    seq: str,
    acceptor_pos: int,
    min_dist: int = 15,
    max_dist: int = 45,
    intron_start: int = 0,
) -> BranchPointHit | None:
    """Scan ``[acceptor_pos - max_dist, acceptor_pos - min_dist]`` for the strongest YNYTRAY branch point."""
    low = max(intron_start + 5, acceptor_pos - max_dist)
    high = min(len(seq) - 2, acceptor_pos - min_dist)
    best: BranchPointHit | None = None
    for a_pos in range(low, high + 1):
        w_start = a_pos - 5
        w_end = a_pos + 2
        if w_start < intron_start or w_end > acceptor_pos - 2:
            continue
        motif = seq[w_start:w_end]
        score = 0.0
        for idx, base in enumerate(motif):
            score += BRANCH_POINT_LOD[idx].get(base, -6.0)
        if best is None or score > best.score:
            best = BranchPointHit(
                branch_a_pos=a_pos,
                motif=motif,
                score=score,
                distance_to_acceptor=acceptor_pos - a_pos,
            )
    return best


def _score_kozak(seq: str, atg_pos: int) -> float:
    """Compute a lightweight Kozak initiation context score for an ATG at ``atg_pos``."""
    score = 0.0
    if atg_pos >= 3 and seq[atg_pos - 3] in ("A", "G"):
        score += 3.0
    if atg_pos + 3 < len(seq) and seq[atg_pos + 3] == "G":
        score += 2.0
    if atg_pos >= 1 and seq[atg_pos - 1] == "C":
        score += 0.8
    if atg_pos >= 2 and seq[atg_pos - 2] == "C":
        score += 0.6
    if atg_pos >= 4 and seq[atg_pos - 4] == "C":
        score += 0.5
    return score


def translate_cds(mrna: str, start: int = 0) -> tuple[str, int | None, str | None]:
    """Translate ``mrna`` from ``start`` until the first in-frame stop codon.

    Returns ``(protein_seq, stop_codon_index_or_None, stop_codon_str_or_None)``.
    """
    aa: list[str] = []
    pos = start
    n = len(mrna)
    while pos + 3 <= n:
        codon = mrna[pos : pos + 3]
        res = CODON_TABLE.get(codon, "X")
        if res == "*":
            return "".join(aa), pos, codon
        aa.append(res)
        pos += 3
    return "".join(aa), None, None


def _annotate_mutation_region(pos0: int, exons: Sequence[ExonAnnotation]) -> str:
    """Describe which exon or intron a 0-based pre-mRNA coordinate occupies."""
    for ex in exons:
        if ex.start <= pos0 < ex.end:
            return ex.name
    for idx in range(len(exons) - 1):
        i_start = exons[idx].end
        i_end = exons[idx + 1].start
        if i_start <= pos0 < i_end:
            from_donor = pos0 - i_start + 1
            from_acceptor = i_end - pos0
            if from_donor <= 10:
                return f"IVS{idx + 1}+{from_donor}"
            if from_acceptor <= 25:
                return f"IVS{idx + 1}-{from_acceptor}"
            return f"IVS{idx + 1} (pos +{from_donor})"
    return "Intergenic"


def apply_mutations(
    seq: str,
    exons: Sequence[ExonAnnotation],
    mutations: Sequence[Mutation],
) -> tuple[str, tuple[ExonAnnotation, ...], list[dict[str, Any]], dict[int, int]]:
    """Apply sorted non-overlapping mutations to ``seq`` and remap exon coordinates.

    Returns ``(mut_seq, remapped_exons, mutation_locations, mut_pos_to_wt_pos)``.
    """
    if not mutations:
        id_map = {i: i for i in range(len(seq))}
        return seq, tuple(exons), [], id_map

    # Sort by 1-based position ascending and validate bounds & reference alleles
    ordered = sorted(mutations, key=lambda m: (m.pos, 0 if m.ref else 1))
    seq_len = len(seq)
    last_end0 = -1
    validated: list[tuple[int, int, Mutation]] = []

    for mut in ordered:
        if mut.ref == "":
            # Pure insertion immediately after 1-based pos (0-based index = mut.pos)
            start0 = mut.pos
            end0 = mut.pos
            if start0 > seq_len:
                raise ValueError(f"Insertion position {mut.pos} out of range (1..{seq_len})")
            if start0 < last_end0:
                raise ValueError(f"Overlapping mutation at position {mut.pos}")
        else:
            start0 = mut.pos - 1
            end0 = start0 + len(mut.ref)
            if end0 > seq_len:
                raise ValueError(
                    f"Mutation {mut.label} exceeds sequence length ({seq_len})"
                )
            actual = seq[start0:end0]
            if actual != mut.ref:
                raise ValueError(
                    f"Reference mismatch at pos {mut.pos}: expected '{mut.ref}', found '{actual}'"
                )
            if start0 < last_end0:
                raise ValueError(f"Overlapping mutations around position {mut.pos}")
            last_end0 = end0
        validated.append((start0, end0, mut))

    # Build mutated sequence and WT->Mut coordinate shift function
    chunks: list[str] = []
    mut_to_wt: dict[int, int] = {}
    mut_locations: list[dict[str, Any]] = []
    cursor_wt = 0
    cursor_mut = 0

    for start0, end0, mut in validated:
        # Unchanged prefix
        prefix_len = start0 - cursor_wt
        if prefix_len > 0:
            chunks.append(seq[cursor_wt:start0])
            for k in range(prefix_len):
                mut_to_wt[cursor_mut + k] = cursor_wt + k
            cursor_mut += prefix_len

        mut_start_in_mut = cursor_mut
        chunks.append(mut.alt)
        for k in range(len(mut.alt)):
            mut_to_wt[cursor_mut + k] = min(start0 + k, seq_len - 1)
        cursor_mut += len(mut.alt)

        region_label = _annotate_mutation_region(
            start0 if start0 < seq_len else seq_len - 1, exons
        )
        mut_locations.append(
            {
                **mut.to_dict(),
                "wt_pos0": start0,
                "mut_pos0": mut_start_in_mut,
                "mut_pos_1based": mut_start_in_mut + 1,
                "delta": len(mut.alt) - len(mut.ref),
                "region": region_label,
            }
        )
        cursor_wt = end0

    # Remaining suffix
    if cursor_wt < seq_len:
        suffix_len = seq_len - cursor_wt
        chunks.append(seq[cursor_wt:])
        for k in range(suffix_len):
            mut_to_wt[cursor_mut + k] = cursor_wt + k

    mut_seq = "".join(chunks)

    # Remap exon boundary positions cleanly
    def remap_boundary(wt_b: int, is_end: bool) -> int:
        shift = 0
        for start0, end0, mut in validated:
            delta = len(mut.alt) - len(mut.ref)
            if end0 <= wt_b:
                # Edit lies completely before boundary (or insertion at wt_b when is_end=False)
                if start0 == end0 == wt_b and not is_end:
                    shift += delta
                elif end0 <= wt_b and not (start0 == end0 == wt_b and is_end):
                    shift += delta
            elif start0 < wt_b < end0:
                # Deletion spans across the boundary: pin to edit end in mutant coords
                return start0 + shift + len(mut.alt)
        return wt_b + shift

    remapped: list[ExonAnnotation] = []
    for ex in exons:
        new_s = max(0, min(len(mut_seq), remap_boundary(ex.start, is_end=False)))
        new_e = max(new_s, min(len(mut_seq), remap_boundary(ex.end, is_end=True)))
        remapped.append(ExonAnnotation(ex.index, ex.name, new_s, new_e))

    return mut_seq, tuple(remapped), mut_locations, mut_to_wt


def _find_cryptic_donor(
    seq: str,
    canon_donor: int,
    exon_start: int,
    acceptor_pos: int,
) -> SpliceSiteScore | None:
    """Search nearby exonic/intronic window around a broken 5'SS for a cryptic GT donor."""
    low = max(exon_start + 12, canon_donor - 45)
    high = min(acceptor_pos - MIN_INTRON_LENGTH, canon_donor + 45)
    best: SpliceSiteScore | None = None
    for pos in range(low, high + 1):
        if pos == canon_donor:
            continue
        if pos + 2 > len(seq) or seq[pos : pos + 2] != "GT":
            continue
        sc = score_donor_5ss(seq, pos)
        if sc.score >= CRYPTIC_DONOR_THRESHOLD:
            # Prefer highest PWM score; break ties by proximity to canonical donor
            if best is None or (sc.score, -abs(pos - canon_donor)) > (
                best.score,
                -abs(best.pos - canon_donor),
            ):
                best = sc
    return best


def _find_cryptic_acceptor(
    seq: str,
    canon_acceptor: int,
    donor_pos: int,
    exon_end: int,
) -> tuple[SpliceSiteScore, BranchPointHit] | None:
    """Search nearby intronic/exonic window around a broken 3'SS for a cryptic AG acceptor."""
    low = max(donor_pos + MIN_INTRON_LENGTH, canon_acceptor - 45)
    high = min(exon_end - 12, canon_acceptor + 45)
    best: tuple[SpliceSiteScore, BranchPointHit] | None = None
    for pos in range(low, high + 1):
        if pos == canon_acceptor:
            continue
        if pos < 2 or seq[pos - 2 : pos] != "AG":
            continue
        sc = score_acceptor_3ss(seq, pos)
        if sc.score < CRYPTIC_ACCEPTOR_THRESHOLD:
            continue
        bp = scan_branch_point(seq, pos, min_dist=14, max_dist=45, intron_start=donor_pos)
        if bp is None or bp.score < BRANCH_POINT_THRESHOLD:
            continue
        if best is None or (sc.score, -abs(pos - canon_acceptor)) > (
            best[0].score,
            -abs(best[0].pos - canon_acceptor),
        ):
            best = (sc, bp)
    return best


def _scan_de_novo_cryptic_acceptor(
    mut_seq: str,
    wt_seq: str,
    donor_pos: int,
    canon_acceptor: int,
    mut_to_wt: dict[int, int],
    mut_positions_in_mut: Sequence[int],
) -> tuple[SpliceSiteScore, BranchPointHit] | None:
    """Detect a de novo cryptic AG acceptor created upstream of a canonical 3'SS (AG-scanning).

    Under the human AG-scanning mechanism (e.g., HBB IVS1-110 G>A), a mutation creating a
    strong AG acceptor between the branch point (+14 nt) and the canonical 3'SS captures
    the spliceosome before it reaches the canonical acceptor.
    """
    if not mut_positions_in_mut:
        return None
    low = donor_pos + MIN_INTRON_LENGTH
    high = canon_acceptor - 3
    candidates: list[tuple[SpliceSiteScore, BranchPointHit]] = []

    for pos in range(low, high + 1):
        if mut_seq[pos - 2 : pos] != "AG":
            continue
        # Only inspect sites touched by a mutation in their 15-mer window [-14..+1]
        if not any((pos - 14) <= mp <= pos for mp in mut_positions_in_mut):
            continue
        mut_sc = score_acceptor_3ss(mut_seq, pos)
        if mut_sc.score < DE_NOVO_CRYPTIC_SCORE_MIN:
            continue
        wt_pos = mut_to_wt.get(pos)
        if wt_pos is None:
            continue
        wt_sc = score_acceptor_3ss(wt_seq, wt_pos)
        if (mut_sc.score - wt_sc.score) < DE_NOVO_CRYPTIC_GAIN_MIN:
            continue
        bp = scan_branch_point(mut_seq, pos, min_dist=14, max_dist=45, intron_start=donor_pos)
        if bp is None or bp.score < BRANCH_POINT_THRESHOLD:
            continue
        candidates.append((mut_sc, bp))

    if not candidates:
        return None
    # AG-scanning chooses the first strong AG downstream of the branch point (5'->3')
    candidates.sort(key=lambda item: (item[0].pos, -item[0].score))
    return candidates[0]


def _scan_de_novo_cryptic_donor(
    mut_seq: str,
    wt_seq: str,
    exon_start: int,
    canon_donor: int,
    acceptor_pos: int,
    canon_donor_score: float,
    mut_to_wt: dict[int, int],
    mut_positions_in_mut: Sequence[int],
) -> SpliceSiteScore | None:
    """Detect a de novo cryptic 5' donor created by a mutation that outcompetes the canonical donor."""
    if not mut_positions_in_mut:
        return None
    low = max(exon_start + 12, canon_donor - 45)
    high = min(acceptor_pos - MIN_INTRON_LENGTH, canon_donor + 45)
    best: SpliceSiteScore | None = None
    for pos in range(low, high + 1):
        if pos == canon_donor:
            continue
        if mut_seq[pos : pos + 2] != "GT":
            continue
        if not any((pos - 3) <= mp <= (pos + 5) for mp in mut_positions_in_mut):
            continue
        mut_sc = score_donor_5ss(mut_seq, pos)
        if mut_sc.score < max(7.0, canon_donor_score + 0.5):
            continue
        wt_pos = mut_to_wt.get(pos)
        if wt_pos is None:
            continue
        wt_sc = score_donor_5ss(wt_seq, wt_pos)
        if (mut_sc.score - wt_sc.score) < 4.5:
            continue
        if best is None or mut_sc.score > best.score:
            best = mut_sc
    return best


def compile_transcript(
    gene: GeneModel,
    mutations: Sequence[Mutation | str | dict[str, Any]] | None = None,
    wt_baseline: CompileResult | None = None,
) -> CompileResult:
    """Compile a pre-mRNA gene (optionally mutated) through splicing, translation, and NMD.

    Parameters
    ----------
    gene:
        Annotated ``GeneModel`` providing WT sequence, exons, and WT CDS start.
    mutations:
        Optional sequence of ``Mutation`` objects, strings (``"112G>A"``), or dicts.
    wt_baseline:
        Optional precompiled WT ``CompileResult`` to avoid recomputing baseline scores
        during high-throughput mutational scans.
    """
    parsed_muts: list[Mutation] = [
        parse_mutation(m, ref_seq=gene.sequence) for m in (mutations or ())
    ]
    mut_seq, exons, mut_locations, mut_to_wt = apply_mutations(
        gene.sequence, gene.exons, parsed_muts
    )
    mut_positions_in_mut = [loc["mut_pos0"] for loc in mut_locations]

    num_exons = len(exons)
    num_introns = max(0, num_exons - 1)
    warnings: list[str] = []

    # Step 1: Evaluate canonical splice sites & branch points for every intron
    intron_info: list[dict[str, Any]] = []
    for i in range(num_introns):
        c_donor = exons[i].end
        c_acc = exons[i + 1].start
        wt_c_donor = gene.exons[i].end
        wt_c_acc = gene.exons[i + 1].start

        d_sc = score_donor_5ss(mut_seq, c_donor)
        a_sc = score_acceptor_3ss(mut_seq, c_acc)
        wt_d_sc = score_donor_5ss(gene.sequence, wt_c_donor)
        wt_a_sc = score_acceptor_3ss(gene.sequence, wt_c_acc)
        bp = scan_branch_point(mut_seq, c_acc, min_dist=15, max_dist=45, intron_start=c_donor)
        wt_bp = scan_branch_point(
            gene.sequence, wt_c_acc, min_dist=15, max_dist=45, intron_start=wt_c_donor
        )

        donor_intact = (
            (d_sc.dinucleotide == "GT" or (d_sc.dinucleotide == "GC" and d_sc.score >= 6.0))
            and d_sc.score >= DONOR_CANONICAL_THRESHOLD
            and (wt_d_sc.score - d_sc.score) < 5.0
        )
        acceptor_intact = (
            a_sc.is_canonical_dinucleotide
            and a_sc.score >= ACCEPTOR_CANONICAL_THRESHOLD
            and (wt_a_sc.score - a_sc.score) < 5.0
        )
        bp_intact = bp is not None and bp.score >= BRANCH_POINT_THRESHOLD
        if wt_bp is not None and bp is not None and (wt_bp.score - bp.score) >= 3.5 and bp.score < 3.0:
            bp_intact = False

        intron_info.append(
            {
                "index": i,
                "donor_pos": c_donor,
                "acceptor_pos": c_acc,
                "donor_sc": d_sc,
                "acceptor_sc": a_sc,
                "wt_donor_sc": wt_d_sc,
                "wt_acceptor_sc": wt_a_sc,
                "bp": bp,
                "donor_intact": donor_intact,
                "acceptor_intact": acceptor_intact,
                "bp_intact": bp_intact,
            }
        )

    # Step 2: Resolve exon skipping vs cryptic splicing vs intron retention
    skipped = [False] * num_exons
    intron_resolution: dict[int, dict[str, Any]] = {}

    for i, info in enumerate(intron_info):
        c_donor = info["donor_pos"]
        c_acc = info["acceptor_pos"]
        d_ok = info["donor_intact"]
        a_ok = info["acceptor_intact"]
        bp_ok = info["bp_intact"]

        if d_ok and a_ok and bp_ok:
            # Check for de novo cryptic 3' acceptor (AG-scanning) or de novo donor
            de_novo_acc = _scan_de_novo_cryptic_acceptor(
                mut_seq, gene.sequence, c_donor, c_acc, mut_to_wt, mut_positions_in_mut
            )
            if de_novo_acc is not None:
                c_sc, c_bp = de_novo_acc
                delta = c_acc - c_sc.pos  # positive => intronic bases included into exon
                intron_resolution[i] = {
                    "kind": "cryptic_acceptor",
                    "donor_pos": c_donor,
                    "acceptor_pos": c_sc.pos,
                    "donor_score": info["donor_sc"].score,
                    "acceptor_score": c_sc.score,
                    "bp": c_bp,
                    "delta_bases": delta,
                    "note": (
                        f"De novo cryptic 3' acceptor activated {delta} nt upstream of "
                        f"canonical {exons[i + 1].name} start (PWM {c_sc.score:.2f} bits)."
                    ),
                }
                continue

            de_novo_don = _scan_de_novo_cryptic_donor(
                mut_seq,
                gene.sequence,
                exons[i].start,
                c_donor,
                c_acc,
                info["donor_sc"].score,
                mut_to_wt,
                mut_positions_in_mut,
            )
            if de_novo_don is not None:
                delta = de_novo_don.pos - c_donor
                intron_resolution[i] = {
                    "kind": "cryptic_donor",
                    "donor_pos": de_novo_don.pos,
                    "acceptor_pos": c_acc,
                    "donor_score": de_novo_don.score,
                    "acceptor_score": info["acceptor_sc"].score,
                    "bp": info["bp"],
                    "delta_bases": delta,
                    "note": (
                        f"De novo cryptic 5' donor activated ({delta:+d} nt relative to "
                        f"canonical {exons[i].name} end; PWM {de_novo_don.score:.2f} bits)."
                    ),
                }
                continue

            intron_resolution[i] = {
                "kind": "canonical",
                "donor_pos": c_donor,
                "acceptor_pos": c_acc,
                "donor_score": info["donor_sc"].score,
                "acceptor_score": info["acceptor_sc"].score,
                "bp": info["bp"],
                "delta_bases": 0,
                "note": "Canonical GT-AG splicing intact.",
            }
            continue

        # Branch-point loss with intact dinucleotides -> Intron Retention
        if d_ok and a_ok and not bp_ok:
            intron_resolution[i] = {
                "kind": "intron_retention",
                "donor_pos": c_donor,
                "acceptor_pos": c_acc,
                "donor_score": info["donor_sc"].score,
                "acceptor_score": info["acceptor_sc"].score,
                "bp": info["bp"],
                "delta_bases": c_acc - c_donor,
                "note": (
                    f"Branch point disrupted in IVS{i + 1}; lariat formation impaired -> "
                    f"Intron Retention (+{c_acc - c_donor} nt)."
                ),
            }
            continue

        # Canonical donor disrupted
        if not d_ok:
            cryptic_don = _find_cryptic_donor(mut_seq, c_donor, exons[i].start, c_acc)
            if cryptic_don is not None and a_ok and bp_ok:
                delta = cryptic_don.pos - c_donor
                intron_resolution[i] = {
                    "kind": "cryptic_donor",
                    "donor_pos": cryptic_don.pos,
                    "acceptor_pos": c_acc,
                    "donor_score": cryptic_don.score,
                    "acceptor_score": info["acceptor_sc"].score,
                    "bp": info["bp"],
                    "delta_bases": delta,
                    "note": (
                        f"Canonical 5' donor lost (PWM {info['donor_sc'].score:.2f} bits); "
                        f"cryptic GT donor activated at {delta:+d} nt (PWM {cryptic_don.score:.2f} bits)."
                    ),
                }
            elif 0 < i < num_exons - 1:
                # Internal exon definition collapses -> Exon Skipping!
                skipped[i] = True
                intron_resolution[i] = {
                    "kind": "exon_skip",
                    "skipped_exon": i,
                }
            else:
                # First exon with no strong cryptic donor -> Intron Retention
                intron_resolution[i] = {
                    "kind": "intron_retention",
                    "donor_pos": c_donor,
                    "acceptor_pos": c_acc,
                    "donor_score": info["donor_sc"].score,
                    "acceptor_score": info["acceptor_sc"].score,
                    "bp": info["bp"],
                    "delta_bases": c_acc - c_donor,
                    "note": (
                        f"Canonical 5' donor of first exon lost with no viable cryptic donor -> "
                        f"Intron {i + 1} Retention (+{c_acc - c_donor} nt)."
                    ),
                }
            continue

        # Canonical acceptor disrupted
        if not a_ok:
            cryptic_acc = _find_cryptic_acceptor(mut_seq, c_acc, c_donor, exons[i + 1].end)
            if cryptic_acc is not None and d_ok:
                c_sc, c_bp = cryptic_acc
                delta = c_acc - c_sc.pos
                intron_resolution[i] = {
                    "kind": "cryptic_acceptor",
                    "donor_pos": c_donor,
                    "acceptor_pos": c_sc.pos,
                    "donor_score": info["donor_sc"].score,
                    "acceptor_score": c_sc.score,
                    "bp": c_bp,
                    "delta_bases": delta,
                    "note": (
                        f"Canonical 3' acceptor lost (PWM {info['acceptor_sc'].score:.2f} bits); "
                        f"cryptic AG acceptor activated ({delta:+d} nt, PWM {c_sc.score:.2f} bits)."
                    ),
                }
            elif 0 < (i + 1) < num_exons - 1:
                # Downstream internal exon definition collapses -> Exon Skipping!
                skipped[i + 1] = True
                intron_resolution[i] = {
                    "kind": "exon_skip",
                    "skipped_exon": i + 1,
                }
            else:
                intron_resolution[i] = {
                    "kind": "intron_retention",
                    "donor_pos": c_donor,
                    "acceptor_pos": c_acc,
                    "donor_score": info["donor_sc"].score,
                    "acceptor_score": info["acceptor_sc"].score,
                    "bp": info["bp"],
                    "delta_bases": c_acc - c_donor,
                    "note": (
                        f"Canonical 3' acceptor of terminal exon lost with no cryptic rescue -> "
                        f"Intron {i + 1} Retention (+{c_acc - c_donor} nt)."
                    ),
                }

    # Step 3: Stitch non-skipped exons into final SpliceEvents and mature mRNA segments
    kept_indices = [idx for idx in range(num_exons) if not skipped[idx]]
    skipped_exon_labels = [exons[idx].index for idx in range(num_exons) if skipped[idx]]

    splice_events: list[SpliceEvent] = []
    retained_introns: list[int] = []
    # Track exact pre-mRNA intervals kept in mature mRNA
    # Start with each kept exon's base [start, end), then adjust ends for cryptic splicing or retention
    kept_spans: list[list[Any]] = [
        [exons[k].start, exons[k].end, exons[k].index, exons[k].name, "exon"]
        for k in kept_indices
    ]

    for pos_in_kept in range(len(kept_indices) - 1):
        left_ex = kept_indices[pos_in_kept]
        right_ex = kept_indices[pos_in_kept + 1]

        if right_ex == left_ex + 1:
            # Consecutive exons (no exon skipped between them)
            i = left_ex
            res = intron_resolution[i]
            info = intron_info[i]
            kind = res["kind"]

            if kind == "intron_retention":
                retained_introns.append(i + 1)
                splice_events.append(
                    SpliceEvent(
                        intron_index=i + 1,
                        kind="intron_retention",
                        donor_pos=info["donor_pos"],
                        acceptor_pos=info["acceptor_pos"],
                        canonical_donor_pos=info["donor_pos"],
                        canonical_acceptor_pos=info["acceptor_pos"],
                        donor_score=info["donor_sc"].score,
                        acceptor_score=info["acceptor_sc"].score,
                        wt_donor_score=info["wt_donor_sc"].score,
                        wt_acceptor_score=info["wt_acceptor_sc"].score,
                        donor_intact=info["donor_intact"],
                        acceptor_intact=info["acceptor_intact"],
                        branch_point=info["bp"],
                        retained_length=info["acceptor_pos"] - info["donor_pos"],
                        delta_bases=info["acceptor_pos"] - info["donor_pos"],
                        note=res["note"],
                    )
                )
            else:
                d_pos = res["donor_pos"]
                a_pos = res["acceptor_pos"]
                kept_spans[pos_in_kept][1] = d_pos
                kept_spans[pos_in_kept + 1][0] = a_pos
                splice_events.append(
                    SpliceEvent(
                        intron_index=i + 1,
                        kind=kind,
                        donor_pos=d_pos,
                        acceptor_pos=a_pos,
                        canonical_donor_pos=info["donor_pos"],
                        canonical_acceptor_pos=info["acceptor_pos"],
                        donor_score=res["donor_score"],
                        acceptor_score=res["acceptor_score"],
                        wt_donor_score=info["wt_donor_sc"].score,
                        wt_acceptor_score=info["wt_acceptor_sc"].score,
                        donor_intact=info["donor_intact"],
                        acceptor_intact=info["acceptor_intact"],
                        branch_point=res["bp"],
                        delta_bases=res["delta_bases"],
                        note=res["note"],
                    )
                )
        else:
            # One or more internal exons skipped between left_ex and right_ex!
            skipped_between = tuple(exons[k].index for k in range(left_ex + 1, right_ex))
            donor_info = intron_info[left_ex]
            acc_info = intron_info[right_ex - 1]
            skipped_len = sum(exons[k].length for k in range(left_ex + 1, right_ex))
            d_pos = donor_info["donor_pos"]
            a_pos = acc_info["acceptor_pos"]
            kept_spans[pos_in_kept][1] = d_pos
            kept_spans[pos_in_kept + 1][0] = a_pos

            # Also check if donor of left_ex or acceptor of right_ex-1 was itself broken
            # For exon skip, report the flanking intact splice sites used for the skip arc
            # and note which canonical site collapsed.
            broken_sites: list[str] = []
            for idx_between in range(left_ex, right_ex):
                inf = intron_info[idx_between]
                if not inf["donor_intact"]:
                    broken_sites.append(f"IVS{idx_between + 1} 5'SS")
                if not inf["acceptor_intact"]:
                    broken_sites.append(f"IVS{idx_between + 1} 3'SS")
            frame_note = (
                "in-frame" if skipped_len % 3 == 0 else f"out-of-frame (mod3={skipped_len % 3})"
            )
            splice_events.append(
                SpliceEvent(
                    intron_index=left_ex + 1,
                    kind="exon_skip",
                    donor_pos=d_pos,
                    acceptor_pos=a_pos,
                    canonical_donor_pos=donor_info["donor_pos"],
                    canonical_acceptor_pos=acc_info["acceptor_pos"],
                    donor_score=donor_info["donor_sc"].score,
                    acceptor_score=acc_info["acceptor_sc"].score,
                    wt_donor_score=donor_info["wt_donor_sc"].score,
                    wt_acceptor_score=acc_info["wt_acceptor_sc"].score,
                    donor_intact=all(intron_info[k]["donor_intact"] for k in range(left_ex, right_ex)),
                    acceptor_intact=all(
                        intron_info[k]["acceptor_intact"] for k in range(left_ex, right_ex)
                    ),
                    branch_point=acc_info["bp"],
                    skipped_exons=skipped_between,
                    delta_bases=-skipped_len,
                    note=(
                        f"Exon {', '.join(map(str, skipped_between))} skipped "
                        f"(-{skipped_len} nt, {frame_note}) due to disruption of "
                        f"{', '.join(broken_sites) or 'exon definition'}."
                    ),
                )
            )

    # Assemble mature mRNA, junction coordinates (EJC sites), and mRNA->pre-mRNA map
    mrna_chunks: list[str] = []
    mrna_to_prem: list[int] = []
    junction_positions: list[int] = []
    spliced_segments: list[dict[str, Any]] = []
    retained_set = set(retained_introns)

    mrna_cursor = 0
    for idx_in_kept, span in enumerate(kept_spans):
        seg_start, seg_end, ex_index, ex_name, seg_kind = span
        seg_seq = mut_seq[seg_start:seg_end]
        mrna_chunks.append(seg_seq)
        mrna_to_prem.extend(range(seg_start, seg_end))
        spliced_segments.append(
            {
                "kind": seg_kind,
                "exon_index": ex_index,
                "name": ex_name,
                "prem_start": seg_start,
                "prem_end": seg_end,
                "mrna_start": mrna_cursor,
                "mrna_end": mrna_cursor + len(seg_seq),
                "length": len(seg_seq),
            }
        )
        mrna_cursor += len(seg_seq)

        if idx_in_kept < len(kept_spans) - 1:
            left_ex_0 = kept_indices[idx_in_kept]
            right_ex_0 = kept_indices[idx_in_kept + 1]
            # Check if this intron was retained
            if right_ex_0 == left_ex_0 + 1 and (left_ex_0 + 1) in retained_set:
                ret_start = seg_end
                ret_end = kept_spans[idx_in_kept + 1][0]
                ret_seq = mut_seq[ret_start:ret_end]
                mrna_chunks.append(ret_seq)
                mrna_to_prem.extend(range(ret_start, ret_end))
                spliced_segments.append(
                    {
                        "kind": "retained_intron",
                        "intron_index": left_ex_0 + 1,
                        "name": f"IVS{left_ex_0 + 1} (retained)",
                        "prem_start": ret_start,
                        "prem_end": ret_end,
                        "mrna_start": mrna_cursor,
                        "mrna_end": mrna_cursor + len(ret_seq),
                        "length": len(ret_seq),
                    }
                )
                mrna_cursor += len(ret_seq)
            else:
                # True exon-exon splice junction => EJC deposited ~20-24 nt upstream
                junction_positions.append(mrna_cursor)

    mature_mrna = "".join(mrna_chunks)

    # Step 4: Locate Kozak / ATG start codon and translate ORF
    orf_start_mrna: int | None = None
    # First check expected CDS start mapped from WT Exon 1
    expected_wt_atg_prem = gene.exons[0].start + gene.cds_start_mrna
    # Find corresponding index in mutated mature mRNA (within first exon segment)
    mapped_atg_candidate: int | None = None
    if not parsed_muts:
        mapped_atg_candidate = gene.cds_start_mrna
    else:
        for mrna_i, prem_i in enumerate(mrna_to_prem):
            if mut_to_wt.get(prem_i) == expected_wt_atg_prem:
                mapped_atg_candidate = mrna_i
                break

    if (
        mapped_atg_candidate is not None
        and mapped_atg_candidate + 3 <= len(mature_mrna)
        and mature_mrna[mapped_atg_candidate : mapped_atg_candidate + 3] == "ATG"
    ):
        orf_start_mrna = mapped_atg_candidate
    else:
        # Start codon disrupted or moved: scan for best Kozak ATG in first half of mRNA
        if mapped_atg_candidate is not None:
            warnings.append("Canonical ATG start codon disrupted; scanning for downstream Kozak ATG.")
        best_atg: tuple[float, int] | None = None
        for idx in range(0, max(0, len(mature_mrna) - 2)):
            if mature_mrna[idx : idx + 3] == "ATG":
                k_score = _score_kozak(mature_mrna, idx)
                # Prefer earliest strong Kozak ATG (5' cap-scanning ribosome)
                rank = k_score - (idx * 0.015)
                if best_atg is None or rank > best_atg[0]:
                    best_atg = (rank, idx)
        if best_atg is not None:
            orf_start_mrna = best_atg[1]

    orf_start_prem = (
        mrna_to_prem[orf_start_mrna]
        if orf_start_mrna is not None and orf_start_mrna < len(mrna_to_prem)
        else None
    )

    if orf_start_mrna is None:
        protein = ""
        stop_mrna = None
        stop_codon = None
        stop_prem = None
    else:
        protein, stop_mrna, stop_codon = translate_cds(mature_mrna, orf_start_mrna)
        stop_prem = (
            mrna_to_prem[stop_mrna]
            if stop_mrna is not None and stop_mrna < len(mrna_to_prem)
            else None
        )

    # Step 5: Evaluate 50-55 nt EJC Nonsense-Mediated Decay (NMD) Rule
    last_ejc_mrna = junction_positions[-1] if junction_positions else None
    last_ejc_prem = (
        mrna_to_prem[last_ejc_mrna]
        if last_ejc_mrna is not None and last_ejc_mrna < len(mrna_to_prem)
        else None
    )
    b50_mrna = max(0, last_ejc_mrna - NMD_THRESHOLD_LOWER) if last_ejc_mrna is not None else None
    b55_mrna = max(0, last_ejc_mrna - NMD_THRESHOLD_STRICT) if last_ejc_mrna is not None else None
    b50_prem = (
        mrna_to_prem[b50_mrna]
        if b50_mrna is not None and b50_mrna < len(mrna_to_prem)
        else None
    )
    b55_prem = (
        mrna_to_prem[b55_mrna]
        if b55_mrna is not None and b55_mrna < len(mrna_to_prem)
        else None
    )

    # Determine whether the stop codon is premature compared to WT
    if wt_baseline is None and parsed_muts:
        wt_protein_len = None
        # Lightweight check: normal termination occurs in the final exon (downstream of last EJC)
        # or matches the WT stop position in the terminal exon.
    elif wt_baseline is not None:
        wt_protein_len = len(wt_baseline.protein)
    else:
        wt_protein_len = len(protein)

    # Compute exact WT stop position in terminal exon for PTC detection when wt_baseline absent
    if wt_baseline is not None:
        wt_stop_len = len(wt_baseline.protein)
        wt_stop_in_final_exon = (
            wt_baseline.nmd.distance_to_last_ejc is not None
            and wt_baseline.nmd.distance_to_last_ejc <= 0
        )
    else:
        # Compute WT protein length quickly if mutations present and no baseline passed
        if parsed_muts:
            wt_mrna = "".join(gene.sequence[e.start : e.end] for e in gene.exons)
            wt_prot_tmp, _, _ = translate_cds(wt_mrna, gene.cds_start_mrna)
            wt_stop_len = len(wt_prot_tmp)
        else:
            wt_stop_len = len(protein)
        wt_stop_in_final_exon = True

    if orf_start_mrna is None:
        nmd = NMDVerdict(
            status="NO_ORF",
            triggers_nmd=False,
            is_ptc=False,
            stop_codon=None,
            stop_codon_mrna=None,
            stop_codon_prem=None,
            last_ejc_mrna=last_ejc_mrna,
            last_ejc_prem=last_ejc_prem,
            distance_to_last_ejc=None,
            nmd_boundary_50_mrna=b50_mrna,
            nmd_boundary_55_mrna=b55_mrna,
            nmd_boundary_50_prem=b50_prem,
            nmd_boundary_55_prem=b55_prem,
            explanation="No valid ATG open reading frame detected.",
        )
    elif stop_mrna is None:
        nmd = NMDVerdict(
            status="NONSTOP_DECAY",
            triggers_nmd=False,
            is_ptc=False,
            stop_codon=None,
            stop_codon_mrna=None,
            stop_codon_prem=None,
            last_ejc_mrna=last_ejc_mrna,
            last_ejc_prem=last_ejc_prem,
            distance_to_last_ejc=None,
            nmd_boundary_50_mrna=b50_mrna,
            nmd_boundary_55_mrna=b55_mrna,
            nmd_boundary_50_prem=b50_prem,
            nmd_boundary_55_prem=b55_prem,
            explanation="Stop codon lost; translation reads through 3'UTR (Nonstop Decay risk).",
        )
    else:
        dist = (last_ejc_mrna - stop_mrna) if last_ejc_mrna is not None else None
        is_ptc = bool(
            parsed_muts
            and (
                len(protein) < wt_stop_len
                or (dist is not None and dist > 0 and wt_stop_in_final_exon)
            )
            and not (
                # Pure in-frame exon skip without premature termination uses canonical terminal stop!
                all(ev.kind in ("canonical", "exon_skip") for ev in splice_events)
                and dist is not None
                and dist <= 0
                and len(protein) < wt_stop_len
                and sum(ev.delta_bases for ev in splice_events) % 3 == 0
                and all(loc["delta"] % 3 == 0 for loc in mut_locations)
                and (
                    # Confirm stop codon is at the normal terminal stop position
                    stop_prem is not None
                    and mut_to_wt.get(stop_prem) is not None
                )
                and (
                    # Check WT stop coincides with mutant stop in pre-mRNA coordinates
                    True
                )
            )
        )
        # More direct, exact PTC test: does the stop codon sit upstream of WT's terminal stop?
        wt_mrna_tmp = "".join(gene.sequence[e.start : e.end] for e in gene.exons)
        _, wt_stop_m, _ = translate_cds(wt_mrna_tmp, gene.cds_start_mrna)
        wt_mrna_to_prem: list[int] = []
        for ex in gene.exons:
            wt_mrna_to_prem.extend(range(ex.start, ex.end))
        wt_stop_prem_pos = wt_mrna_to_prem[wt_stop_m] if wt_stop_m is not None else None
        mut_stop_mapped_wt = mut_to_wt.get(stop_prem) if stop_prem is not None else None
        is_ptc = bool(
            wt_stop_prem_pos is not None
            and mut_stop_mapped_wt is not None
            and mut_stop_mapped_wt < wt_stop_prem_pos
        )

        if dist is None:
            if is_ptc:
                status = "NMD_ESCAPE"
                triggers = False
                expl = (
                    "Single-exon / intron-retained transcript lacks downstream EJC; "
                    "PTC escapes EJC-dependent NMD."
                )
            else:
                status = "NORMAL"
                triggers = False
                expl = "Normal termination on unspliced transcript."
        elif dist > NMD_THRESHOLD_STRICT:
            status = "NMD_TRIGGERED"
            triggers = True
            expl = (
                f"PTC ({stop_codon}) lies {dist} nt upstream of the final exon-exon junction "
                f"(> 55 nt EJC rule). Ribosome halts before displacing the terminal EJC -> "
                f"UPF1/SMG recruitment and mRNA degradation."
            )
        elif NMD_THRESHOLD_LOWER <= dist <= NMD_THRESHOLD_STRICT:
            status = "NMD_BORDERLINE"
            triggers = True
            expl = (
                f"PTC ({stop_codon}) lies {dist} nt upstream of the final exon-exon junction "
                f"(within the 50-55 nt EJC transition zone) -> partial/borderline NMD."
            )
        else:
            if is_ptc:
                status = "NMD_ESCAPE"
                triggers = False
                loc_desc = (
                    f"{dist} nt upstream of the final EJC (< 50 nt immunity zone)"
                    if dist > 0
                    else f"in the final exon ({abs(dist)} nt downstream of the last EJC)"
                )
                expl = (
                    f"PTC ({stop_codon}) lies {loc_desc}. Translating ribosome clears the "
                    f"terminal EJC -> escapes NMD and produces a truncated protein."
                )
            else:
                status = "NORMAL"
                triggers = False
                expl = (
                    f"Canonical termination ({stop_codon}) in the final exon "
                    f"({abs(dist)} nt downstream of the last EJC). Transcript is stable."
                )

        nmd = NMDVerdict(
            status=status,
            triggers_nmd=triggers,
            is_ptc=is_ptc,
            stop_codon=stop_codon,
            stop_codon_mrna=stop_mrna,
            stop_codon_prem=stop_prem,
            last_ejc_mrna=last_ejc_mrna,
            last_ejc_prem=last_ejc_prem,
            distance_to_last_ejc=dist,
            nmd_boundary_50_mrna=b50_mrna,
            nmd_boundary_55_mrna=b55_mrna,
            nmd_boundary_50_prem=b50_prem,
            nmd_boundary_55_prem=b55_prem,
            explanation=expl,
        )

    return CompileResult(
        gene_id=gene.id,
        prem_sequence=mut_seq,
        exons=exons,
        mutations=tuple(parsed_muts),
        mutation_locations=mut_locations,
        splice_events=splice_events,
        spliced_segments=spliced_segments,
        included_exons=[exons[k].index for k in kept_indices],
        skipped_exons=skipped_exon_labels,
        retained_introns=retained_introns,
        mature_mrna=mature_mrna,
        junction_positions_mrna=junction_positions,
        mrna_to_prem=mrna_to_prem,
        orf_start_mrna=orf_start_mrna,
        orf_start_prem=orf_start_prem,
        stop_codon_mrna=stop_mrna,
        stop_codon_prem=stop_prem,
        protein=protein,
        nmd=nmd,
        warnings=warnings,
    )
