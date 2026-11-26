"""Proteome & Transcript Git-Diff Engine and Splice-Critical SNP Scanner."""

from __future__ import annotations

import difflib
from dataclasses import dataclass
from typing import Any

from .models import GeneModel
from .splicing import (
    CompileResult,
    Mutation,
    compile_transcript,
    score_acceptor_3ss,
    score_donor_5ss,
)

AA3: dict[str, str] = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "E": "Glu", "Q": "Gln", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
    "*": "Ter", "X": "Xaa",
}


@dataclass(frozen=True)
class DiffToken:
    """Structured segment for syntax-highlighted protein/mRNA Git-Diff rendering."""

    op: str  # "equal" | "replace" | "delete" | "insert"
    wt_start: int  # 1-based inclusive
    wt_end: int
    mut_start: int
    mut_end: int
    wt_seq: str
    mut_seq: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "op": self.op,
            "wt_start": self.wt_start,
            "wt_end": self.wt_end,
            "mut_start": self.mut_start,
            "mut_end": self.mut_end,
            "wt_seq": self.wt_seq,
            "mut_seq": self.mut_seq,
        }


@dataclass
class TranscriptDiff:
    """Comprehensive WT vs. Mutant transcript and proteome comparison."""

    gene_id: str
    consequence: str
    severity: str  # "NONE" | "LOW" | "MODERATE" | "HIGH" | "CRITICAL"
    impact_score: float  # 0.0 .. 1.0
    protein_hgvs: str
    summary: str
    wt_protein_length: int
    mut_protein_length: int
    delta_aa: int
    first_aa_change_pos: int | None  # 1-based
    is_frameshift: bool
    exon_usage_changes: list[str]
    protein_tokens: list[DiffToken]
    protein_unified_diff: str
    mrna_unified_diff: str
    nmd_status: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "consequence": self.consequence,
            "severity": self.severity,
            "impact_score": round(self.impact_score, 3),
            "protein_hgvs": self.protein_hgvs,
            "summary": self.summary,
            "wt_protein_length": self.wt_protein_length,
            "mut_protein_length": self.mut_protein_length,
            "delta_aa": self.delta_aa,
            "first_aa_change_pos": self.first_aa_change_pos,
            "is_frameshift": self.is_frameshift,
            "exon_usage_changes": self.exon_usage_changes,
            "protein_tokens": [t.to_dict() for t in self.protein_tokens],
            "protein_unified_diff": self.protein_unified_diff,
            "mrna_unified_diff": self.mrna_unified_diff,
            "nmd_status": self.nmd_status,
        }


def _wrap_chunks(seq: str, width: int = 60) -> list[str]:
    if not seq:
        return []
    return [seq[i : i + width] for i in range(0, len(seq), width)]


def _build_unified_diff(wt_seq: str, mut_seq: str, label: str, width: int = 60) -> str:
    wt_lines = _wrap_chunks(wt_seq, width)
    mut_lines = _wrap_chunks(mut_seq, width)
    diff_lines = list(
        difflib.unified_diff(
            wt_lines,
            mut_lines,
            fromfile=f"a/{label}_WT",
            tofile=f"b/{label}_MUT",
            lineterm="",
            n=2,
        )
    )
    if not diff_lines:
        return f"--- a/{label}_WT\n+++ b/{label}_MUT\n@@ no differences @@"
    return "\n".join(diff_lines)


def _compute_diff_tokens(wt_seq: str, mut_seq: str) -> list[DiffToken]:
    sm = difflib.SequenceMatcher(a=wt_seq, b=mut_seq, autojunk=False)
    tokens: list[DiffToken] = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        tokens.append(
            DiffToken(
                op=tag,
                wt_start=i1 + 1,
                wt_end=i2,
                mut_start=j1 + 1,
                mut_end=j2,
                wt_seq=wt_seq[i1:i2],
                mut_seq=mut_seq[j1:j2],
            )
        )
    return tokens


def _first_divergence(wt: str, mut: str) -> int | None:
    limit = min(len(wt), len(mut))
    for idx in range(limit):
        if wt[idx] != mut[idx]:
            return idx + 1
    if len(wt) != len(mut):
        return limit + 1
    return None


def _aa3(ch: str) -> str:
    return AA3.get(ch, ch)


def diff_compilations(wt: CompileResult, mut: CompileResult) -> TranscriptDiff:
    """Generate a Proteome & Transcript Git-Diff and molecular consequence report."""
    wt_p = wt.protein
    mut_p = mut.protein
    first_pos = _first_divergence(wt_p, mut_p)
    delta_aa = len(mut_p) - len(wt_p)
    tokens = _compute_diff_tokens(wt_p, mut_p)

    # Summarize exon / splicing changes
    exon_changes: list[str] = []
    for ev in mut.splice_events:
        if ev.kind == "exon_skip":
            exon_changes.append(
                f"Exon {', '.join(map(str, ev.skipped_exons))} skipped ({ev.delta_bases:+d} nt)"
            )
        elif ev.kind == "cryptic_donor":
            exon_changes.append(f"IVS{ev.intron_index} cryptic 5' donor ({ev.delta_bases:+d} nt)")
        elif ev.kind == "cryptic_acceptor":
            exon_changes.append(f"IVS{ev.intron_index} cryptic 3' acceptor ({ev.delta_bases:+d} nt)")
        elif ev.kind == "intron_retention":
            exon_changes.append(f"IVS{ev.intron_index} retained (+{ev.retained_length} nt)")

    # Determine whether a reading-frame shift occurred
    net_mrna_delta = len(mut.mature_mrna) - len(wt.mature_mrna)
    has_non_mod3_splice = any(ev.delta_bases % 3 != 0 for ev in mut.splice_events)
    has_non_mod3_indel = any(
        loc["delta"] % 3 != 0 and not loc["region"].startswith("IVS")
        for loc in mut.mutation_locations
    )
    # Check if mutant tail diverges continuously from first_pos until stop
    divergent_run = 0
    if first_pos is not None:
        wt_tail = wt_p[first_pos - 1 :]
        mut_tail = mut_p[first_pos - 1 :]
        for a, b in zip(wt_tail, mut_tail):
            if a != b:
                divergent_run += 1
            else:
                break
    is_frameshift = bool(
        (has_non_mod3_splice or has_non_mod3_indel or (net_mrna_delta % 3 != 0 and first_pos is not None))
        and (wt_p != mut_p)
    )

    # Determine HGVS-like protein notation
    if not mut.mutations:
        protein_hgvs = "p.(=)"
    elif mut.orf_start_mrna is None:
        protein_hgvs = "p.Met1?"
    elif wt_p == mut_p:
        protein_hgvs = "p.(=)"
    elif first_pos is not None:
        idx0 = first_pos - 1
        wt_res = wt_p[idx0] if idx0 < len(wt_p) else "*"
        if is_frameshift:
            mut_res = mut_p[idx0] if idx0 < len(mut_p) else "*"
            rem_to_stop = len(mut_p) - idx0 + 1 if mut.stop_codon_mrna is not None else "?"
            protein_hgvs = f"p.{_aa3(wt_res)}{first_pos}{_aa3(mut_res)}fs*{rem_to_stop}"
        elif len(mut_p) < len(wt_p) and mut_p == wt_p[: len(mut_p)]:
            protein_hgvs = f"p.{_aa3(wt_res)}{first_pos}*"
        elif len(mut_p) == len(wt_p):
            changed = [i + 1 for i in range(len(wt_p)) if wt_p[i] != mut_p[i]]
            if len(changed) == 1:
                c = changed[0]
                protein_hgvs = f"p.{_aa3(wt_p[c - 1])}{c}{_aa3(mut_p[c - 1])}"
            else:
                protein_hgvs = (
                    f"p.{_aa3(wt_p[changed[0] - 1])}{changed[0]}_"
                    f"{_aa3(wt_p[changed[-1] - 1])}{changed[-1]}delins"
                )
        else:
            # In-frame deletion or insertion (e.g., Becker in-frame exon skip!)
            non_eq = [t for t in tokens if t.op != "equal"]
            if len(non_eq) == 1 and non_eq[0].op == "delete":
                t = non_eq[0]
                protein_hgvs = (
                    f"p.{_aa3(t.wt_seq[0])}{t.wt_start}_{_aa3(t.wt_seq[-1])}{t.wt_end}del"
                )
            elif len(non_eq) == 1 and non_eq[0].op == "insert":
                t = non_eq[0]
                protein_hgvs = f"p.{t.wt_start - 1}_{t.wt_start}ins{len(t.mut_seq)}aa"
            else:
                protein_hgvs = f"p.{_aa3(wt_res)}{first_pos}delins({delta_aa:+d}aa)"
    else:
        protein_hgvs = "p.(=)"

    # Molecular consequence & clinical severity classification
    nmd_triggers = mut.nmd.triggers_nmd
    nmd_status = mut.nmd.status
    splice_kinds = {ev.kind for ev in mut.splice_events if ev.kind != "canonical"}
    donor_lost = any(not ev.donor_intact for ev in mut.splice_events)
    acceptor_lost = any(not ev.acceptor_intact for ev in mut.splice_events)

    if not mut.mutations:
        consequence = "Wild-Type"
        severity = "NONE"
        impact_score = 0.0
        summary = f"Intact wild-type {wt.gene_id} transcript ({len(wt_p)} aa)."
    elif mut.orf_start_mrna is None:
        consequence = "Start-Loss"
        severity = "CRITICAL"
        impact_score = 0.98
        summary = "Canonical start codon destroyed; no viable ORF translated."
    elif mut.nmd.status == "NONSTOP_DECAY":
        consequence = "Stop-Loss"
        severity = "HIGH"
        impact_score = 0.85
        summary = "Termination codon disrupted; readthrough into 3'UTR (Nonstop Decay)."
    elif "intron_retention" in splice_kinds:
        consequence = "Intron-Retention-NMD" if nmd_triggers else "Intron-Retention"
        severity = "CRITICAL" if nmd_triggers else "HIGH"
        impact_score = 0.96 if nmd_triggers else 0.84
        summary = f"Intron retention ({', '.join(exon_changes)}); {mut.nmd.explanation}"
    elif "exon_skip" in splice_kinds:
        if nmd_triggers:
            consequence = "Exon-Skip-NMD"
            severity = "CRITICAL"
            impact_score = 0.97
            summary = (
                f"Out-of-frame exon skipping ({', '.join(exon_changes)}) introduces a PTC "
                f"{mut.nmd.distance_to_last_ejc} nt upstream of the final EJC -> NMD."
            )
        elif mut.nmd.is_ptc:
            consequence = "Exon-Skip-Escape"
            severity = "HIGH"
            impact_score = 0.82
            summary = (
                f"Exon skipping ({', '.join(exon_changes)}) creates a truncated protein "
                f"that escapes NMD ({protein_hgvs})."
            )
        else:
            consequence = "Exon-Skip"
            severity = "MODERATE"
            impact_score = 0.62
            summary = (
                f"In-frame exon skipping ({', '.join(exon_changes)}) preserves downstream "
                f"reading frame ({protein_hgvs}, Δ{delta_aa} aa, NMD-negative)."
            )
    elif "cryptic_acceptor" in splice_kinds:
        if acceptor_lost:
            consequence = "Splice-Acceptor-Loss" if not nmd_triggers else "Splice-Acceptor-Loss-NMD"
        else:
            consequence = "Cryptic-Acceptor" if not nmd_triggers else "Cryptic-Acceptor-NMD"
        severity = "CRITICAL" if nmd_triggers else "HIGH"
        impact_score = 0.96 if nmd_triggers else 0.80
        summary = f"Cryptic 3' acceptor splicing ({', '.join(exon_changes)}); {mut.nmd.explanation}"
    elif "cryptic_donor" in splice_kinds:
        consequence = "Splice-Donor-Loss-NMD" if (donor_lost and nmd_triggers) else (
            "Splice-Donor-Loss" if donor_lost else "Cryptic-Donor"
        )
        severity = "CRITICAL" if nmd_triggers else "HIGH"
        impact_score = 0.96 if nmd_triggers else 0.82
        summary = f"Cryptic 5' donor splicing ({', '.join(exon_changes)}); {mut.nmd.explanation}"
    elif wt_p == mut_p:
        regions = [loc["region"] for loc in mut.mutation_locations]
        if all(r.startswith("IVS") for r in regions):
            consequence = "Intronic-Benign"
            severity = "NONE"
            impact_score = 0.05
            summary = "Intronic variant with no predicted impact on splicing or translation."
        else:
            consequence = "Synonymous"
            severity = "LOW"
            impact_score = 0.08
            summary = "Exonic variant preserving exact amino acid sequence and canonical splicing."
    elif is_frameshift:
        consequence = "Frameshift-NMD" if nmd_triggers else "Frameshift-Escape"
        severity = "CRITICAL" if nmd_triggers else "HIGH"
        impact_score = 0.95 if nmd_triggers else 0.83
        summary = f"Frameshift ({protein_hgvs}); {mut.nmd.explanation}"
    elif mut.nmd.is_ptc:
        consequence = "Nonsense-NMD" if nmd_triggers else "Nonsense-Escape"
        severity = "CRITICAL" if nmd_triggers else "HIGH"
        impact_score = 0.95 if nmd_triggers else 0.80
        summary = f"Premature termination ({protein_hgvs}); {mut.nmd.explanation}"
    elif delta_aa != 0:
        consequence = "In-Frame-Indel"
        severity = "MODERATE"
        impact_score = 0.55
        summary = f"In-frame insertion/deletion ({protein_hgvs}, Δ{delta_aa:+d} aa)."
    else:
        consequence = "Missense"
        severity = "MODERATE"
        impact_score = 0.45
        summary = f"Missense amino acid substitution ({protein_hgvs}) with intact splicing."

    prot_diff_str = _build_unified_diff(wt_p, mut_p, f"{wt.gene_id}_protein", width=60)
    mrna_diff_str = _build_unified_diff(wt.mature_mrna, mut.mature_mrna, f"{wt.gene_id}_mRNA", width=72)

    return TranscriptDiff(
        gene_id=wt.gene_id,
        consequence=consequence,
        severity=severity,
        impact_score=impact_score,
        protein_hgvs=protein_hgvs,
        summary=summary,
        wt_protein_length=len(wt_p),
        mut_protein_length=len(mut_p),
        delta_aa=delta_aa,
        first_aa_change_pos=first_pos,
        is_frameshift=is_frameshift,
        exon_usage_changes=exon_changes,
        protein_tokens=tokens,
        protein_unified_diff=prot_diff_str,
        mrna_unified_diff=mrna_diff_str,
        nmd_status=nmd_status,
    )


@dataclass(frozen=True)
class ScanHit:
    """Single variant discovered by the Splice-Critical SNP Scanner."""

    pos: int  # 1-based
    ref: str
    alt: str
    label: str
    region: str
    consequence: str
    severity: str
    impact_score: float
    splicing_change: bool
    splice_event_kinds: tuple[str, ...]
    max_pwm_delta: float
    nmd_status: str
    protein_hgvs: str
    summary: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "pos": self.pos,
            "ref": self.ref,
            "alt": self.alt,
            "label": self.label,
            "region": self.region,
            "consequence": self.consequence,
            "severity": self.severity,
            "impact_score": round(self.impact_score, 3),
            "splicing_change": self.splicing_change,
            "splice_event_kinds": list(self.splice_event_kinds),
            "max_pwm_delta": round(self.max_pwm_delta, 3),
            "nmd_status": self.nmd_status,
            "protein_hgvs": self.protein_hgvs,
            "summary": self.summary,
        }


@dataclass
class ScanReport:
    """Aggregated saturation mutagenesis report for a gene."""

    gene_id: str
    mode: str
    variants_evaluated: int
    splice_disrupting_count: int
    nmd_triggering_count: int
    top_hits: list[ScanHit]
    sensitivity_by_pos: list[float]  # 0-based index -> max impact score (0..1)

    def to_dict(self) -> dict[str, Any]:
        return {
            "gene_id": self.gene_id,
            "mode": self.mode,
            "variants_evaluated": self.variants_evaluated,
            "splice_disrupting_count": self.splice_disrupting_count,
            "nmd_triggering_count": self.nmd_triggering_count,
            "top_hits": [h.to_dict() for h in self.top_hits],
            "sensitivity_by_pos": [round(x, 3) for x in self.sensitivity_by_pos],
        }


def _select_scan_positions(gene: GeneModel, mode: str) -> list[int]:
    """Return sorted 0-based pre-mRNA indices to scan."""
    n = len(gene.sequence)
    if mode == "full":
        return list(range(n))
    # "splice" mode: scan all introns completely (catches cryptic sites & branch points!)
    # plus +-10 nt exonic flanks around every splice junction.
    selected: set[int] = set()
    for idx in range(len(gene.exons) - 1):
        d_pos = gene.exons[idx].end
        a_pos = gene.exons[idx + 1].start
        low = max(0, d_pos - 10)
        high = min(n, a_pos + 10)
        selected.update(range(low, high))
    return sorted(selected)


def scan_splice_critical_snps(
    gene: GeneModel,
    mode: str = "splice",
    top_n: int = 25,
) -> ScanReport:
    """In-silico saturation mutagenesis scanning for splice-critical & NMD-triggering SNPs.

    Parameters
    ----------
    gene:
        Target ``GeneModel``.
    mode:
        ``"splice"`` (all introns + exon-intron boundary flanks) or ``"full"`` (every base).
    top_n:
        Maximum number of top ranked hits to return.
    """
    if mode not in ("splice", "full"):
        raise ValueError(f"Invalid scan mode '{mode}'. Choose 'splice' or 'full'.")

    wt = compile_transcript(gene)
    positions = _select_scan_positions(gene, mode)
    sensitivity = [0.0] * len(gene.sequence)
    hits: list[ScanHit] = []
    evaluated = 0
    splice_count = 0
    nmd_count = 0

    for pos0 in positions:
        ref = gene.sequence[pos0]
        for alt in ("A", "C", "G", "T"):
            if alt == ref:
                continue
            evaluated += 1
            mut_obj = Mutation(pos=pos0 + 1, ref=ref, alt=alt)
            mut_res = compile_transcript(gene, [mut_obj], wt_baseline=wt)
            diff = diff_compilations(wt, mut_res)

            if diff.impact_score > sensitivity[pos0]:
                sensitivity[pos0] = diff.impact_score

            is_splice = mut_res.has_splicing_change
            if is_splice:
                splice_count += 1
            if mut_res.nmd.triggers_nmd:
                nmd_count += 1

            if is_splice or diff.severity in ("HIGH", "CRITICAL"):
                max_delta = 0.0
                for ev in mut_res.splice_events:
                    canon_d_mut = score_donor_5ss(mut_res.prem_sequence, ev.canonical_donor_pos).score
                    canon_a_mut = score_acceptor_3ss(mut_res.prem_sequence, ev.canonical_acceptor_pos).score
                    candidates = (
                        abs(ev.donor_score - ev.wt_donor_score),
                        abs(ev.acceptor_score - ev.wt_acceptor_score),
                        abs(canon_d_mut - ev.wt_donor_score),
                        abs(canon_a_mut - ev.wt_acceptor_score),
                    )
                    ev_delta = max(candidates)
                    if ev_delta > max_delta:
                        max_delta = ev_delta
                ev_kinds = tuple(
                    sorted({ev.kind for ev in mut_res.splice_events if ev.kind != "canonical"})
                )
                region = (
                    mut_res.mutation_locations[0]["region"]
                    if mut_res.mutation_locations
                    else "Unknown"
                )
                hits.append(
                    ScanHit(
                        pos=pos0 + 1,
                        ref=ref,
                        alt=alt,
                        label=mut_obj.label,
                        region=region,
                        consequence=diff.consequence,
                        severity=diff.severity,
                        impact_score=diff.impact_score,
                        splicing_change=is_splice,
                        splice_event_kinds=ev_kinds,
                        max_pwm_delta=max_delta,
                        nmd_status=mut_res.nmd.status,
                        protein_hgvs=diff.protein_hgvs,
                        summary=diff.summary,
                    )
                )

    # Rank: splicing changes & highest impact score first, then PWM delta, then position
    hits.sort(
        key=lambda h: (
            1 if h.splicing_change else 0,
            h.impact_score,
            h.max_pwm_delta,
            -h.pos,
        ),
        reverse=True,
    )

    return ScanReport(
        gene_id=gene.id,
        mode=mode,
        variants_evaluated=evaluated,
        splice_disrupting_count=splice_count,
        nmd_triggering_count=nmd_count,
        top_hits=hits[: max(1, top_n)],
        sensitivity_by_pos=sensitivity,
    )
