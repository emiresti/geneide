"""Command-line interface for GeneIDE."""

from __future__ import annotations

import argparse
import json
import sys
from typing import Sequence

from . import __version__
from .diff import diff_compilations, scan_splice_critical_snps
from .models import get_gene, list_genes
from .splicing import compile_transcript, parse_mutation


def _format_compile_report(gene_id: str, res_dict: dict) -> str:
    lines: list[str] = []
    lines.append(f"=== GeneIDE Compiler Report: {gene_id} ===")
    lines.append(
        f"Pre-mRNA: {res_dict['prem_length']} nt | "
        f"Mature mRNA: {res_dict['mature_mrna_length']} nt | "
        f"Protein: {res_dict['protein_length']} aa"
    )
    lines.append(
        f"Exons included: {res_dict['included_exons']} | "
        f"Skipped: {res_dict['skipped_exons']} | "
        f"Retained introns: {res_dict['retained_introns']}"
    )
    lines.append("")
    lines.append("Splice Junctions & PWM Scores (bits):")
    lines.append(
        f"  {'IVS':<5} {'Event':<18} {'5SS Score':>10} {'3SS Score':>10} {'BP Motif (dist)':<18} Note"
    )
    for ev in res_dict["splice_events"]:
        bp = ev["branch_point"]
        bp_str = f"{bp['motif']} (-{bp['distance_to_acceptor']}nt)" if bp else "None"
        lines.append(
            f"  IVS{ev['intron_index']:<2} {ev['kind']:<18} "
            f"{ev['donor_score']:>10.2f} {ev['acceptor_score']:>10.2f} "
            f"{bp_str:<18} {ev['note']}"
        )
    lines.append("")
    nmd = res_dict["nmd"]
    dist_str = (
        f"{nmd['distance_to_last_ejc']} nt"
        if nmd["distance_to_last_ejc"] is not None
        else "N/A"
    )
    lines.append(f"NMD Verdict : {nmd['status']} (Stop->Last EJC: {dist_str})")
    lines.append(f"Details     : {nmd['explanation']}")
    lines.append(f"Protein     : {res_dict['protein']}")
    return "\n".join(lines)


def _cmd_compile(args: argparse.Namespace) -> int:
    if args.list_genes or not args.gene:
        if args.json:
            payload = [g.to_dict(include_sequence=False) for g in list_genes()]
            print(json.dumps(payload, indent=2))
            return 0
        print("Available curated GeneIDE models:")
        for g in list_genes():
            preset_ids = ", ".join(p.id for p in g.presets)
            print(
                f"  {g.id:<6} | {g.chromosome:<12} | {len(g.exons)} exons | "
                f"{g.length} nt | presets: {preset_ids}"
            )
        return 0

    gene = get_gene(args.gene)
    res = compile_transcript(gene)
    if args.json:
        print(json.dumps(res.to_dict(), indent=2))
    else:
        print(_format_compile_report(gene.id, res.to_dict()))
    return 0


def _cmd_mutate(args: argparse.Namespace) -> int:
    gene = get_gene(args.gene)
    mutations = []
    preset_info = None
    if args.preset:
        preset_info = gene.get_preset(args.preset)
        mutations.extend(parse_mutation(m, ref_seq=gene.sequence) for m in preset_info.mutations)
    if args.mutation:
        mutations.extend(parse_mutation(m, ref_seq=gene.sequence) for m in args.mutation)
    if not mutations:
        raise ValueError("Specify at least one --mutation (-m) or --preset.")

    wt = compile_transcript(gene)
    mut = compile_transcript(gene, mutations, wt_baseline=wt)
    diff = diff_compilations(wt, mut)

    if args.json:
        payload = {
            "gene": gene.id,
            "preset": preset_info.to_dict() if preset_info else None,
            "wt": wt.to_dict(include_sequences=False),
            "mutant": mut.to_dict(include_sequences=False),
            "diff": diff.to_dict(),
        }
        print(json.dumps(payload, indent=2))
        return 0

    header = f"=== GeneIDE Mutation Debugger: {gene.id} ==="
    if preset_info:
        header += f" [{preset_info.name} | {preset_info.hgvs}]"
    print(header)
    mut_labels = ", ".join(
        f"{loc['label']} ({loc['region']})" for loc in mut.mutation_locations
    )
    print(f"Applied     : {mut_labels}")
    print(
        f"Consequence : {diff.consequence} [{diff.severity}] | "
        f"Protein: {diff.protein_hgvs} ({diff.wt_protein_length} -> {diff.mut_protein_length} aa)"
    )
    print(
        f"NMD Verdict : {mut.nmd.status} "
        f"(triggers_nmd={mut.nmd.triggers_nmd}, dist_to_EJC={mut.nmd.distance_to_last_ejc} nt)"
    )
    print(f"Summary     : {diff.summary}")
    if diff.exon_usage_changes:
        print(f"Splicing    : {'; '.join(diff.exon_usage_changes)}")
    print("")
    print("Proteome Git-Diff:")
    print(diff.protein_unified_diff)
    return 0


def _cmd_scan(args: argparse.Namespace) -> int:
    gene = get_gene(args.gene)
    report = scan_splice_critical_snps(gene, mode=args.mode, top_n=args.top)

    if args.json:
        print(json.dumps(report.to_dict(), indent=2))
        return 0

    print(f"=== GeneIDE Splice-Critical SNP Scanner: {gene.id} (mode={report.mode}) ===")
    print(
        f"Evaluated: {report.variants_evaluated} SNPs | "
        f"Splice-altering: {report.splice_disrupting_count} | "
        f"NMD-triggering: {report.nmd_triggering_count}"
    )
    print("")
    print(
        f"  {'Variant':<10} {'Region':<16} {'Consequence':<24} "
        f"{'dPWM':>6} {'NMD':<15} {'Protein'}"
    )
    for hit in report.top_hits:
        print(
            f"  {hit.label:<10} {hit.region:<16} {hit.consequence:<24} "
            f"{hit.max_pwm_delta:>6.2f} {hit.nmd_status:<15} {hit.protein_hgvs}"
        )
    return 0


def _cmd_serve(args: argparse.Namespace) -> int:
    from .web.server import run_server

    run_server(host=args.host, port=args.port, open_browser=not args.no_browser)
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the GeneIDE argparse CLI parser (Python 3.10-3.14 safe)."""
    parser = argparse.ArgumentParser(
        prog="geneide",
        description=(
            "GeneIDE — Pre-mRNA Splicing, Mutation & Nonsense-Mediated Decay (NMD) Code Debugger."
        ),
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    sub = parser.add_subparsers(dest="command", required=True)

    # compile
    p_comp = sub.add_parser(
        "compile",
        help="Compile a curated gene pre-mRNA into mature mRNA, protein, PWM scores, and NMD status.",
    )
    p_comp.add_argument(
        "gene",
        nargs="?",
        help="Gene symbol (HBB, DMD, BRCA1). Omit with --list-genes to list available models.",
    )
    p_comp.add_argument(
        "--list-genes",
        action="store_true",
        help="List all curated multi-exon gene models and clinical presets.",
    )
    p_comp.add_argument(
        "--json",
        action="store_true",
        help="Emit structured JSON output.",
    )
    p_comp.set_defaults(func=_cmd_compile)

    # mutate
    p_mut = sub.add_parser(
        "mutate",
        help="Apply SNPs, indels, or clinical presets and compute splicing, NMD, and proteome Git-Diff.",
    )
    p_mut.add_argument("gene", help="Gene symbol (HBB, DMD, BRCA1).")
    p_mut.add_argument(
        "-m",
        "--mutation",
        action="append",
        help="Mutation in 1-based pre-mRNA coords (e.g., 112G>A, 86delAG, 100insT). Repeatable.",
    )
    p_mut.add_argument(
        "--preset",
        help="Curated clinical mutation preset ID (e.g., ivs1_1_ga, ivs1_110_ga, bmd_inframe_skip).",
    )
    p_mut.add_argument(
        "--json",
        action="store_true",
        help="Emit structured JSON output.",
    )
    p_mut.set_defaults(func=_cmd_mutate)

    # scan
    p_scan = sub.add_parser(
        "scan",
        help="Run automated in-silico saturation mutagenesis to find splice-critical and NMD SNPs.",
    )
    p_scan.add_argument("gene", help="Gene symbol (HBB, DMD, BRCA1).")
    p_scan.add_argument(
        "--mode",
        choices=("splice", "full"),
        default="splice",
        help="Scan 'splice' (all introns and splice flanks) or 'full' (100%% of gene positions).",
    )
    p_scan.add_argument(
        "--top",
        type=int,
        default=15,
        help="Number of top-ranked pathogenic variants to display (default: 15).",
    )
    p_scan.add_argument(
        "--json",
        action="store_true",
        help="Emit structured JSON output.",
    )
    p_scan.set_defaults(func=_cmd_scan)

    # serve
    p_srv = sub.add_parser(
        "serve",
        help="Launch the interactive GeneIDE Web Laboratory (dark IDE bio-debugger).",
    )
    p_srv.add_argument(
        "--host",
        default="127.0.0.1",
        help="Bind host address (default: 127.0.0.1).",
    )
    p_srv.add_argument(
        "--port",
        type=int,
        default=8765,
        help="HTTP port (default: 8765).",
    )
    p_srv.add_argument(
        "--no-browser",
        action="store_true",
        help="Do not automatically open the web browser.",
    )
    p_srv.set_defaults(func=_cmd_serve)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (KeyError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
