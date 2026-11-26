"""GeneIDE — The Pre-mRNA Splicing, Mutation & NMD Code Debugger."""

from __future__ import annotations

__version__ = "1.0.0"

from .diff import (
    ScanHit,
    ScanReport,
    TranscriptDiff,
    diff_compilations,
    scan_splice_critical_snps,
)
from .models import (
    GENES,
    ExonAnnotation,
    GeneModel,
    MutationPreset,
    get_gene,
    list_genes,
)
from .splicing import (
    BranchPointHit,
    CompileResult,
    Mutation,
    NMDVerdict,
    SpliceEvent,
    SpliceSiteScore,
    apply_mutations,
    compile_transcript,
    parse_mutation,
    scan_branch_point,
    score_acceptor_3ss,
    score_donor_5ss,
    translate_cds,
)

__all__ = [
    "__version__",
    "GENES",
    "ExonAnnotation",
    "GeneModel",
    "MutationPreset",
    "get_gene",
    "list_genes",
    "BranchPointHit",
    "CompileResult",
    "Mutation",
    "NMDVerdict",
    "SpliceEvent",
    "SpliceSiteScore",
    "apply_mutations",
    "compile_transcript",
    "parse_mutation",
    "scan_branch_point",
    "score_acceptor_3ss",
    "score_donor_5ss",
    "translate_cds",
    "ScanHit",
    "ScanReport",
    "TranscriptDiff",
    "diff_compilations",
    "scan_splice_critical_snps",
]
