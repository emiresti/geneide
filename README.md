# GeneIDE — The Pre-mRNA Splicing, Mutation & NMD "Code Debugger"

[![Live Demo](https://img.shields.io/badge/▶_Live_Demo-emiresti.github.io/geneide-38bdf8?style=for-the-badge&labelColor=0b1022)](https://emiresti.github.io/geneide/) [![CI](https://github.com/emiresti/geneide/actions/workflows/ci.yml/badge.svg)](https://github.com/emiresti/geneide/actions/workflows/ci.yml)

> **Treating eukaryotic pre-mRNA splicing, open reading frame (ORF) translation, and Nonsense-Mediated Decay (NMD) quality control like a software compiler & debugger.**

GeneIDE is a research-grade, **zero-dependency** Python 3.10+ computational biology package, CLI, and interactive dark-IDE Web Laboratory. Given an annotated multi-exon gene and any combination of SNPs, insertions, or deletions, GeneIDE scores splice sites with empirical Position Weight Matrices (PWMs), resolves cryptic splicing, exon skipping, and intron retention, compiles mature mRNA, translates the ORF, evaluates the **50–55 nt Exon-Junction Complex (EJC) NMD rule**, and generates a **Proteome & Transcript Git-Diff**.

---

## Key Features

- **Zero External Dependencies**: Pure Python 3.10+ standard library (`math`, `difflib`, `argparse`, `http.server`, `json`).
- **Empirical Splice-Site PWM Scorer (`splicing.py`)**:
  - **5' Donor Splice Site (9-mer `[-3..-1 | +1..+6]`)** log₂-odds PWM around the invariant `GT` dinucleotide.
  - **3' Acceptor Splice Site (15-mer `[-14..-1 | +1]`)** log₂-odds PWM capturing the polypyrimidine tract, `-3` pyrimidine (`Y`), invariant `AG`, and exonic `+1` base.
  - **Branch Point (`YNYURAY`) Scanner**: 7-mer PWM scanning 15–45 nt upstream of candidate 3' acceptors.
- **First-Principles Genetic Compiler**:
  - Resolves **de novo cryptic 3' acceptor activation** via AG-scanning downstream of the branch point (e.g., *HBB* `IVS1-110 G>A`).
  - Resolves canonical donor/acceptor collapse into **cryptic splice-site rescue**, **Exon Skipping** (via Exon Definition collapse), or **Intron Retention**.
  - Evaluates the **50–55 nt EJC NMD rule**, separating **NMD-Triggered** premature termination codons (>55 nt upstream of the final exon-exon junction) from **NMD-Escaping** truncated proteins (<50 nt upstream of the final EJC or inside the terminal exon).
- **Curated Clinical Benchmark Models (`models.py`)**:
  - **`HBB` (Beta-Globin, 3 exons + authentic 130-nt IVS1)**: Benchmarks `IVS1-1 G>A` donor loss (-16 nt exonic cryptic donor → frameshift → NMD), `IVS1-110 G>A` Mediterranean cryptic acceptor (+19 nt intronic insertion carrying an in-frame `TAG` → NMD), `Codon 39 C>T` (Exon 2 → NMD), `Codon 121 G>T` (Exon 3 → NMD Escape), and `HbS Glu6Val` missense.
  - **`DMD` (Dystrophin, 5-exon Monaco Reading-Frame Model)**: Compares in-frame Becker exon skipping (`-66 nt`, NMD-negative), out-of-frame Duchenne exon skipping (`-64 nt` → PTC → NMD), **ASO dual-exon skip therapy** (`-64 - 77 = -141 nt`, restoring the reading frame!), and branch-point intron retention.
  - **`BRCA1` (4-exon Hereditary Cancer & EJC Boundary Model)**: Benchmarks `185delAG`-style frameshift NMD, canonical acceptor loss exon skipping (`IVS1-2 A>G`), and two penultimate-exon nonsense mutations directly straddling the **50–55 nt EJC rule** (`81 nt` → NMD Triggered vs. `27 nt` → NMD Escape).
- **Proteome Git-Diff & Automated Splice-Critical SNP Scanner (`diff.py`)**:
  - Generates unified Git-Diff hunks, HGVS-like protein notation, frameshift diagnostics, and molecular consequence classifications (`Synonymous`, `Missense`, `Nonsense-NMD`, `Nonsense-Escape`, `Frameshift-NMD`, `Splice-Donor-Loss-NMD`, `Cryptic-Acceptor-NMD`, `Exon-Skip`, `Exon-Skip-NMD`, `Intron-Retention`).
  - Performs fast in-silico saturation mutagenesis to automatically discover canonical and cryptic splice-critical SNPs across an entire gene.
- **Interactive Dark-IDE Web Laboratory (`geneide serve`)**:
  - High-DPI **Canvas 2D Pre-mRNA Exon-Intron & Splice-Arc Visualizer** (teal canonical arcs, crimson disrupted markers, amber cryptic/skip arcs, violet branch points, shaded **50-nt NMD boundary**, and mutational sensitivity heatmap).
  - Clickable base-by-base nucleotide editor, 1-click clinical presets, live Proteome Git-Diff, NMD EJC gauge, and **English / Turkish (EN / TR) language toggle**.

---

## Scientific Background

### 1. Position Weight Matrix (PWM) Splice-Site Scoring
Spliceosome assembly depends on base-pairing between U1 snRNA and the 5' splice site (donor), SF1/U2 snRNA recognition of the branch point (`YNYURAY`), and U2AF65/U2AF35 binding to the polypyrimidine tract and 3' splice site (`YAG|G`). GeneIDE computes log-odds information scores in bits against a uniform nucleotide background ($p_0 = 0.25$):

$$S(x) = \sum_{i=1}^{L} \log_2 \frac{P_i(x_i)}{0.25}$$

Canonical human donors typically score `+6` to `+13 bits` and canonical acceptors `+9` to `+14 bits`. Disrupting an invariant `GT` or `AG` dinucleotide causes an immediate ~`9–10 bit` collapse.

### 2. Cryptic Splicing & Exon Skipping
- **De Novo Cryptic Activation (AG-Scanning)**: Even when canonical splice sites remain intact, an intronic mutation such as *HBB* `IVS1-110 G>A` (`GGT → AGT`) creates a high-scoring `AG` dinucleotide between the branch point (`CACTGAC`) and the canonical 3'SS. Scanning 5'→3' from the branch point, the spliceosome selects the upstream cryptic `AG`, splicing 19 intronic bases into Exon 2.
- **Exon Skipping (Exon Definition Model)**: When an internal exon's canonical 5' donor or 3' acceptor collapses without a strong local cryptic substitute, cross-exon recognition fails and the entire internal exon is excised—producing either an in-frame internal deletion (e.g., mild Becker Muscular Dystrophy when $\Delta L \equiv 0 \pmod 3$) or an out-of-frame frameshift (severe Duchenne Muscular Dystrophy when $\Delta L \not\equiv 0 \pmod 3$).

### 3. The 50–55 nt EJC Nonsense-Mediated Decay (NMD) Rule
During pre-mRNA splicing, the spliceosome deposits an **Exon-Junction Complex (EJC)** ~20–24 nt upstream of each exon-exon junction. During the pioneer round of translation, the elongating ribosome displaces EJCs along the coding sequence. If a **Premature Termination Codon (PTC)** halts translation **>50–55 nt upstream of the final exon-exon junction**, the terminal EJC remains bound, recruiting UPF1/SMG decay factors to destroy the mRNA (**NMD Triggered**). Conversely, PTCs located in the final exon or within **<50 nt** of the final junction allow the ribosome to clear the last EJC (**NMD Escape**), translating a stable truncated protein.

---

## Installation & Quick Start

```bash
pip install -e .
```

Or run directly from source with zero installation:

```bash
PYTHONPATH=src python -m geneide compile --list-genes
```

### CLI Usage

```bash
# 1. Compile a wild-type gene model (PWM scores, branch points, mRNA, protein, NMD)
geneide compile HBB

# 2. Simulate classic clinical mutations or custom SNPs/indels
geneide mutate HBB --preset ivs1_1_ga
geneide mutate HBB --preset ivs1_110_ga
geneide mutate DMD --preset aso_frame_rescue
geneide mutate BRCA1 -m 86delAG

# 3. Run in-silico saturation mutagenesis to discover splice-critical SNPs
geneide scan HBB --mode splice --top 15

# 4. Launch the interactive dark-IDE Web Laboratory
geneide serve --port 8765
```

### Python API

```python
from geneide import get_gene, compile_transcript, diff_compilations, scan_splice_critical_snps

hbb = get_gene("HBB")
wt = compile_transcript(hbb)
mut = compile_transcript(hbb, ["221G>A"], wt_baseline=wt)  # HBB IVS1-110 G>A
diff = diff_compilations(wt, mut)

print(diff.consequence)             # Cryptic-Acceptor-NMD
print(mut.nmd.status)               # NMD_TRIGGERED
print(mut.nmd.distance_to_last_ejc) # 226 nt (> 55 nt EJC threshold)
print(diff.protein_unified_diff)

# Automated saturation mutagenesis
scan = scan_splice_critical_snps(hbb, mode="splice", top_n=10)
for hit in scan.top_hits:
    print(hit.label, hit.region, hit.consequence, hit.nmd_status)
```

---

## Running Tests

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

---

## References

1. Shapiro, M. B., & Senapathy, P. (1987). RNA splice junctions of different classes of eukaryotes: sequence statistics and functional implications in gene expression. *Nucleic Acids Research*, 15(17), 7155–7174.
2. Yeo, G., & Burge, C. B. (2004). Maximum entropy modeling of short sequence motifs with applications to RNA splicing signals. *Journal of Computational Biology*, 11(2–3), 377–394.
3. Treisman, R., Orkin, S. H., & Maniatis, T. (1983). Specific transcription and RNA splicing defects in five cloned β-thalassaemia genes. *Nature*, 302, 591–596.
4. Nagy, E., & Maquat, L. E. (1998). A rule for termination-codon position within intron-containing genes: when nonsense affects RNA abundance. *Trends in Biochemical Sciences*, 23(6), 198–199.
5. Monaco, A. P., Bertelson, C. J., Liechti-Gallati, S., Moser, H., & Kunkel, L. M. (1988). An explanation for the phenotypic differences between patients bearing partial deletions of the DMD locus. *Genomics*, 2(1), 90–95.
6. Lindeboom, R. G. H., Supek, F., & Lehner, B. (2016). The rules and impact of nonsense-mediated mRNA decay in human cancers. *Nature Genetics*, 48(10), 1112–1118.

---

## License

MIT License — Copyright (c) 2026 Muhammed Emir Esti.
