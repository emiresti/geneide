"""Curated human multi-exon/intron gene models and clinical mutation presets.

All gene models feature canonical GT...AG introns with authentic polypyrimidine
tracts and YURAY branch points, Kozak-flanked ATG initiation sites, and intact
open reading frames that compile cleanly to full-length proteins with zero
internal stop codons.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class ExonAnnotation:
    """0-based half-open exon interval ``[start, end)`` on pre-mRNA."""

    index: int  # 1-based human exon label (1, 2, 3, ...)
    name: str
    start: int  # 0-based inclusive
    end: int    # 0-based exclusive

    @property
    def length(self) -> int:
        return self.end - self.start

    def to_dict(self) -> dict[str, Any]:
        return {
            "index": self.index,
            "name": self.name,
            "start": self.start,
            "end": self.end,
            "start_1based": self.start + 1,
            "end_1based": self.end,
            "length": self.length,
        }


@dataclass(frozen=True)
class MutationPreset:
    """Curated clinical / molecular benchmark mutation preset."""

    id: str
    name: str
    name_tr: str
    hgvs: str
    category: str
    description: str
    description_tr: str
    clinical_phenotype: str
    clinical_phenotype_tr: str
    mutations: tuple[dict[str, Any], ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "name": self.name,
            "name_tr": self.name_tr,
            "hgvs": self.hgvs,
            "category": self.category,
            "description": self.description,
            "description_tr": self.description_tr,
            "clinical_phenotype": self.clinical_phenotype,
            "clinical_phenotype_tr": self.clinical_phenotype_tr,
            "mutations": [dict(m) for m in self.mutations],
        }


@dataclass(frozen=True)
class GeneModel:
    """Annotated eukaryotic pre-mRNA gene model."""

    id: str
    symbol: str
    name: str
    name_tr: str
    chromosome: str
    transcript_id: str
    summary: str
    summary_tr: str
    sequence: str
    exons: tuple[ExonAnnotation, ...]
    cds_start_mrna: int
    presets: tuple[MutationPreset, ...] = ()

    @property
    def length(self) -> int:
        return len(self.sequence)

    def introns(self) -> list[dict[str, Any]]:
        """Return 0-based half-open intron coordinates between consecutive exons."""
        result: list[dict[str, Any]] = []
        for idx in range(len(self.exons) - 1):
            start = self.exons[idx].end
            end = self.exons[idx + 1].start
            result.append(
                {
                    "index": idx + 1,
                    "name": f"IVS{idx + 1}",
                    "start": start,
                    "end": end,
                    "start_1based": start + 1,
                    "end_1based": end,
                    "length": end - start,
                }
            )
        return result

    def get_preset(self, preset_id: str) -> MutationPreset:
        key = preset_id.strip().lower()
        for preset in self.presets:
            if preset.id.lower() == key:
                return preset
        available = ", ".join(p.id for p in self.presets)
        raise KeyError(f"Unknown preset '{preset_id}' for {self.id}. Available: {available}")

    def to_dict(self, include_sequence: bool = True) -> dict[str, Any]:
        data: dict[str, Any] = {
            "id": self.id,
            "symbol": self.symbol,
            "name": self.name,
            "name_tr": self.name_tr,
            "chromosome": self.chromosome,
            "transcript_id": self.transcript_id,
            "summary": self.summary,
            "summary_tr": self.summary_tr,
            "length": self.length,
            "cds_start_mrna": self.cds_start_mrna,
            "exons": [e.to_dict() for e in self.exons],
            "introns": self.introns(),
            "presets": [p.to_dict() for p in self.presets],
        }
        if include_sequence:
            data["sequence"] = self.sequence
        return data


def _build_hbb() -> GeneModel:
    """Authentic human HBB (Beta-Globin) 3-exon model with exact 130-nt IVS1."""
    utr5 = "GCAACCTCAAACAGACACC"  # 19 nt authentic HBB 5'UTR Kozak leader
    e1_cds = (
        "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAAC"
        "GTGGATGAAGTTGGTGGTGAGGCCCTGGGCAG"
    )  # 92 nt authentic HBB Exon 1 CDS
    e1 = utr5 + e1_cds  # 111 nt

    # Exact 130-nt authentic human HBB IVS1 (RefSeq NG_000007.3)
    # Contains branch point CACTGAC (branch A at IVS1 pos 94) and IVS1-110 G at pos 110
    ivs1 = (
        "GTTGGTATCAAGGTTACAAGACAGGTTTAAGGAGACCAATAGAAACTGGGCATGTGGAGA"
        "CAGAGAAGACTCTTGGGTTTCTGATAGGCACTGACTCTCTCTGCCTATTGGTCTATTTTC"
        "CCACCCTTAG"
    )  # 130 nt

    # Exact 223-nt authentic human HBB Exon 2 CDS
    e2 = (
        "GCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCAC"
        "TCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGC"
        "CTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGA"
        "GCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGG"
    )  # 223 nt

    # Compact authentic-junction HBB IVS2 (103 nt: authentic 5' & 3' ends + CTAAT BP)
    ivs2 = (
        "GTGAGTCTATGGGACCCTTGATGTTTTCTTTCCCCTTCTTTTCTATGGTTAAGTTCTCAT"
        "GTTTCTGCTAATCATGTTCATACCTCTTATCTTCCTCCCACAG"
    )  # 103 nt

    # Exact 129-nt authentic human HBB Exon 3 CDS (ends with TAA stop)
    e3_cds = (
        "CTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCA"
        "CCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAG"
        "TATCACTAA"
    )  # 129 nt
    utr3 = "GCTCGCTTTCTTGCTGTCC"  # 19 nt authentic HBB 3'UTR
    e3 = e3_cds + utr3  # 148 nt

    parts = [e1, ivs1, e2, ivs2, e3]
    seq = "".join(parts)

    e1_start = 0
    e1_end = len(e1)
    ivs1_start = e1_end
    e2_start = ivs1_start + len(ivs1)
    e2_end = e2_start + len(e2)
    ivs2_start = e2_end
    e3_start = ivs2_start + len(ivs2)
    e3_end = e3_start + len(e3)

    # Exact 1-based pre-mRNA coordinates for curated clinical variants
    ivs1_1_pos = ivs1_start + 1          # IVS1+1 G>A (c.92+1G>A)
    ivs1_110_pos = ivs1_start + 110      # IVS1-110 G>A (c.93-21G>A)
    codon39_pos = e2_start + 25 + 1      # c.118C>T (Gln40*, classic Codon 39)
    codon121_pos = e3_start + 48 + 1     # c.364G>T (Glu122*, classic Codon 121)
    hbs_pos = len(utr5) + 19 + 1         # c.20A>T (Glu7Val, classic HbS Glu6Val)

    assert seq[ivs1_1_pos - 1] == "G"
    assert seq[ivs1_110_pos - 1] == "G"
    assert seq[codon39_pos - 1] == "C"
    assert seq[codon121_pos - 1] == "G"
    assert seq[hbs_pos - 1] == "A"

    exons = (
        ExonAnnotation(1, "Exon 1", e1_start, e1_end),
        ExonAnnotation(2, "Exon 2", e2_start, e2_end),
        ExonAnnotation(3, "Exon 3", e3_start, e3_end),
    )

    presets = (
        MutationPreset(
            id="ivs1_1_ga",
            name="IVS1-1 G>A (Donor Loss)",
            name_tr="IVS1-1 G>A (Donör Kaybı)",
            hgvs="c.92+1G>A",
            category="splicing",
            description=(
                "Destroys the invariant GT 5' donor dinucleotide of Intron 1, collapsing "
                "canonical PWM score and activating the upstream exonic cryptic donor (-16 nt), "
                "causing a frameshift and NMD-triggering PTC in Exon 2."
            ),
            description_tr=(
                "İntron 1'in değişmez GT 5' donör dinükleotidini bozar; kanonik PWM skorunu "
                "çökertip Ekzon 1 içindeki kriptik donörü (-16 nt) aktive ederek çerçeve kayması "
                "ve Ekzon 2'de NMD tetikleyen erken durdurma kodonu (PTC) oluşturur."
            ),
            clinical_phenotype="Beta(0)-Thalassemia (Severe, NMD-mediated loss of beta-globin)",
            clinical_phenotype_tr="Beta(0)-Talasemi (Ağır, NMD aracılı beta-globin kaybı)",
            mutations=({"pos": ivs1_1_pos, "ref": "G", "alt": "A"},),
        ),
        MutationPreset(
            id="ivs1_110_ga",
            name="IVS1-110 G>A (Cryptic Acceptor)",
            name_tr="IVS1-110 G>A (Kriptik Akseptör)",
            hgvs="c.93-21G>A",
            category="cryptic",
            description=(
                "Mediterranean beta-thalassemia hallmark: creates a de novo AG 3' acceptor "
                "19 nt upstream of Exon 2 downstream of the branch point. Retains 19 intronic "
                "bases encoding an in-frame TAG stop codon >55 nt before the final EJC -> NMD."
            ),
            description_tr=(
                "Akdeniz beta-talasemisinin klasik mutasyonu: Ekzon 2'nin 19 nt yukarısında "
                "yeni bir AG 3' akseptör bölgesi oluşturur. Eklenen 19 intronik baz, son EJC'den "
                ">55 nt önce okuma çerçevesi içinde TAG durdurma kodonu taşıdığından NMD tetikler."
            ),
            clinical_phenotype="Beta(+)-Thalassemia (Mediterranean cryptic splicing defect)",
            clinical_phenotype_tr="Beta(+)-Talasemi (Akdeniz kriptik kırpılma kusuru)",
            mutations=({"pos": ivs1_110_pos, "ref": "G", "alt": "A"},),
        ),
        MutationPreset(
            id="codon39_ct",
            name="Codon 39 C>T (Q40* — NMD Trigger)",
            name_tr="Kodon 39 C>T (Q40* — NMD Tetikleyici)",
            hgvs="c.118C>T (p.Gln40*)",
            category="nmd",
            description=(
                "Nonsense mutation in Exon 2 (198 nt upstream of the Exon 2|3 junction). "
                "Exceeds the 50–55 nt EJC rule threshold, triggering complete NMD degradation."
            ),
            description_tr=(
                "Ekzon 2'de anlamsız (nonsense) mutasyon (Ekzon 2|3 bağlantısından 198 nt önce). "
                "50–55 nt EJC kural eşiğinin çok üzerinde olduğundan tam NMD yıkımını tetikler."
            ),
            clinical_phenotype="Beta(0)-Thalassemia (Recessive loss-of-function via NMD)",
            clinical_phenotype_tr="Beta(0)-Talasemi (NMD yoluyla resesif işlev kaybı)",
            mutations=({"pos": codon39_pos, "ref": "C", "alt": "T"},),
        ),
        MutationPreset(
            id="codon121_gt",
            name="Codon 121 G>T (E122* — NMD Escape)",
            name_tr="Kodon 121 G>T (E122* — NMD Kaçışı)",
            hgvs="c.364G>T (p.Glu122*)",
            category="nmd",
            description=(
                "Premature stop codon in the terminal Exon 3 (downstream of the final EJC). "
                "Escapes NMD quality control and translates into a toxic truncated beta-globin."
            ),
            description_tr=(
                "Son ekzon (Ekzon 3) içinde, son EJC'nin aşağısında yer alan erken durdurma kodonu. "
                "NMD kalite kontrolünden kaçar ve toksik, kırpılmış bir beta-globin proteini üretir."
            ),
            clinical_phenotype="Dominant Inclusion-Body Beta-Thalassemia (NMD Escape)",
            clinical_phenotype_tr="Dominant İnklüzyon Cisimcikli Beta-Talasemi (NMD Kaçışı)",
            mutations=({"pos": codon121_pos, "ref": "G", "alt": "T"},),
        ),
        MutationPreset(
            id="hbs_glu6val",
            name="HbS Glu6Val (c.20A>T Missense)",
            name_tr="HbS Glu6Val (c.20A>T Yanlış Anlamlı)",
            hgvs="c.20A>T (p.Glu7Val)",
            category="missense",
            description=(
                "Classic Sickle-Cell Disease substitution replacing hydrophilic Glu with "
                "hydrophobic Val without altering pre-mRNA splicing or protein length."
            ),
            description_tr=(
                "Klasik Orak Hücre Anemisi mutasyonu: pre-mRNA kırpılmasını veya protein uzunluğunu "
                "değiştirmeden hidrofilik Glu yerine hidrofobik Val koyar."
            ),
            clinical_phenotype="Sickle-Cell Anemia (Intact splicing, structural hemoglobinopathy)",
            clinical_phenotype_tr="Orak Hücre Anemisi (Sağlam kırpılma, yapısal hemoglobinopati)",
            mutations=({"pos": hbs_pos, "ref": "A", "alt": "T"},),
        ),
    )

    return GeneModel(
        id="HBB",
        symbol="HBB",
        name="Hemoglobin Subunit Beta (Beta-Globin)",
        name_tr="Hemoglobin Alt Birimi Beta (Beta-Globin)",
        chromosome="chr11p15.4",
        transcript_id="NM_000518.5 (compact IVS2)",
        summary=(
            "Authentic human 3-exon beta-globin coding sequence with full 130-nt IVS1. "
            "Benchmarks canonical donor loss (IVS1-1), cryptic acceptor activation (IVS1-110), "
            "and EJC-dependent NMD (Codon 39 vs. Codon 121)."
        ),
        summary_tr=(
            "Tam 130 nt uzunluğunda gerçek IVS1 içeren özgün 3-ekzonlu insan beta-globin modeli. "
            "Kanonik donör kaybı (IVS1-1), kriptik akseptör aktivasyonu (IVS1-110) ve "
            "EJC bağımlı NMD kuralını (Kodon 39 ve Kodon 121) doğrudan karşılaştırır."
        ),
        sequence=seq,
        exons=exons,
        cds_start_mrna=len(utr5),
        presets=presets,
    )


def _build_dmd() -> GeneModel:
    """Human Dystrophin (DMD) 5-exon Monaco reading-frame & ASO exon-skipping model."""
    utr5 = "ACACAGCTGAAGGCCACC"  # 18 nt with Kozak GCCACC

    # Exon 1 (66 nt CDS = 22 codons, phase 0 -> 0, authentic DMD N-terminus)
    e1_cds = "ATGCTTTGGTGGGAAGAAGTAGAGGACTGTTATGAAAGAGAAGATGTTCAAAAGAAAACATTCAAG"
    e1 = utr5 + e1_cds  # 84 nt

    # Intron 1 (76 nt, canonical GT...AG, branch point CTCTAAC at -26, zero strong cryptic GT)
    ivs1 = "GTAAGTCACATCAGCATCTTCTGATACCTTCACCATCCAACCACACTCTAACCTTTCTCTTCCTCTTTCCCCACAG"

    # Exon 2 (66 nt CDS = 22 codons, 0 mod 3 -> IN-FRAME skippable Becker exon; zero GT)
    e2 = "GGACTGGATCTCATCCAGGAGCAGCTTCAGCTGCTGGAACAGCACCTCAAGGAGATCATCCAGCAG"

    # Intron 2 (74 nt)
    ivs2 = "GTAAGTCACATCCATCACTTCCCATCATCCAACCACACCATCCACACTCTAACCTTTCTCTTCCTTTCCCACAG"

    # Exon 3 (64 nt CDS = 21 codons + 1 nt 'G', 1 mod 3 -> OUT-OF-FRAME Duchenne exon; zero GT)
    e3 = "GAACTGGAACACATCCAGCTGCTCCAGAAGGACATCCACCTCCAGGAGCTGCTCCAACAGACAG"

    # Intron 3 (74 nt)
    ivs3 = "GTAAGTCACCATCCATCACTTCCCATCATCCAACCACATCCACAACTCTAACCTTTCTCTTCCTTTCCCCACAG"

    # Exon 4 (77 nt CDS = 2 nt 'GC' completing G+GC=GGC + 25 codons, 2 mod 3)
    # Note: Exon 3 (64) + Exon 4 (77) = 141 nt (0 mod 3 -> ASO dual-skip restores frame!)
    # When Exon 3 is skipped, Exon 4 reads from index 0: GCC TGG ATA AAC TAA -> PTC at idx 12!
    # Distance from idx 12 to Exon 4|5 junction = 77 - 12 = 65 nt (> 55 nt -> NMD TRIGGERED!)
    e4 = (
        "GCCTGGATAAACTAACTCACCAGCTCCAGGAGCTGATCCAGAAGGACATCCACCTCCAGGAGCTG"
        "CTCCAGCAG"
    )  # 76? Let's make exact 77 nt!
    # Wait: count carefully: GC (2) + 25 codons (75) = 77 nt:
    e4 = (
        "GC"
        "CTGGATAAACTAACT"  # 5 codons (15 nt): L D K L T  | shifted idx 0: GCC TGG ATA AAC TAA(*)
        "CACCAGCTCCAGGAG"  # 5 codons (15 nt): H Q L Q E
        "CTGATCCAGAAGGAC"  # 5 codons (15 nt): L I Q K D
        "ATCCACCTCCAGGAG"  # 5 codons (15 nt): I H L Q E
        "CTGATCCAGCAGCAG"  # 5 codons (15 nt): L I Q Q Q  (ends CAG!)
    )  # 2 + 75 = 77 nt!

    # Intron 4 (74 nt)
    ivs4 = "GTAAGTCACCATCCATCACTTCCCATCATCCAACCACATCCACAACTCTAACCTTTCTCTTCCTTTCCCCACAG"

    # Exon 5 (63 nt CDS = 20 aa + TGA stop, frame 0 -> 0) + 18 nt 3'UTR
    e5_cds = "GAACTCAAGGAGATGATCAAGCAGCTGCAGCAGGACATCAAGCTGCTCAAGGACCACCAGTGA"
    utr3 = "ACACCTTCCTGCTGAACC"
    e5 = e5_cds + utr3  # 81 nt

    seq = "".join([e1, ivs1, e2, ivs2, e3, ivs3, e4, ivs4, e5])

    offsets = []
    pos = 0
    for block in [e1, ivs1, e2, ivs2, e3, ivs3, e4, ivs4, e5]:
        offsets.append((pos, pos + len(block)))
        pos += len(block)

    exons = (
        ExonAnnotation(1, "Exon 1 (e43)", offsets[0][0], offsets[0][1]),
        ExonAnnotation(2, "Exon 2 (e48-inframe)", offsets[2][0], offsets[2][1]),
        ExonAnnotation(3, "Exon 3 (e44-outframe)", offsets[4][0], offsets[4][1]),
        ExonAnnotation(4, "Exon 4 (e45-pair)", offsets[6][0], offsets[6][1]),
        ExonAnnotation(5, "Exon 5 (e46)", offsets[8][0], offsets[8][1]),
    )

    ivs2_donor_pos = offsets[3][0] + 1   # Intron 2 +1 G>A -> skips Exon 2 (66 nt, in-frame!)
    ivs3_donor_pos = offsets[5][0] + 1   # Intron 3 +1 G>A -> skips Exon 3 (64 nt, out-of-frame!)
    ivs4_donor_pos = offsets[7][0] + 1   # Intron 4 +1 G>A -> skips Exon 4 (77 nt; paired with E3 = 141 nt in-frame!)
    ivs1_bp_pos = offsets[1][0] + ivs1.index("CTCTAAC") + 5 + 1  # Branch-point A in Intron 1

    assert seq[ivs2_donor_pos - 1] == "G"
    assert seq[ivs3_donor_pos - 1] == "G"
    assert seq[ivs4_donor_pos - 1] == "G"
    assert seq[ivs1_bp_pos - 1] == "A"

    presets = (
        MutationPreset(
            id="bmd_inframe_skip",
            name="Becker BMD: In-Frame Exon 2 Skip",
            name_tr="Becker BMD: Çerçeve İçi Ekzon 2 Atlaması",
            hgvs="c.132+1G>A (Delta-Exon2, -66 nt)",
            category="exon-skip",
            description=(
                "Destroys Exon 2's 5' donor splice site. Exon 2 (66 nt, divisible by 3) is "
                "skipped cleanly in-frame, preserving the C-terminus and avoiding NMD (Monaco Rule)."
            ),
            description_tr=(
                "Ekzon 2'nin 5' donör kırpılma bölgesini bozar. 66 nt (3'e tam bölünür) uzunluğundaki "
                "Ekzon 2 okuma çerçevesini bozmadan atlanır; NMD tetiklenmez (Monaco Kuralı)."
            ),
            clinical_phenotype="Becker Muscular Dystrophy (Mild, internally deleted dystrophin)",
            clinical_phenotype_tr="Becker Musküler Distrofi (Hafif, içten eksilmiş distrofin)",
            mutations=({"pos": ivs2_donor_pos, "ref": "G", "alt": "A"},),
        ),
        MutationPreset(
            id="dmd_outframe_skip",
            name="Duchenne DMD: Out-of-Frame Exon 3 Skip",
            name_tr="Duchenne DMD: Çerçeve Dışı Ekzon 3 Atlaması",
            hgvs="c.196+1G>A (Delta-Exon3, -64 nt)",
            category="exon-skip",
            description=(
                "Destroys Exon 3's 5' donor splice site. Skipping Exon 3 (64 nt, not divisible "
                "by 3) shifts the reading frame in Exon 4, creating a PTC 65 nt upstream of the "
                "final EJC -> NMD Degradation."
            ),
            description_tr=(
                "Ekzon 3'ün 5' donör bölgesini bozar. 64 nt (3'e bölünmez) Ekzon 3'ün atlanması "
                "Ekzon 4'te çerçeve kaymasına ve son EJC'den 65 nt önce PTC oluşumuna yol açar -> NMD."
            ),
            clinical_phenotype="Duchenne Muscular Dystrophy (Severe, complete dystrophin loss via NMD)",
            clinical_phenotype_tr="Duchenne Musküler Distrofi (Ağır, NMD ile tam distrofin kaybı)",
            mutations=({"pos": ivs3_donor_pos, "ref": "G", "alt": "A"},),
        ),
        MutationPreset(
            id="aso_frame_rescue",
            name="ASO Therapy: Dual-Exon Skip Rescue (E3+E4)",
            name_tr="ASO Tedavisi: Çift Ekzon Atlatma Kurtarması (E3+E4)",
            hgvs="c.196+1G>A + c.273+1G>A (-141 nt, in-frame)",
            category="therapy",
            description=(
                "Models antisense oligonucleotide (ASO) exon-skipping therapy: co-skipping "
                "Exon 4 (77 nt) alongside out-of-frame Exon 3 (64 nt) removes 141 nt (47 codons), "
                "restoring the reading frame and rescuing the transcript from NMD!"
            ),
            description_tr=(
                "Antisens oligonükleotid (ASO) ekzon atlatma tedavisini modeller: çerçeve dışı "
                "Ekzon 3 (64 nt) ile birlikte Ekzon 4'ün (77 nt) atlanması toplam 141 nt (47 kodon) "
                "çıkararak okuma çerçevesini geri kazandırır ve transkripti NMD'den kurtarır!"
            ),
            clinical_phenotype="Therapeutic DMD -> BMD Frame Restoration (NMD Rescued)",
            clinical_phenotype_tr="Terapötik DMD -> BMD Çerçeve Kurtarması (NMD Engellendi)",
            mutations=(
                {"pos": ivs3_donor_pos, "ref": "G", "alt": "A"},
                {"pos": ivs4_donor_pos, "ref": "G", "alt": "A"},
            ),
        ),
        MutationPreset(
            id="intron1_bp_retention",
            name="Intron 1 Branch-Point Loss (Intron Retention)",
            name_tr="İntron 1 Dallanma Noktası Kaybı (İntron Tutulması)",
            hgvs="IVS1-26A>G (YURAY branch-point A>G)",
            category="splicing",
            description=(
                "Mutates the conserved branch-point Adenosine (CTCTAAC -> CTCTAGC) inside "
                "Intron 1, impairing lariat formation and causing Intron 1 Retention and NMD."
            ),
            description_tr=(
                "İntron 1 içindeki korunmuş dallanma noktası Adenozinini (CTCTAAC -> CTCTAGC) "
                "bozarak lariat oluşumunu engeller; İntron 1 tutulmasına ve NMD'ye yol açar."
            ),
            clinical_phenotype="Dystrophinopathy via Branch-Point Intron Retention",
            clinical_phenotype_tr="Dallanma Noktası İntron Tutulması Kaynaklı Distrofinopati",
            mutations=({"pos": ivs1_bp_pos, "ref": "A", "alt": "G"},),
        ),
    )

    return GeneModel(
        id="DMD",
        symbol="DMD",
        name="Dystrophin (Monaco Reading-Frame Model)",
        name_tr="Distrofin (Monaco Okuma Çerçevesi Modeli)",
        chromosome="chrXp21.2",
        transcript_id="NM_004006.3 (5-exon frame model)",
        summary=(
            "5-exon dystrophin reading-frame benchmark comparing in-frame Becker exon skipping "
            "(66 nt), out-of-frame Duchenne exon skipping (64 nt -> NMD), ASO dual-skip frame "
            "restoration (64+77 = 141 nt), and branch-point intron retention."
        ),
        summary_tr=(
            "Çerçeve içi Becker ekzon atlaması (66 nt), çerçeve dışı Duchenne ekzon atlaması "
            "(64 nt -> NMD), ASO çift ekzon atlatma kurtarması (64+77 = 141 nt) ve dallanma "
            "noktası intron tutulmasını karşılaştıran 5-ekzonlu distrofin modeli."
        ),
        sequence=seq,
        exons=exons,
        cds_start_mrna=len(utr5),
        presets=presets,
    )


def _build_brca1() -> GeneModel:
    """Human BRCA1 4-exon model: 185delAG frameshift, acceptor skip, and 50-nt EJC boundary."""
    utr5 = "CGCTGCGCTCAGGCCACC"  # 18 nt with Kozak GCCACC

    # Exon 1 (72 nt CDS = 24 codons, authentic BRCA1 N-terminus MDLSALRVEEVQNVINAMQKILEQ)
    # Codon 23 is GAG (CDS 67-69, AG at 68-69 -> classic 185delAG frameshift site!)
    e1_cds = "ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAAATCTTAGAGCAG"
    e1 = utr5 + e1_cds  # 90 nt

    # Intron 1 (74 nt)
    ivs1 = "GTAAGTCACCATCCATCACTTCCCATCATCCAACCACATCCACAACTCTAACCTTTCTCTTCCTTTCCCCACAG"

    # Exon 2 (77 nt CDS = 25 codons + 2 nt 'AG' -> ends 'ATCAG' => 'CAG' donor; 2 mod 3)
    # In 185delAG (Exon 1 loses 2 nt -> 70 nt = 23 codons + 1 nt), Exon 2 reads shifted at idx 2:
    # idx 9..14 WT = CCT(P) AAG(K) => shifted idx 11..13 = TAA (*) inside Exon 2 -> NMD!
    e2 = (
        "GACCTGGAG"  # 9 nt: D L E
        "CCTAAG"     # 6 nt: P K  (shifted idx 11..13 = TAA stop!)
        "CAGCTCCAGGAGCTGATCCAGCAGGACATCCACCTCCAGGAGCTGATCCAGCAGGACATC"  # 60 nt: 20 codons
        "AG"         # 2 nt completing 'CAG' donor (split codon AG+G = AGG Arg)
    )  # 77 nt!

    # Intron 2 (74 nt)
    ivs2 = "GTAAGTCACCATCCATCACTTCCCATCATCCAACCACATCCACAACTCTAACCTTTCTCTTCCTTTCCCCACAG"

    # Exon 3 (103 nt CDS = 1 nt 'G' completing AGG + 34 codons = 103 nt; penultimate exon!)
    # - If Exon 2 is skipped (acceptor loss), Exon 3 reads from idx 0:
    #   idx 0..17: G + ATC CAG CTA CTA AAT ... => idx 15..17 = AAT? Make shifted stop at idx 15!
    #   Let's put WT at idx 1..18: ATC(1..3) CAG(4..6) CTC(7..9) CTA(10..12) ACA(13..15) TAG? No!
    #   In shifted frame (0, 3, 6, 9, 12, 15):
    #   0..2 = GAT, 3..5 = CCA, 6..8 = GCT, 9..11 = CCA, 12..14 = ACT, 15..17 = TAA(*)!
    #   Let's verify WT frame (1..3, 4..6, 7..9, 10..12, 13..15, 16..18):
    #   0='G' (with Exon2 'AG' -> AGG),
    #   1..3='ATC'(I), 4..6='CAG'(Q), 7..9='CTC'(L), 10..12='CAA'(Q), 13..15='CTT'(L), 16..18='AAC'(N)!
    #   Wait check shifted 15..17: idx15='T', idx16='A', idx17='A' -> TAA(*) at idx 15!
    #   Distance to Exon 3|4 junction = 103 - 15 = 88 nt (> 55 nt -> NMD TRIGGERED!)
    # - Also place two WT CAG (Gln) codons in Exon 3:
    #   * idx 22..24 = 'CAG' -> mutating C>T gives TAG at idx 22 (103 - 22 = 81 nt > 55 nt -> NMD!)
    #   * idx 76..78 = 'CAG' -> mutating C>T gives TAG at idx 76 (103 - 76 = 27 nt < 50 nt -> NMD ESCAPE!)
    e3 = (
        "G"              # idx 0 (completes Exon 2 'AG' -> AGG)
        "ATCCAGCTCCAACTTAAC"  # idx 1..18 (6 codons: I Q L Q L N; shifted idx 15..17 = TAA!)
        "GAG"            # idx 19..21 (E)
        "CAG"            # idx 22..24 (Q -> NMD-triggering PTC at 81 nt before EJC!)
        "CTCCAGGAGCTGATCCAGCAGGACATCCACCTCCAGGAGCTGATCCAGCAG"  # idx 25..75 (17 codons = 51 nt)
        "CAG"            # idx 76..78 (Q -> NMD-escaping PTC at 27 nt before EJC!)
        "GACATCCACCTCCAGGAGCTGATC"  # idx 79..102 (8 codons = 24 nt; ends ATC? Let's end CAG!)
    )
    e3 = (
        "G"
        "ATCCAGCTCCAACTTAAC"  # 18 nt
        "GAG"                 # 3 nt (total 22)
        "CAG"                 # 3 nt (idx 22..24, 81 nt before EJC)
        "CTCCAGGAGCTGATCCAGCAGGACATCCACCTCCAGGAGCTGATCCAGCAG"  # 51 nt (total 76)
        "CAG"                 # 3 nt (idx 76..78, 27 nt before EJC)
        "GACATCCACCTCCAGGAGCTGCAG"  # 24 nt (total 103 nt, ends CAG for strong donor!)
    )  # 1 + 18 + 3 + 3 + 51 + 3 + 24 = 103 nt!

    # Intron 3 (74 nt)
    ivs3 = "GTAAGTCACCATCCATCACTTCCCATCATCCAACCACATCCACAACTCTAACCTTTCTCTTCCTTTCCCCACAG"

    # Exon 4 (75 nt CDS = 24 aa + TAA stop, final exon, frame 0 -> 0) + 18 nt 3'UTR
    e4_cds = "GAACTCAAGGAGATGATCCAGCAGCTCCAGGAGGACATCCACCTCCAGGAGCTGATCCAGCACCACCAGCAGTAA"
    utr3 = "ACTTCCTGACCTTGCACC"
    e4 = e4_cds + utr3  # 93 nt

    seq = "".join([e1, ivs1, e2, ivs2, e3, ivs3, e4])

    offsets = []
    pos = 0
    for block in [e1, ivs1, e2, ivs2, e3, ivs3, e4]:
        offsets.append((pos, pos + len(block)))
        pos += len(block)

    exons = (
        ExonAnnotation(1, "Exon 1 (RING)", offsets[0][0], offsets[0][1]),
        ExonAnnotation(2, "Exon 2", offsets[2][0], offsets[2][1]),
        ExonAnnotation(3, "Exon 3 (Penultimate)", offsets[4][0], offsets[4][1]),
        ExonAnnotation(4, "Exon 4 (BRCT Final)", offsets[6][0], offsets[6][1]),
    )

    del_ag_pos = len(utr5) + 67 + 1           # c.68_69delAG (AG in codon 23 GAG)
    ptc_nmd_pos = offsets[4][0] + 22 + 1      # Exon 3 C>T at 81 nt upstream of final EJC
    ptc_escape_pos = offsets[4][0] + 76 + 1   # Exon 3 C>T at 27 nt upstream of final EJC
    ivs1_acc_pos = offsets[2][0] - 2 + 1      # IVS1-2 A>G (canonical AG -> GG acceptor loss)

    assert seq[del_ag_pos - 1 : del_ag_pos + 1] == "AG"
    assert seq[ptc_nmd_pos - 1] == "C"
    assert seq[ptc_escape_pos - 1] == "C"
    assert seq[ivs1_acc_pos - 1] == "A"

    presets = (
        MutationPreset(
            id="brca1_185delag",
            name="185delAG-Style Frameshift (delAG)",
            name_tr="185delAG Tipi Çerçeve Kayması (delAG)",
            hgvs="c.68_69delAG (p.Glu23fs)",
            category="frameshift",
            description=(
                "2-bp deletion in Exon 1 modeled after the pathogenic BRCA1 185delAG founder "
                "variant. Induces an immediate frameshift and PTC in Exon 2 -> NMD Degradation."
            ),
            description_tr=(
                "Patojenik BRCA1 185delAG kurucu varyantından modellenmiş 2 bazlık delesyon. "
                "Ekzon 2'de çerçeve kayması ve erken durdurma kodonu oluşturarak NMD tetikler."
            ),
            clinical_phenotype="Hereditary Breast/Ovarian Cancer (Pathogenic Frameshift-NMD)",
            clinical_phenotype_tr="Kalıtsal Meme/Over Kanseri (Patojenik Çerçeve Kayması-NMD)",
            mutations=({"pos": del_ag_pos, "ref": "AG", "alt": ""},),
        ),
        MutationPreset(
            id="brca1_ejc_nmd_trigger",
            name="Penultimate-Exon PTC (>55 nt to EJC -> NMD)",
            name_tr="Sondan Önceki Ekzon PTC (EJC'ye >55 nt -> NMD)",
            hgvs="Exon3 c.172C>T (81 nt upstream of EJC)",
            category="nmd",
            description=(
                "Nonsense mutation 81 nt upstream of the Exon 3|4 junction (>55 nt threshold). "
                "Ribosome halts before clearing the terminal EJC -> triggers NMD degradation."
            ),
            description_tr=(
                "Ekzon 3|4 bağlantısının 81 nt yukarısında (>55 nt eşiği) anlamsız mutasyon. "
                "Ribozom son EJC'yi temizleyemeden durur -> NMD yıkımı tetiklenir."
            ),
            clinical_phenotype="Loss-of-Function via NMD Degradation (>55 nt EJC rule)",
            clinical_phenotype_tr="NMD Yıkımı ile İşlev Kaybı (>55 nt EJC kuralı)",
            mutations=({"pos": ptc_nmd_pos, "ref": "C", "alt": "T"},),
        ),
        MutationPreset(
            id="brca1_ejc_nmd_escape",
            name="Penultimate-Exon PTC (<50 nt to EJC -> Escape)",
            name_tr="Sondan Önceki Ekzon PTC (EJC'ye <50 nt -> Kaçış)",
            hgvs="Exon3 c.226C>T (27 nt upstream of EJC)",
            category="nmd",
            description=(
                "Nonsense mutation only 27 nt upstream of the Exon 3|4 junction — inside the "
                "50-nt EJC immunity zone! Ribosome displaces the final EJC -> escapes NMD and "
                "yields a stable truncated BRCT-deficient protein."
            ),
            description_tr=(
                "Ekzon 3|4 bağlantısının yalnızca 27 nt yukarısında — 50 nt'lik EJC bağışıklık "
                "bölgesinde! Ribozom son EJC'yi yerinden oynatır -> NMD'den kaçar ve kararlı, "
                "kırpılmış bir BRCT-eksik protein üretilir."
            ),
            clinical_phenotype="NMD-Escaping Truncated Protein (<50 nt EJC immunity zone)",
            clinical_phenotype_tr="NMD'den Kaçan Kırpılmış Protein (<50 nt EJC bölgesi)",
            mutations=({"pos": ptc_escape_pos, "ref": "C", "alt": "T"},),
        ),
        MutationPreset(
            id="brca1_ivs1_acceptor_loss",
            name="IVS1-2 A>G (Acceptor Loss -> Exon 2 Skip)",
            name_tr="IVS1-2 A>G (Akseptör Kaybı -> Ekzon 2 Atlaması)",
            hgvs="c.73-2A>G (Exon 2 Skip)",
            category="exon-skip",
            description=(
                "Mutates the invariant AG 3' acceptor dinucleotide of Intron 1 (AG -> GG), "
                "causing out-of-frame Exon 2 Skipping (-77 nt), a PTC 88 nt upstream of the "
                "final EJC, and NMD Degradation."
            ),
            description_tr=(
                "İntron 1'in değişmez AG 3' akseptör dinükleotidini bozar (AG -> GG); çerçeve "
                "dışı Ekzon 2 atlamasına (-77 nt), son EJC'den 88 nt önce PTC'ye ve NMD'ye yol açar."
            ),
            clinical_phenotype="Pathogenic Splice-Acceptor Exon Skipping (NMD-Triggered)",
            clinical_phenotype_tr="Patojenik Kırpılma-Akseptör Ekzon Atlaması (NMD Tetikli)",
            mutations=({"pos": ivs1_acc_pos, "ref": "A", "alt": "G"},),
        ),
    )

    return GeneModel(
        id="BRCA1",
        symbol="BRCA1",
        name="BRCA1 DNA Repair Associated",
        name_tr="BRCA1 DNA Onarım İlişkili Gen",
        chromosome="chr17q21.31",
        transcript_id="NM_007294.4 (4-exon NMD model)",
        summary=(
            "4-exon hereditary cancer benchmark demonstrating 185delAG-style frameshift NMD, "
            "canonical 3' acceptor loss exon skipping, and the exact 50–55 nt EJC NMD boundary "
            "(81 nt vs. 27 nt upstream of the final exon-exon junction)."
        ),
        summary_tr=(
            "185delAG tipi çerçeve kayması NMD'si, kanonik 3' akseptör kaybıyla ekzon atlaması "
            "ve 50–55 nt EJC NMD sınırını (son ekzon bağlantısından 81 nt ve 27 nt önce) "
            "gösteren 4-ekzonlu kalıtsal kanser modeli."
        ),
        sequence=seq,
        exons=exons,
        cds_start_mrna=len(utr5),
        presets=presets,
    )


GENES: dict[str, GeneModel] = {
    gene.id: gene for gene in (_build_hbb(), _build_dmd(), _build_brca1())
}


def get_gene(gene_id: str) -> GeneModel:
    """Return a curated GeneModel by case-insensitive gene symbol/ID."""
    key = gene_id.strip().upper()
    if key not in GENES:
        available = ", ".join(sorted(GENES))
        raise KeyError(f"Unknown gene '{gene_id}'. Available genes: {available}")
    return GENES[key]


def list_genes() -> list[GeneModel]:
    """Return all curated GeneModel presets in canonical display order."""
    return [GENES["HBB"], GENES["DMD"], GENES["BRCA1"]]
