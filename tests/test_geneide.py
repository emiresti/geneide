"""Comprehensive unittest suite for GeneIDE."""

from __future__ import annotations

import io
import json
import unittest
from contextlib import redirect_stdout

from geneide import (
    Mutation,
    compile_transcript,
    diff_compilations,
    get_gene,
    list_genes,
    parse_mutation,
    scan_branch_point,
    scan_splice_critical_snps,
    score_acceptor_3ss,
    score_donor_5ss,
)
from geneide.cli import main as cli_main
from geneide.web.server import handle_api_get, handle_api_post


class TestGeneModelsAndWTCompilation(unittest.TestCase):
    """Verify every curated human gene model compiles cleanly in Wild-Type."""

    def test_all_presets_compile_cleanly_in_wt(self) -> None:
        genes = list_genes()
        self.assertEqual([g.id for g in genes], ["HBB", "DMD", "BRCA1"])
        for gene in genes:
            # Verify canonical GT...AG boundaries for every intron
            for intr in gene.introns():
                intron_seq = gene.sequence[intr["start"] : intr["end"]]
                self.assertTrue(
                    intron_seq.startswith("GT"),
                    f"{gene.id} {intr['name']} must start with GT",
                )
                self.assertTrue(
                    intron_seq.endswith("AG"),
                    f"{gene.id} {intr['name']} must end with AG",
                )

            wt = compile_transcript(gene)
            self.assertFalse(wt.has_splicing_change, f"{gene.id} WT must splice canonically")
            self.assertEqual(wt.skipped_exons, [])
            self.assertEqual(wt.retained_introns, [])
            self.assertEqual(wt.nmd.status, "NORMAL")
            self.assertFalse(wt.nmd.triggers_nmd)
            self.assertFalse(wt.nmd.is_ptc)
            self.assertIsNotNone(wt.stop_codon_mrna)
            self.assertGreater(len(wt.protein), 90)
            self.assertTrue(wt.protein.startswith("M"))
            self.assertNotIn("*", wt.protein)

    def test_hbb_wt_exact_human_protein(self) -> None:
        hbb = get_gene("HBB")
        wt = compile_transcript(hbb)
        self.assertEqual(len(wt.protein), 147)
        self.assertTrue(wt.protein.startswith("MVHLTPEEKSAVTALWGKVNVDEVGGEALGR"))
        self.assertTrue(wt.protein.endswith("ANALAHKYH"))


class TestPWMScoring(unittest.TestCase):
    """Verify 5' Donor, 3' Acceptor, and Branch Point PWM scorers."""

    def test_donor_pwm_distinguishes_canonical_vs_mutant(self) -> None:
        hbb = get_gene("HBB")
        donor_pos = hbb.exons[0].end
        wt_sc = score_donor_5ss(hbb.sequence, donor_pos)
        self.assertTrue(wt_sc.is_canonical_dinucleotide)
        self.assertGreater(wt_sc.score, 6.0)

        mut_seq = hbb.sequence[:donor_pos] + "A" + hbb.sequence[donor_pos + 1 :]
        mut_sc = score_donor_5ss(mut_seq, donor_pos)
        self.assertFalse(mut_sc.is_canonical_dinucleotide)
        self.assertLess(mut_sc.score, 0.0)
        self.assertGreater(wt_sc.score - mut_sc.score, 8.0)

    def test_acceptor_pwm_distinguishes_canonical_vs_mutant(self) -> None:
        brca1 = get_gene("BRCA1")
        acc_pos = brca1.exons[1].start
        wt_sc = score_acceptor_3ss(brca1.sequence, acc_pos)
        self.assertTrue(wt_sc.is_canonical_dinucleotide)
        self.assertGreater(wt_sc.score, 10.0)

        mut_seq = brca1.sequence[: acc_pos - 2] + "G" + brca1.sequence[acc_pos - 1 :]
        mut_sc = score_acceptor_3ss(mut_seq, acc_pos)
        self.assertFalse(mut_sc.is_canonical_dinucleotide)
        self.assertGreater(wt_sc.score - mut_sc.score, 8.0)

    def test_branch_point_scanner_finds_yuray_motif(self) -> None:
        hbb = get_gene("HBB")
        bp = scan_branch_point(
            hbb.sequence, hbb.exons[1].start, min_dist=15, max_dist=45, intron_start=hbb.exons[0].end
        )
        self.assertIsNotNone(bp)
        self.assertEqual(bp.motif, "CACTGAC")
        self.assertGreater(bp.score, 6.0)
        self.assertTrue(15 <= bp.distance_to_acceptor <= 45)


class TestSplicingCompilerAndNMDRule(unittest.TestCase):
    """Verify cryptic splicing, exon skipping, intron retention, and 50-55 nt EJC NMD rule."""

    def test_hbb_ivs1_1_donor_loss_activates_cryptic_donor_and_nmd(self) -> None:
        hbb = get_gene("HBB")
        wt = compile_transcript(hbb)
        preset = hbb.get_preset("ivs1_1_ga")
        mut = compile_transcript(hbb, preset.mutations, wt_baseline=wt)
        diff = diff_compilations(wt, mut)

        self.assertTrue(mut.has_splicing_change)
        self.assertEqual(mut.splice_events[0].kind, "cryptic_donor")
        self.assertEqual(mut.splice_events[0].delta_bases, -16)
        self.assertEqual(mut.nmd.status, "NMD_TRIGGERED")
        self.assertTrue(mut.nmd.triggers_nmd)
        self.assertGreater(mut.nmd.distance_to_last_ejc, 55)
        self.assertIn("Splice-Donor-Loss", diff.consequence)
        self.assertTrue(diff.is_frameshift)

    def test_hbb_ivs1_110_activates_de_novo_cryptic_acceptor_and_nmd(self) -> None:
        hbb = get_gene("HBB")
        wt = compile_transcript(hbb)
        preset = hbb.get_preset("ivs1_110_ga")
        mut = compile_transcript(hbb, preset.mutations, wt_baseline=wt)
        diff = diff_compilations(wt, mut)

        self.assertTrue(mut.has_splicing_change)
        self.assertEqual(mut.splice_events[0].kind, "cryptic_acceptor")
        self.assertEqual(mut.splice_events[0].delta_bases, 19)
        self.assertEqual(mut.nmd.stop_codon, "TAG")
        self.assertEqual(mut.nmd.status, "NMD_TRIGGERED")
        self.assertTrue(mut.nmd.triggers_nmd)
        self.assertIn("Cryptic-Acceptor", diff.consequence)

    def test_dmd_monaco_rule_becker_vs_duchenne_vs_aso_rescue(self) -> None:
        dmd = get_gene("DMD")
        wt = compile_transcript(dmd)

        # Becker: in-frame Exon 2 skip (-66 nt = -22 aa) -> NMD-negative
        bmd = compile_transcript(dmd, dmd.get_preset("bmd_inframe_skip").mutations, wt_baseline=wt)
        bmd_diff = diff_compilations(wt, bmd)
        self.assertEqual(bmd.skipped_exons, [2])
        self.assertEqual(bmd.nmd.status, "NORMAL")
        self.assertFalse(bmd.nmd.triggers_nmd)
        self.assertEqual(bmd_diff.delta_aa, -22)
        self.assertEqual(bmd_diff.consequence, "Exon-Skip")
        self.assertFalse(bmd_diff.is_frameshift)

        # Duchenne: out-of-frame Exon 3 skip (-64 nt) -> PTC >55 nt before EJC -> NMD
        duc = compile_transcript(dmd, dmd.get_preset("dmd_outframe_skip").mutations, wt_baseline=wt)
        duc_diff = diff_compilations(wt, duc)
        self.assertEqual(duc.skipped_exons, [3])
        self.assertEqual(duc.nmd.status, "NMD_TRIGGERED")
        self.assertTrue(duc.nmd.triggers_nmd)
        self.assertGreater(duc.nmd.distance_to_last_ejc, 55)
        self.assertEqual(duc_diff.consequence, "Exon-Skip-NMD")
        self.assertTrue(duc_diff.is_frameshift)

        # ASO Therapy: co-skipping Exon 3 + Exon 4 (-141 nt = -47 aa) restores reading frame!
        aso = compile_transcript(dmd, dmd.get_preset("aso_frame_rescue").mutations, wt_baseline=wt)
        aso_diff = diff_compilations(wt, aso)
        self.assertEqual(aso.skipped_exons, [3, 4])
        self.assertEqual(aso.nmd.status, "NORMAL")
        self.assertFalse(aso.nmd.triggers_nmd)
        self.assertEqual(aso_diff.delta_aa, -47)
        self.assertEqual(aso_diff.consequence, "Exon-Skip")

        # Intron 1 branch-point destruction -> Intron Retention
        ret = compile_transcript(dmd, dmd.get_preset("intron1_bp_retention").mutations, wt_baseline=wt)
        self.assertEqual(ret.retained_introns, [1])
        self.assertEqual(ret.splice_events[0].kind, "intron_retention")

    def test_50_55_nt_ejc_nmd_boundary_rule(self) -> None:
        # 1) HBB Codon 39 (Exon 2, 198 nt upstream of EJC) vs Codon 121 (Exon 3 terminal exon)
        hbb = get_gene("HBB")
        wt_hbb = compile_transcript(hbb)
        c39 = compile_transcript(hbb, hbb.get_preset("codon39_ct").mutations, wt_baseline=wt_hbb)
        c121 = compile_transcript(hbb, hbb.get_preset("codon121_gt").mutations, wt_baseline=wt_hbb)
        self.assertEqual(c39.nmd.status, "NMD_TRIGGERED")
        self.assertTrue(c39.nmd.triggers_nmd)
        self.assertEqual(c121.nmd.status, "NMD_ESCAPE")
        self.assertFalse(c121.nmd.triggers_nmd)
        self.assertTrue(c121.nmd.is_ptc)

        # 2) BRCA1 Penultimate Exon 3: 81 nt (>55) -> NMD_TRIGGERED vs 27 nt (<50) -> NMD_ESCAPE
        brca1 = get_gene("BRCA1")
        wt_b = compile_transcript(brca1)
        nmd_yes = compile_transcript(
            brca1, brca1.get_preset("brca1_ejc_nmd_trigger").mutations, wt_baseline=wt_b
        )
        nmd_no = compile_transcript(
            brca1, brca1.get_preset("brca1_ejc_nmd_escape").mutations, wt_baseline=wt_b
        )
        self.assertEqual(nmd_yes.nmd.status, "NMD_TRIGGERED")
        self.assertEqual(nmd_yes.nmd.distance_to_last_ejc, 81)
        self.assertEqual(nmd_no.nmd.status, "NMD_ESCAPE")
        self.assertEqual(nmd_no.nmd.distance_to_last_ejc, 27)
        self.assertEqual(diff_compilations(wt_b, nmd_yes).consequence, "Nonsense-NMD")
        self.assertEqual(diff_compilations(wt_b, nmd_no).consequence, "Nonsense-Escape")

    def test_brca1_frameshift_and_acceptor_skip(self) -> None:
        brca1 = get_gene("BRCA1")
        wt = compile_transcript(brca1)

        fs = compile_transcript(brca1, brca1.get_preset("brca1_185delag").mutations, wt_baseline=wt)
        fs_diff = diff_compilations(wt, fs)
        self.assertEqual(fs_diff.consequence, "Frameshift-NMD")
        self.assertTrue(fs.nmd.triggers_nmd)

        acc = compile_transcript(
            brca1, brca1.get_preset("brca1_ivs1_acceptor_loss").mutations, wt_baseline=wt
        )
        acc_diff = diff_compilations(wt, acc)
        self.assertEqual(acc.skipped_exons, [2])
        self.assertEqual(acc_diff.consequence, "Exon-Skip-NMD")


class TestDiffAndScanner(unittest.TestCase):
    """Verify proteome Git-Diff classifications, mutation parser, and SNP Scanner."""

    def test_missense_and_synonymous_diff(self) -> None:
        hbb = get_gene("HBB")
        wt = compile_transcript(hbb)

        # HbS Missense (Glu7Val)
        hbs = compile_transcript(hbb, hbb.get_preset("hbs_glu6val").mutations, wt_baseline=wt)
        hbs_diff = diff_compilations(wt, hbs)
        self.assertEqual(hbs_diff.consequence, "Missense")
        self.assertEqual(hbs_diff.protein_hgvs, "p.Glu7Val")
        self.assertIn("-MVHLTPEEKS", hbs_diff.protein_unified_diff)
        self.assertIn("+MVHLTPVEKS", hbs_diff.protein_unified_diff)

        # Synonymous wobble substitution in Exon 1 (codon 2 GTG -> GTA, both Val)
        syn_pos = hbb.cds_start_mrna + 6  # 1-based pos of 3rd base of GTG
        self.assertEqual(hbb.sequence[syn_pos - 1], "G")
        syn = compile_transcript(hbb, [Mutation(syn_pos, "G", "A")], wt_baseline=wt)
        syn_diff = diff_compilations(wt, syn)
        self.assertEqual(syn_diff.consequence, "Synonymous")
        self.assertEqual(syn_diff.protein_hgvs, "p.(=)")

    def test_parse_mutation_formats(self) -> None:
        self.assertEqual(parse_mutation("112G>A"), Mutation(112, "G", "A"))
        self.assertEqual(parse_mutation("86delAG"), Mutation(86, "AG", ""))
        self.assertEqual(parse_mutation("100insATG"), Mutation(100, "", "ATG"))

    def test_splice_critical_snp_scanner_discovers_classic_hbb_mutations(self) -> None:
        hbb = get_gene("HBB")
        report = scan_splice_critical_snps(hbb, mode="splice", top_n=60)
        self.assertGreater(report.variants_evaluated, 400)
        self.assertGreater(report.splice_disrupting_count, 10)
        self.assertEqual(len(report.sensitivity_by_pos), hbb.length)

        found_labels = {hit.label for hit in report.top_hits}
        # IVS1-1 G>A (pos 112) and IVS1-110 G>A (pos 221) must both be discovered automatically!
        self.assertIn("112G>A", found_labels)
        self.assertIn("221G>A", found_labels)


class TestWebAPIRouter(unittest.TestCase):
    """Verify zero-dependency HTTP API routers return 200/400/404 properly."""

    def test_get_endpoints(self) -> None:
        st, body = handle_api_get("/api/health")
        self.assertEqual(st, 200)
        self.assertEqual(body["status"], "ok")

        st, body = handle_api_get("/api/genes")
        self.assertEqual(st, 200)
        self.assertEqual(len(body["genes"]), 3)

        st, _ = handle_api_get("/api/nonexistent")
        self.assertEqual(st, 404)

    def test_post_compile_and_scan_200_and_400(self) -> None:
        st, body = handle_api_post("/api/compile", {"gene": "HBB", "preset": "ivs1_110_ga"})
        self.assertEqual(st, 200)
        self.assertEqual(body["mutant"]["nmd"]["status"], "NMD_TRIGGERED")
        self.assertEqual(body["mutant"]["splice_events"][0]["kind"], "cryptic_acceptor")

        st, body = handle_api_post("/api/scan", {"gene": "BRCA1", "mode": "splice", "top": 10})
        self.assertEqual(st, 200)
        self.assertEqual(len(body["top_hits"]), 10)

        # Error cases -> 400
        st, _ = handle_api_post("/api/compile", {"gene": "UNKNOWN_GENE"})
        self.assertEqual(st, 400)

        st, _ = handle_api_post("/api/compile", {"gene": "HBB", "mutations": ["112C>A"]})
        self.assertEqual(st, 400)

        st, _ = handle_api_post("/api/compile", "not-a-dict")
        self.assertEqual(st, 400)

        st, _ = handle_api_post("/api/scan", {"gene": "HBB", "mode": "invalid"})
        self.assertEqual(st, 400)

        st, _ = handle_api_post("/api/unknown", {})
        self.assertEqual(st, 404)


class TestCLISubcommands(unittest.TestCase):
    """Verify CLI subcommands exit cleanly with code 0 and valid output."""

    def _run_cli(self, argv: list[str]) -> tuple[int, str]:
        buf = io.StringIO()
        with redirect_stdout(buf):
            code = cli_main(argv)
        return code, buf.getvalue()

    def test_cli_compile_mutate_scan(self) -> None:
        code, out = self._run_cli(["compile", "--list-genes"])
        self.assertEqual(code, 0)
        self.assertIn("HBB", out)

        code, out = self._run_cli(["compile", "HBB", "--json"])
        self.assertEqual(code, 0)
        parsed = json.loads(out)
        self.assertEqual(parsed["protein_length"], 147)

        code, out = self._run_cli(["mutate", "HBB", "--preset", "ivs1_1_ga"])
        self.assertEqual(code, 0)
        self.assertIn("NMD_TRIGGERED", out)
        self.assertIn("Proteome Git-Diff", out)

        code, out = self._run_cli(["mutate", "DMD", "--preset", "aso_frame_rescue", "--json"])
        self.assertEqual(code, 0)
        parsed = json.loads(out)
        self.assertEqual(parsed["diff"]["consequence"], "Exon-Skip")
        self.assertEqual(parsed["mutant"]["skipped_exons"], [3, 4])

        code, out = self._run_cli(["scan", "HBB", "--mode", "splice", "--top", "5"])
        self.assertEqual(code, 0)
        self.assertIn("Splice-Critical SNP Scanner", out)


if __name__ == "__main__":
    unittest.main()
