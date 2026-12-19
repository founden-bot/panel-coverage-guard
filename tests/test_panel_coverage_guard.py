import json
import os
import tempfile
import unittest

import panel_coverage_guard as pcg


class TestPanelCoverageGuard(unittest.TestCase):
    def _make_genie_study(self, td: str) -> None:
        with open(os.path.join(td, "data_clinical_sample.txt"), "w", encoding="utf-8") as f:
            f.write(
                "#Sample Identifier\tAssay\n"
                "SAMPLE_ID\tSEQ_ASSAY_ID\n"
                "SYN_S1\tMOCK_IMPACT468\n"
                "SYN_S2\tMOCK_IMPACT468\n"
                "SYN_S3\tMOCK_IMPACT341\n"
                "SYN_S4\tMOCK_ONCOPANEL1\n"
                "SYN_S5\tMOCK_SMALL48\n"
            )
        with open(os.path.join(td, "data_gene_panel_MOCK_IMPACT468.txt"), "w", encoding="utf-8") as f:
            f.write("stable_id: MOCK_IMPACT468\ngene_list:\tMTAP\tAGO2\tCDKN2A\tERBB2\tNSD3\n")
        with open(os.path.join(td, "data_gene_panel_MOCK_IMPACT341.txt"), "w", encoding="utf-8") as f:
            f.write("stable_id: MOCK_IMPACT341\ngene_list:\tCDKN2A\tERBB2\n")
        with open(os.path.join(td, "data_gene_panel_MOCK_ONCOPANEL1.txt"), "w", encoding="utf-8") as f:
            f.write("stable_id: MOCK_ONCOPANEL1\ngene_list:\tCDKN2A\tERBB2\n")
        with open(os.path.join(td, "data_gene_panel_MOCK_SMALL48.txt"), "w", encoding="utf-8") as f:
            f.write("stable_id: MOCK_SMALL48\ngene_list:\tERBB2\n")
        with open(os.path.join(td, "genomic_information.txt"), "w", encoding="utf-8") as f:
            f.write(
                "Chromosome\tStart_Position\tEnd_Position\tSEQ_ASSAY_ID\tFeature_Type\tincludeInPanel\n"
                "1\t1\t1200000\tMOCK_IMPACT468\texon\tTRUE\n"
                "1\t1\t950000\tMOCK_IMPACT341\texon\tTRUE\n"
                "1\t1\t1100000\tMOCK_ONCOPANEL1\texon\tTRUE\n"
                "1\t1\t150000\tMOCK_SMALL48\texon\tTRUE\n"
            )
        with open(os.path.join(td, "data_CNA.txt"), "w", encoding="utf-8") as f:
            f.write("Hugo_Symbol\tSYN_S1\tSYN_S2\tSYN_S3\tSYN_S4\n")
            f.write("MTAP\t-2\t0\t0\t0\n")
            f.write("AGO2\t2\t0\t0\tNA\n")
            f.write("CDKN2A\t-2\t0\t-2\t0\n")
            f.write("ERBB2\t0\t0\t0\t0\n")
            f.write("WHSC1L1\t2\t2\t0\t0\n")

    def test_masks_silent_zeros_and_preserves_measured_diploid(self):
        with tempfile.TemporaryDirectory() as td:
            self._make_genie_study(td)
            out_mask = os.path.join(td, "data_CNA_verified.txt")
            report = pcg.audit_and_mask_study(td, out_mask_path=out_mask)

            self.assertEqual(report["totalClinicalSamples"], 5)
            self.assertEqual(report["cnaMatrixSamples"], 4)
            self.assertEqual(report["cnaMatrixAbsentSamples"], 1)
            self.assertEqual(report["tmbUndocumentedSmallPanelSamples"], 1)
            self.assertIn("WHSC1L1", report["hugoAliasGenesSkipped"])
            self.assertNotIn("WHSC1L1", report["byGene"])

            mtap = report["byGene"]["MTAP"]
            self.assertEqual(mtap["assayedHomdel"], 1)
            self.assertEqual(mtap["measuredDiploidZero"], 1)
            self.assertEqual(mtap["silentZeroFill"], 2)
            self.assertAlmostEqual(mtap["falseZeroShareOfAllZerosPct"], 66.67, places=1)
            self.assertAlmostEqual(mtap["naiveAlterationPrevalencePct"], 25.0, places=1)
            self.assertAlmostEqual(mtap["verifiedAlterationPrevalencePct"], 50.0, places=1)

            with open(out_mask, encoding="utf-8") as fh:
                masked = fh.read().strip().splitlines()
            self.assertEqual(masked[1], "MTAP\t-2\t0\tNA\tNA")
            self.assertEqual(masked[2], "AGO2\t2\t0\tNA\tNA")
            self.assertEqual(masked[3], "CDKN2A\t-2\t0\t-2\t0")
            self.assertEqual(masked[5], "WHSC1L1\t2\t2\t0\t0")

    def test_cbioportal_data_gene_panel_matrix_and_lowercase_cna(self):
        with tempfile.TemporaryDirectory() as td:
            with open(os.path.join(td, "data_gene_panel_matrix.txt"), "w", encoding="utf-8") as f:
                f.write("SAMPLE_ID\tmutations\tgistic\nS1\tP505\tP505\nS2\tP468\tP468\n")
            with open(os.path.join(td, "data_gene_panel_P505.txt"), "w", encoding="utf-8") as f:
                f.write("stable_id: P505\ngene_list:\tMTAP\tCDKN2A\n")
            with open(os.path.join(td, "data_gene_panel_P468.txt"), "w", encoding="utf-8") as f:
                f.write("stable_id: P468\ngene_list:\tCDKN2A\n")
            with open(os.path.join(td, "data_cna.txt"), "w", encoding="utf-8") as f:
                f.write("Hugo_Symbol\tS1\tS2\nMTAP\t-2\t0\nCDKN2A\t0\t0\n")

            out_mask = os.path.join(td, "verified.txt")
            report = pcg.audit_and_mask_study(td, out_mask_path=out_mask)
            self.assertEqual(report["panelMappingSource"], "data_gene_panel_matrix.txt")
            self.assertEqual(report["byGene"]["MTAP"]["silentZeroFill"], 1)
            self.assertEqual(report["byGene"]["CDKN2A"]["silentZeroFill"], 0)
            with open(out_mask, encoding="utf-8") as fh:
                lines = fh.read().strip().splitlines()
            self.assertEqual(lines[1], "MTAP\t-2\tNA")

    def test_require_empirical_support_mode(self):
        with tempfile.TemporaryDirectory() as td:
            self._make_genie_study(td)
            report = pcg.audit_and_mask_study(td, genes_filter={"ERBB2", "CDKN2A"}, require_empirical_support=True)
            self.assertEqual(report["byGene"]["ERBB2"]["silentZeroFill"], 4)
            self.assertEqual(report["byGene"]["CDKN2A"]["measuredDiploidZero"], 1)
            self.assertEqual(report["byGene"]["CDKN2A"]["silentZeroFill"], 1)

    def test_report_contains_zero_sample_ids(self):
        with tempfile.TemporaryDirectory() as td:
            self._make_genie_study(td)
            report = pcg.audit_and_mask_study(td)
            serialized = json.dumps(report)
            for sid in ("SYN_S1", "SYN_S2", "SYN_S3", "SYN_S4", "SYN_S5"):
                self.assertNotIn(sid, serialized)



    def test_v240_trial_eligibility_guard_blind_spots_and_controls(self):
        # Blind Spot #1: MTAP unassayed on MSK-IMPACT468 -> assay-blind NEI + reflex IHC
        r1 = pcg.assess_biomarker_trial_eligibility("MTAP", observed_cna="0", panel_id="MSK-IMPACT468")
        self.assertEqual(r1["criterionStatus"], "not_enough_information_assay_blind")
        self.assertEqual(r1["blindSpotReason"], "blind_spot_1_unassayed_gene")
        self.assertTrue(r1["reflexRecommended"])

        # Blind Spot #2a: ctDNA plasma -> assay-blind NEI (98.4% homdel miss)
        r2 = pcg.assess_biomarker_trial_eligibility("BRCA2", observed_cna="0", sample_type="ctDNA plasma")
        self.assertEqual(r2["criterionStatus"], "not_enough_information_assay_blind")
        self.assertEqual(r2["blindSpotReason"], "blind_spot_2_ctdna_homdel_blind")

        # Blind Spot #2b: Low-purity tissue (<30% mutation-VAF purity) with CHIP DNMT3A filter
        r3 = pcg.assess_biomarker_trial_eligibility(
            "PTEN",
            observed_cna="0",
            panel_id="MSK-IMPACT505",
            mutations=[("KRAS", 0.08, 300), ("TP53", 0.09, 250), ("DNMT3A", 0.36, 400)],
        )
        self.assertEqual(r3["criterionStatus"], "not_enough_information_assay_blind")
        self.assertEqual(r3["blindSpotReason"], "blind_spot_2_low_purity_vaf_lt30")
        self.assertLess(r3["effectivePurity"], 0.30)

        # Positive control: confirmed homdel -2 -> included
        r4 = pcg.assess_biomarker_trial_eligibility("MTAP", observed_cna="-2", panel_id="MSK-IMPACT505")
        self.assertEqual(r4["criterionStatus"], "included")
        self.assertEqual(r4["blindSpotReason"], "confirmed_homdel")

        # High-purity assayed diploid control -> genuine not_included (0% false promotion)
        r5 = pcg.assess_biomarker_trial_eligibility(
            "MTAP",
            observed_cna="0",
            panel_id="MSK-IMPACT505",
            mutations=[("PIK3CA", 0.35, 300), ("TP53", 0.34, 250)],
        )
        self.assertEqual(r5["criterionStatus"], "not_included")
        self.assertEqual(r5["blindSpotReason"], "assayed_high_purity_diploid")
        self.assertFalse(r5["reflexRecommended"])


if __name__ == "__main__":
    unittest.main()
