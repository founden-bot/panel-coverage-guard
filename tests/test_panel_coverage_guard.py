import json
import os
import tempfile
import unittest

import panel_coverage_guard as pcg


class TestPanelCoverageGuard(unittest.TestCase):
    def _make_study(self, td: str) -> None:
        with open(os.path.join(td, "data_clinical_sample.txt"), "w") as f:
            f.write(
                "#Sample Identifier\tAssay\n"
                "SAMPLE_ID\tSEQ_ASSAY_ID\n"
                "SYN_S1\tMOCK_IMPACT468\n"
                "SYN_S2\tMOCK_IMPACT468\n"
                "SYN_S3\tMOCK_IMPACT341\n"
                "SYN_S4\tMOCK_ONCOPANEL1\n"
                "SYN_S5\tMOCK_SMALL48\n"
            )
        with open(os.path.join(td, "data_gene_panel_MOCK_IMPACT468.txt"), "w") as f:
            f.write("stable_id: MOCK_IMPACT468\ngene_list:\tMTAP\tAGO2\tCDKN2A\tERBB2\n")
        with open(os.path.join(td, "data_gene_panel_MOCK_IMPACT341.txt"), "w") as f:
            f.write("stable_id: MOCK_IMPACT341\ngene_list:\tCDKN2A\tERBB2\n")
        with open(os.path.join(td, "data_gene_panel_MOCK_ONCOPANEL1.txt"), "w") as f:
            f.write("stable_id: MOCK_ONCOPANEL1\ngene_list:\tCDKN2A\tERBB2\n")
        with open(os.path.join(td, "data_gene_panel_MOCK_SMALL48.txt"), "w") as f:
            f.write("stable_id: MOCK_SMALL48\ngene_list:\tERBB2\n")
        with open(os.path.join(td, "genomic_information.txt"), "w") as f:
            f.write(
                "Chromosome\tStart_Position\tEnd_Position\tSEQ_ASSAY_ID\tFeature_Type\tincludeInPanel\n"
                "1\t1\t1200000\tMOCK_IMPACT468\texon\tTRUE\n"
                "1\t1\t950000\tMOCK_IMPACT341\texon\tTRUE\n"
                "1\t1\t1100000\tMOCK_ONCOPANEL1\texon\tTRUE\n"
                "1\t1\t150000\tMOCK_SMALL48\texon\tTRUE\n"
            )
        with open(os.path.join(td, "data_CNA.txt"), "w") as f:
            # SYN_S5 is absent from data_CNA.txt (tests cnaMatrixAbsentSamples)
            f.write("Hugo_Symbol\tSYN_S1\tSYN_S2\tSYN_S3\tSYN_S4\n")
            f.write("MTAP\t-2\t0\t0\t0\n")
            f.write("AGO2\t2\t0\t0\tNA\n")
            f.write("CDKN2A\t-2\t0\t-2\t0\n")
            f.write("ERBB2\t0\t0\t0\t0\n")

    def test_masks_silent_zeros_and_preserves_measured_diploid(self):
        with tempfile.TemporaryDirectory() as td:
            self._make_study(td)
            out_mask = os.path.join(td, "data_CNA_verified.txt")
            report = pcg.audit_and_mask_study(td, out_mask_path=out_mask)

            self.assertEqual(report["totalClinicalSamples"], 5)
            self.assertEqual(report["cnaMatrixSamples"], 4)
            self.assertEqual(report["cnaMatrixAbsentSamples"], 1)
            self.assertEqual(report["tmbUndocumentedSmallPanelSamples"], 1)
            self.assertEqual(report["panelsDiscovered"], 4)

            mtap = report["byGene"]["MTAP"]
            self.assertEqual(mtap["assayedHomdel"], 1)
            self.assertEqual(mtap["measuredDiploidZero"], 1)
            self.assertEqual(mtap["silentZeroFill"], 2)
            self.assertAlmostEqual(mtap["falseZeroShareOfAllZerosPct"], 66.67, places=1)
            self.assertAlmostEqual(mtap["naiveAlterationPrevalencePct"], 25.0, places=1)
            self.assertAlmostEqual(mtap["verifiedAlterationPrevalencePct"], 50.0, places=1)

            ago2 = report["byGene"]["AGO2"]
            self.assertEqual(ago2["assayedAmp"], 1)
            self.assertEqual(ago2["measuredDiploidZero"], 1)
            self.assertEqual(ago2["silentZeroFill"], 1)
            self.assertEqual(ago2["explicitNa"], 1)

            cdkn2a = report["byGene"]["CDKN2A"]
            self.assertEqual(cdkn2a["assayedHomdel"], 2)
            self.assertEqual(cdkn2a["measuredDiploidZero"], 2)
            self.assertEqual(cdkn2a["silentZeroFill"], 0)

            with open(out_mask, encoding='utf-8') as fh:
                masked = fh.read().strip().splitlines()
            self.assertEqual(masked[0], "Hugo_Symbol\tSYN_S1\tSYN_S2\tSYN_S3\tSYN_S4")
            self.assertEqual(masked[1], "MTAP\t-2\t0\tNA\tNA")
            self.assertEqual(masked[2], "AGO2\t2\t0\tNA\tNA")
            self.assertEqual(masked[3], "CDKN2A\t-2\t0\t-2\t0")
            self.assertEqual(masked[4], "ERBB2\t0\t0\t0\t0")

    def test_require_empirical_support_mode(self):
        with tempfile.TemporaryDirectory() as td:
            self._make_study(td)
            report = pcg.audit_and_mask_study(td, genes_filter={"ERBB2", "CDKN2A"}, require_empirical_support=True)
            # ERBB2 had zero non-zero calls in this synthetic study -> flagged as unassayed under empirical mode
            self.assertEqual(report["byGene"]["ERBB2"]["silentZeroFill"], 4)
            # CDKN2A had -2 calls on MOCK_IMPACT468 and MOCK_IMPACT341, none on MOCK_ONCOPANEL1
            self.assertEqual(report["byGene"]["CDKN2A"]["measuredDiploidZero"], 1)
            self.assertEqual(report["byGene"]["CDKN2A"]["silentZeroFill"], 1)

    def test_report_contains_zero_sample_ids(self):
        with tempfile.TemporaryDirectory() as td:
            self._make_study(td)
            report = pcg.audit_and_mask_study(td)
            serialized = json.dumps(report)
            for sid in ("SYN_S1", "SYN_S2", "SYN_S3", "SYN_S4", "SYN_S5"):
                self.assertNotIn(sid, serialized)


if __name__ == "__main__":
    unittest.main()
