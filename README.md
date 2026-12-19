# panel-coverage-guard (v2.3.0)

Zero-dependency Apache 2.0 Python CLI and library for auditing and fixing **two silent clinical oncology copy-number blind spots** in cBioPortal and AACR Project GENIE `data_CNA.txt` matrices (DataCite DOI `10.7303/syn79158428`, https://supercell.im/benchmark).

## What It Solves

1. **Blind Spot #1 (Unassayed-Gene Silent Zero-Fill, Program 9):**
   Detects and masks unassayed genes encoded as `0` instead of `NA` across declared `data_gene_panel_<ASSAY>.txt` and `data_gene_panel_matrix.txt` manifests (with automatic HUGO alias safety and one-command `--demo-cbioportal` streaming).
2. **Blind Spot #2 (Assayed-Gene -1 LOH Suppression, Low-Purity Homdel Collapse & Report-Only VAF Recovery, Program 10 M1+M2):**
   - Audits per-panel hemizygous `-1` suppression (`0.00%` on MSK-IMPACT/OrigiMed/VICC/MSK-ACCESS vs `26.42%` in WES/WGS/SNP6 and `12.94%` on DFCI-ONCOPANEL) and purity-stratified `-2` homdel drop-off (`15.85x` pan-cancer, RB1 `73.8x`).
   - Provides `estimate_report_only_purity(sample_muts, exclude_gene=...)` and `classify_vaf_loh_report_only(...)` for zero-BAM, zero-FACETS report-only molecular purity (ROC AUC`<30%` `0.8031` vs `0.7741` visual pathology on `n=38,631` pure-FACETS MSK-IMPACT 50K tumours, rescuing `42.2%` of false pathology`>=30%` biopsies) and leave-one-gene-out (LOOGO) hidden-LOH recovery (`96.55%` PPV on PRAD-P1000; `5.30x` sensitivity gain on non-MSK DFCI-ONCOPANEL; collapses the `50x-194x` DFCI vs MSK/VICC raw two-hit hospital gap in GENIE BPC down to `1.55x-1.97x`).

## Quick Start

```bash
python3 panel_coverage_guard.py --self-test
python3 panel_coverage_guard.py --demo-cbioportal msk_chord_2024 --genes MTAP,RB1,PTEN,AGO2
python3 panel_coverage_guard.py /path/to/study_dir --fetch-cbioportal-panels --audit-json audit.json --out-mask data_CNA_verified.txt
```

## License & Citation

Apache-2.0 (`panel_coverage_guard.py`). Cite as: Supercell Research (2026). *Supercell Open Clinical Oncology Benchmark v1.4*. Sage Bionetworks Synapse. DOI `10.7303/syn79158428`.

### v2.3.0: PDAC KRAS Chr12p Allelic-Imbalance Purity Fix & Clinical Trial Reflex-IHC Triage
- **Non-KRAS-first purity (`m3_non_kras_first`)**: Across 1,614 PDAC tumours in MSK-IMPACT 50K, 20.6% show `VAF(KRAS) > 1.35x` the non-KRAS median VAF due to chr12p gain or mutant-allele LOH. Prioritizing non-KRAS somatic drivers when >=2 mutations are present cuts PDAC purity signed bias by **76.7%** (`+0.0847 -> +0.0197`), raises PDAC `<30%` ROC AUC from `0.8142` to **0.8405** (+0.0983 above visual pathology `0.7422`), and lifts pan-cancer `<30%` ROC AUC (`n = 38,619`) from `0.8031` to **0.8119** (beating visual pathology across **12/12** top solid cancers).
- **Clinical Trial Homdel Loss & Reflex-IHC Efficiency**: Across **56** live recruiting ClinicalTrials.gov biomarker trials (**35** Phase 2/3, **23,266** planned enrollment), **33.5% to 48.9%** of true `MTAP`, `BRCA2`, `PTEN`, `CDKN2A`, `RB1`, and `SMAD4` homozygous deletions are missed at tumour purity `<50%`. The report-only `VAF < 30%` gate achieves Number Needed to Test (NNT) **4.8** for `MTAP` (vs 7.9 untargeted) and **3.5** for `CDKN2A` (vs 5.5 untargeted).

### v2.3.0: Tumour-Only Germline VAF~0.50 & Clonal Haematopoiesis (CHIP) Safety Guards
- **Tumour-Only Private Germline `[0.43, 0.57]` Guard (`tumor_only=True` + automatic low-driver spike guard)**: Across 6 AACR GENIE BPC cohorts (ACT-5276), unmatched tumour-only panels (`DFCI`, `VICC`, `UHN`, plus public `crc_orion_2024`) carry a **6.77x to 13.27x** excess of non-hotspot missense variants in `[0.43, 0.57]` vs matched-normal `MSK-IMPACT` (`4.01%`), spoofing **80.8%** of low-purity DFCI and **78.4%** of low-purity VICC biopsies. `v2.3.0` cuts germline-VUS spoofing by **92.0%** (`43.4% -> 3.5%` on `n = 3,732` true `<30%` tumours), slashes the DFCI/VICC vs MSK low-purity gap by **41.6% / 43.9%**, and lifts DFCI ground-truth `-1` LOOGO sensitivity **+9.54 pp** (`34.5% -> 44.0%`, PPV `43.4%`).
- **Canonical CHIP Gene Exclusion (`DNMT3A`, `TET2`, `ASXL1`, `PPM1D`, `JAK2`, `SF3B1`, `SRSF2`, `U2AF1`, `ZRSR2`, `CBL`, `CHEK2`, `GNB1`, `STAT3`, `MYD88`, `BCOR`, `BCORL1`)**: Covers **59.5%** of blood-confirmed CH patients in `msk_ch_2020` (`n = 24,146`, 29.9% CH overall), cuts empirical CHIP false reassurance on `<30%` tumours by **97.9%** (`38.7% -> 0.8%`), and holds matched-normal `MSK-IMPACT 50K` (`n = 38,524`) pan-cancer `ROC AUC(<30%)` at **0.8252** (**12/12** top solid cancers above visual pathology `0.7740`).
