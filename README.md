# panel-coverage-guard (v2.1.0)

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
