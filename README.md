# panel-coverage-guard (v1.4.0)

**Zero-dependency Apache 2.0 Python CLI and library for detecting and NA-masking silent unassayed CNA zero-fills in public cBioPortal DataHub and AACR Project GENIE BPC studies.**

- **Permanent Archive & Technical Preprint PDF v1.3**: [DataCite DOI 10.7303/syn79158428](https://doi.org/10.7303/syn79158428) (Sage Bionetworks Synapse `syn79158428`)
- **Open Clinical Oncology Benchmark**: [supercell.im/benchmark](https://supercell.im/benchmark)
- **Registries**: ELIXIR bio.tools (`biotools:supercell_oncology_benchmark`) | FAIRsharing (`FAIRsharing:9544`)
- **Dependencies**: None (Python 3.9+ standard library only)
- **Privacy / Governance**: Emits strictly aggregate-only JSON reports (zero sample or patient IDs)

## Reproduce in One Command (Zero DUA, Zero Login, ~4 Seconds)

Reproduce silent unassayed CNA zero-fill directly on public cBioPortal DataHub cohorts (`msk_chord_2024`, `msk_met_2021`, `msk_impact_50k_2026`, or `pdac_msk_2024`) with zero local download:

```bash
python3 panel_coverage_guard.py --demo-cbioportal pdac_msk_2024 --genes MTAP,AGO2,CDKN2A
python3 panel_coverage_guard.py --demo-cbioportal msk_chord_2024 --genes MTAP,AGO2,RTEL1,SETDB1,CDKN2A
```

In `pdac_msk_2024` (*Nature Medicine* 2024, zero-DUA public DataHub), `MTAP` is only on `IMPACT505` (345/2,336 samples), yet all 1,991 unassayed `IMPACT341/410/468` samples are encoded as `0` (`explicitNa: 0`), understating `MTAP` alteration prevalence **nearly 7-fold** (`2.18%` naive vs `14.78%` panel-verified) and flipping `MTAP` homdel OS Cox significance (`p=0.137 -> p=0.0488`).

## Zero-DUA Public cBioPortal DataHub Replication (4 Landmark Cohorts, 107,476 Samples)

Streaming directly from `github.com/cBioPortal/datahub/public` against official `cbioportal.org/api/gene-panels` (`IMPACT341/410/468/505`, HUGO-alias guarded, exact Newton-Raphson Cox PH):

| Public Zero-DUA Cohort | CNA Samples | Silent Zero-Fills (Var. Genes) | Explicit `NA`s | Eligible OS Contrasts | `>=10%` HR Shift or `p<0.05` Flip | Pure `p<0.05` Flips | Stratified `p<0.05` Flips |
|---|---:|---:|---:|---:|---:|---:|---:|
| `msk_chord_2024` (*Nature* 2024, CC BY-NC 4.0) | 25,034 | 987,909 | 0 | 74 | **44 (59.5%)** | **10** | 3 |
| `msk_met_2021` (*Cell* 2022) | 25,775 | 590,130 | 0 | 33 | **21 (63.6%)** | **3** | 3 |
| `msk_impact_50k_2026` (*Cancer Discov.* 2026) | 54,331 | 2,497,143 | 0 | 79 | **55 (69.6%)** | **8** | 8 |
| `pdac_msk_2024` (*Nature Medicine* 2024) | 2,336 | 97,138 | 0 | 4 | **1 (25.0%)** | **1** | 0 |
| **Total Across 4 Zero-DUA Cohorts** | **107,476** | **4,172,320** | **0** | **190** | **121 (63.7%)** | **22 (15 genes)** | **14** |

Selected zero-DUA public `p<0.05` flips (reproducing our GENIE BPC `BrCa AGO2` finding with zero DUA):

| Cohort / Cancer / Marker | n Alt | False-0 Share | Naive HR (p) | Pure-Mask HR (p) | Shift | Note |
|---|---:|---:|---|---|---:|---|
| `msk_met_2021` BrCa `AGO2` amp | 79 | 44.9% | 0.90 (0.598) | **1.69 (0.0118)** | **+88.7%** | Direct zero-DUA replication of GENIE BPC false-negative rescue |
| `msk_met_2021` BrCa `ELF3` amp | 56 | 44.4% | 1.35 (0.150) | **2.41 (3.9e-05)** | **+78.9%** | Survives Primary/Met stratification (`p=0.352 -> 0.0173`) |
| `msk_impact_50k_2026` BrCa `AGO2` amp | 259 | 26.1% | 1.17 (0.144) | **1.53 (1.3e-04)** | **+30.6%** | Survives Primary/Met stratification (`p=0.237 -> 0.0079`) |
| `msk_impact_50k_2026` BrCa `MSI2` amp | 111 | 25.3% | 0.60 (0.019) | **0.76 (0.215)** | **+27.2%** | Spurious protective signal erased |
| `msk_chord_2024` BrCa `RTEL1` amp | 173 | 21.9% | 1.13 (0.318) | **1.41 (0.0071)** | **+24.1%** | False negative rescued (`Nature` 2024 CC BY-NC 4.0) |
| `msk_chord_2024` NSCLC `SETDB1` amp | 33 | 71.8% | 1.60 (0.081) | **1.79 (0.0314)** | **+12.0%** | False negative rescued (IMPACT505 vs 341/410/468) |
| `pdac_msk_2024` PDAC `MTAP` homdel | 48 | 86.8% | 1.33 (0.137) | **1.50 (0.0488)** | **+13.2%** | False negative rescued; prevalence `2.18% -> 14.78%` |

Control-arm collider mechanism: **162 of 190 (85.3%)** zero-DUA control arms show statistically significant OS divergence (`p<0.05`) between silent-zero unassayed panels and assayed diploid controls.

## AACR Project GENIE BPC Replication (7,402 Patients, 6 Multi-Institution Cohorts)

Across all **7,402 patients** in all 6 approved AACR Project GENIE BPC Public cohorts (MSK, DFCI, VICC, UHN; ACT-5276 aggregate-only), **86.2% of `MTAP` CNA zeros (5,482/6,359)** are silent unassayed zero-fills, **19/49 (38.8%)** eligible OS contrasts shift `>=10%` HR or flip `p<0.05` from pure panel masking, and **2 `p<0.05` flips survive hospital + stage stratification** (`BrCa AGO2` amp within MSK, `p=0.079 -> 0.0061`; `BLADDER MTAP` homdel within DFCI, `p=0.0149 -> 0.199`).

### Why cBioPortal Importer Validation Misses This Today

Direct inspection of `cBioPortal/cbioportal-core` (`scripts/importer/validateData.py`, `CNADiscreteValidator.checkValue()` lines 1219-1245 and `validate_data_relations()` lines 5230-5318) confirms that discrete CNA values and `GENE_PANEL_MATRIX` / `data_gene_panel_*.txt` manifests are validated independently with no cross-check warning when unassayed genes are encoded as `0`.

### Cross-Institution Replication (Non-MSK Dana-Farber OncoPanel) & Upstream Patches

Silent unassayed CNA zero-fill is not specific to MSK-IMPACT:
- **Dana-Farber Cancer Institute (`crc_orion_2024`, 0 MSK samples, `DFCI-ONCOPANEL-1/2/3/3.1`)**: 5,900 strict silent zeros across 142 genes (`BARD1`, `CASP8`, `CALR`, etc.) vs 117 explicit `NA`s. Reproduce in one command:
  ```bash
  python3 panel_coverage_guard.py --demo-cbioportal crc_orion_2024 --genes BARD1,CASP8,CALR,KRAS
  ```
- **Hybrid ctDNA + tissue studies (`nsclc_ctdx_msk_2022`, `paired_bladder_2022`, `msk_access_2021`)**: simultaneously write 459,506 explicit `NA`s for off-panel liquid biopsy (`ACCESS129`) alongside 130,258 silent `0`s for off-panel tissue `IMPACT` versions in the exact same `data_cna.txt` files (9-cohort combined 2017-2026 total: **122,848 samples**, **4,460,156 strict silent zeros**).
- **Live `cbioportal.org/api` propagation**: 67/67 (100%) queried off-panel cells across `crc_orion_2024_cna`, `pdac_msk_2024_cna`, and `msk_met_2021_cna` return `"alteration": 0`.
- **Upstream `cBioPortal/cbioportal-core` validator patch (`#244`)**: [`upstream/cbioportal-core-cna-unassayed-zero-warning.patch`](upstream/cbioportal-core-cna-unassayed-zero-warning.patch) (passes 174/174 upstream unit tests; [issue #244](https://github.com/cBioPortal/cbioportal-core/issues/244)).
- **Upstream Bioconductor `cBioPortalData` R helper (`#109`)**: [`upstream/bioconductor-cBioPortalData-maskUnassayedCNA.R`](upstream/bioconductor-cBioPortalData-maskUnassayedCNA.R) + base-R unit suite [`upstream/test_maskUnassayedCNA.R`](upstream/test_maskUnassayedCNA.R) (5/5 passing in R 4.6.1; [issue #109](https://github.com/waldronlab/cBioPortalData/issues/109)).

## Local Usage (cBioPortal DataHub & AACR GENIE BPC)

```bash
# 1. Run built-in synthetic self-test
python3 panel_coverage_guard.py --self-test

# 2. Audit & NA-mask a local cBioPortal DataHub study (auto-reads data_gene_panel_matrix.txt + data_cna.txt)
python3 panel_coverage_guard.py /path/to/msk_chord_2024 \
    --fetch-cbioportal-panels \
    --audit-json coverage_audit.json \
    --out-mask data_cna_verified.txt

# 3. Audit & NA-mask a local AACR GENIE BPC study (auto-reads data_clinical_sample.txt + data_gene_panel_*.txt)
python3 panel_coverage_guard.py /path/to/genie_bpc_cohort \
    --genes MTAP,CDKN2A,AGO2,KLLN,FGF3,BRCA1,PTEN,RB1 \
    --audit-json coverage_audit.json \
    --out-mask data_CNA_verified.txt
```

## Running Tests

```bash
python3 panel_coverage_guard.py --self-test
python3 -m unittest discover -s tests -v
```

## Attribution & License

- **Software License**: Apache License 2.0 (`LICENSE`).
- **MSK-CHORD / MSK-MET / MSK-IMPACT**: Jee et al., *Nature* 2024 (CC BY-NC 4.0); Nguyen et al., *Cell* 2022; Zehir et al., *Nat Med* 2017; public cBioPortal DataHub.
- **AACR Project GENIE (ACT-5276)**: AACR Project GENIE Consortium, *Cancer Discov.* 2017;7(8):818-831 (`doi:10.1158/2159-8290.CD-17-0151`). Strictly aggregate-only reporting; zero patient-level data or GENIE identifiers are included.
