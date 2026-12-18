# panel-coverage-guard

**Zero-dependency Apache 2.0 Python CLI and library for detecting and NA-masking silent unassayed CNA zero-fills in cBioPortal and AACR Project GENIE BPC studies.**

- **Permanent Archive & Technical Preprint PDF v1.3**: [DataCite DOI 10.7303/syn79158428](https://doi.org/10.7303/syn79158428) (Sage Bionetworks Synapse `syn79158428`)
- **Open Clinical Oncology Benchmark v1.3**: [supercell.im/benchmark](https://supercell.im/benchmark)
- **Registries**: ELIXIR bio.tools (`biotools:supercell_oncology_benchmark`) | FAIRsharing (`FAIRsharing:9544`)
- **Dependencies**: None (Python 3.9+ standard library only)
- **Privacy / DUA Governance**: Outputs strictly aggregate-only JSON reports (zero sample or patient IDs)

## Why This Matters (7,402-Patient AACR GENIE BPC Audit)

In multi-panel targeted sequencing releases formatted for cBioPortal (`data_CNA.txt`), genes omitted from an earlier or smaller hospital assay (`data_gene_panel_<SEQ_ASSAY_ID>.txt`) are frequently encoded as `0` rather than `NA`, making unassayed tumours indistinguishable from measured diploid (`0`) controls.

Across all **7,402 patients** in all 6 approved AACR Project GENIE BPC Public cohorts (MSK `n=3,498`; non-MSK DFCI/VICC/UHN `n=3,904`; 75 CNA biomarkers audited strictly against official `data_gene_panel_*.txt` manifests; Supercell Program 9 M1, verdict: **SUPPORTED**):

- **86.2% of `MTAP` CNA zeros (5,482 of 6,359)**, **71.9% of `ZNF703` zeros**, **58.3% of `KLLN` zeros**, and **46.9% of `AGO2` zeros** are silent unassayed zero-fills.
- **19 of 49 eligible OS contrasts (38.8%, 17 independent loci, 4 pure p<0.05 flips)** shift their Cox overall-survival hazard ratio by `>=10%` or flip `p<0.05` significance from **pure panel masking alone** (identical unstratified left-truncated Cox PH model, `Model V0` vs `Model N`).
- **2 p<0.05 significance flips persist inside a single hospital even after institution + stage stratification** (`Model V` vs `Model N_inst`), driven by assay-era collider confounding (`201/226` silent-zero strata confounded with sequencing calendar year at `p<1e-4`, up to 2.75-year gap):

| Cohort / Marker | n Alt | False-0 Share | Naive HR (p) | Pure-Mask HR (p) | Pure Shift | Full-Adj HR (p) | Clinical Effect |
|---|---:|---:|---|---|---:|---|---|
| BrCa `AGO2` amp | 27 | 42.4% | 1.53 (0.144) | 2.34 (0.007) | +53.4% | 2.44 (0.006) | Rescued inside MSK (IMPACT468 vs 410/341) |
| PANC `MTAP` homdel | 29 | 86.1% | 1.53 (0.037) | 1.23 (0.366) | -19.7% | 0.94 (0.797) | False-positive erased |
| BLADDER `MTAP` homdel | 20 | 90.3% | 1.71 (0.052) | 1.37 (0.341) | -19.7% | 1.56 (0.199) | False-positive erased inside DFCI (ONCOPANEL-3 vs 1/2) |
| Prostate `KLLN` homdel | 20 | 59.9% | 7.05 (9.4e-11) | 4.23 (3.5e-05) | -40.0% | 5.23 (6.1e-05) | Spurious 40% HR inflation corrected |
| BrCa `WHSC1L1` amp | 55 | 64.7% | 0.61 (0.071) | 0.83 (0.526) | +36.2% | 0.76 (0.348) | Spurious protective signal erased |
| BLADDER `FGF3` amp | 44 | 45.9% | 1.53 (0.034) | 1.50 (0.053) | -2.1% | 1.36 (0.172) | Borderline false-positive erased |
| BrCa `IKZF3` amp | 39 | 48.0% | 0.62 (0.042) | 0.62 (0.055) | +1.4% | 0.71 (0.168) | Borderline false-protective erased |
| NSCLC `RICTOR` amp | 20 | 27.2% | 2.31 (9.8e-04) | 2.42 (5.2e-04) | +5.0% | 1.55 (0.106) | Full-adj p-flip |

### Why cBioPortal Importer Validation Misses This Today

Direct inspection of `cBioPortal/cbioportal-core` (`scripts/importer/validateData.py`, `CNADiscreteValidator.checkValue()` lines 1219-1245 and `validate_data_relations()` lines 5230-5318) confirms that discrete CNA values (`-2`, `-1`, `0`, `1`, `2`, `NA`) and `GENE_PANEL_MATRIX` / `data_gene_panel_*.txt` manifests are validated independently with no cross-check detecting unassayed genes encoded as `0`.

## Quick Start

```bash
# 1. Verify installation with built-in synthetic self-test
python3 panel_coverage_guard.py --self-test

# 2. Audit a cBioPortal or AACR GENIE study directory and emit a panel-verified CNA matrix
python3 panel_coverage_guard.py /path/to/cbioportal_study_dir \
    --genes MTAP,CDKN2A,AGO2,KLLN,FGF3,BRCA1,PTEN,RB1 \
    --audit-json coverage_audit.json \
    --out-mask data_CNA_verified.txt
```

### Inputs Expected in `study_dir`
- `data_CNA.txt` (discrete CNA matrix with `Hugo_Symbol` in column 0 and `SAMPLE_ID` columns)
- `data_clinical_sample.txt` (mapping `SAMPLE_ID` -> `SEQ_ASSAY_ID`)
- `data_gene_panel_<SEQ_ASSAY_ID>.txt` (official panel gene manifests containing `gene_list:`)
- `genomic_information.txt` (optional; computes exact non-overlapping exonic coding territory in Mb per assay to flag `<0.8 Mb` panels where TMB is invalid)

### Outputs
- `--audit-json`: Strictly aggregate-only JSON summary per gene (`assayedAltered`, `assayedHomdel`, `assayedAmp`, `measuredDiploidZero`, `silentZeroFill`, `explicitNa`, `falseZeroShareOfAllZerosPct`, `wtControlInflationPct`, `naiveAlterationPrevalencePct`, `verifiedAlterationPrevalencePct`). Contains zero sample or patient identifiers.
- `--out-mask`: Drop-in replacement `data_CNA_verified.txt` with every unassayed `0` masked to `NA` while preserving all assayed diploid `0` and altered calls verbatim.

## Running Tests

```bash
python3 panel_coverage_guard.py --self-test
python3 -m unittest discover -s tests -v
```

## AACR Project GENIE Citation & Governance (ACT-5276)

AACR Project GENIE Consortium. *Cancer Discov.* 2017;7(8):818-831 (`doi:10.1158/2159-8290.CD-17-0151`). Biopharma Collaborative (BPC) Public cohorts (`syn27056172`: NSCLC 2.0-public, CRC 2.0-public, BrCa 1.0-public, Prostate 1.0-public, PANC 1.0-public, BLADDER 1.0-public). This repository contains zero patient-level data or GENIE patient identifiers. The authors acknowledge the American Association for Cancer Research and its financial and material support in the development of the AACR Project GENIE registry, as well as members of the consortium for their commitment to data sharing. Interpretations are the responsibility of study authors.

## License

Apache License 2.0 (`LICENSE`).
