# panel-coverage-guard (v2.4.0)

[![CI](https://github.com/founden-bot/panel-coverage-guard/actions/workflows/ci.yml/badge.svg)](https://github.com/founden-bot/panel-coverage-guard/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/Synapse_DOI-10.7303%2Fsyn79158428-0b6efd.svg)](https://doi.org/10.7303/syn79158428)

Zero-dependency, `pip`-installable clinical oncology toolkit and CLI for:

1. **Blind Spot #1 (Unassayed-Gene Silent Zero-Fill Audit & Masking):** Detects and converts unassayed targeted-panel CNA `0` entries to `NA` across cBioPortal DataHub and AACR Project GENIE BPC studies (`data_CNA.txt` / `data_cna.txt`), with automatic HUGO alias protection. Validated across **122,848 zero-DUA cBioPortal samples** (4.46M silent zeros, 22 `p < 0.05` survival flips) and **7,402 GENIE BPC patients**.
   Reading a masked survival estimate (20 Dec 2026): `NA` fixes what is measured, but in a survival model it also changes who is compared. In the public cBioPortal rows most shifts came from the untested patients being a different group, not from hidden carriers; in multi-hospital GENIE BPC, stratify by institution first. The three-arm check and its evidence: https://supercell.im/open-benchmark/v1/mask_measurement_vs_selection.json and https://supercell.im/open-benchmark/v1/mask_measurement_vs_selection_bpc.json (`howToRead`).
2. **Blind Spot #2 (Assayed-Gene Hemizygous `-1` Suppression, Report-Only Purity & Tumour-Only/CHIP Guard):** Detects targeted panels that suppress hemizygous `-1` losses to `0.00%` (MSK-IMPACT, VICC, OrigiMed vs 12.94% DFCI-ONCOPANEL / 26.4% WES), estimates report-only mutation-VAF tumour purity (non-KRAS-first with CHIP `DNMT3A/TET2/ASXL1` and tumour-only germline VAF~0.50 filtering; pan-cancer ROC AUC **0.8252** vs **0.7740** visual pathology across 12/12 solid cancers), and recovers hidden two-hit LOH.
3. **Assay-Aware Biomarker Trial Eligibility Guard (v2.4.0):** Prevents false `not_included` exclusions on recruiting biomarker trials (`MTAP`, `BRCA2`, `PTEN`, `CDKN2A`, `RB1`; 56 actively recruiting trials, 23,266 planned patients) when a neutral `0` call stems from an unassayed panel gene, plasma ctDNA (1.63% homdel recall), or low/intermediate tumour purity (<50%), outputting exact reflex-IHC actions and NNT benchmarks.

Interactive zero-PHI web verifier & API: **https://supercell.im/benchmark** (`POST https://supercell.im/api/panel-guard`)

## Installation (zero external dependencies, Python 3.9+)

Install directly from GitHub:

```bash
pip install git+https://github.com/founden-bot/panel-coverage-guard.git
```

Or install the pre-built wheel from the v2.4.0 GitHub Release:

```bash
pip install https://github.com/founden-bot/panel-coverage-guard/releases/download/v2.4.0/panel_coverage_guard-2.4.0-py3-none-any.whl
```

Verify installation:

```bash
panel-coverage-guard --version
panel-coverage-guard --self-test
```

## Quick Start

### 1. Audit and mask a cBioPortal or AACR GENIE study

```bash
panel-coverage-guard /path/to/study_dir \
  --fetch-cbioportal-panels \
  --audit-json audit.json \
  --out-mask data_CNA_verified.txt
```

### 2. Zero-DUA live streaming demo (no local data needed)

```bash
panel-coverage-guard --demo-cbioportal msk_chord_2024 --genes MTAP,RB1,PTEN,AGO2
```

### 3. Assay-aware biomarker trial eligibility guard (CLI or Python API)

```bash
echo '{
  "biomarkerGene": "MTAP",
  "observedCna": "0",
  "panelId": "MSK-IMPACT505",
  "mutations": [{"gene": "KRAS", "vaf": 0.09, "depth": 300}, {"gene": "TP53", "vaf": 0.10, "depth": 250}]
}' | panel-coverage-guard --trial-guard-json -
```

```python
import panel_coverage_guard as pcg

verdict = pcg.assess_biomarker_trial_eligibility(
    biomarker_gene="MTAP",
    observed_cna="0",
    panel_id="MSK-IMPACT468",
)
print(verdict["criterionStatus"], verdict["reflexAction"])
```

## Workflow Integration (Nextflow DSL2 & Snakemake)

Ready-to-include pipeline modules ship inside this repository:
- **Nextflow DSL2:** `workflows/nextflow/panel_coverage_guard.nf` (`PANEL_COVERAGE_GUARD`, `TRIAL_ELIGIBILITY_GUARD`)
- **Snakemake:** `workflows/snakemake/panel_coverage_guard.smk`

## Upstream Ecosystem Contributions

- `cBioPortal/cbioportal-core#244`, pull request `cBioPortal/cbioportal-core#245` (its diff in `upstream/cbioportal-core-cna-unassayed-zero-warning.patch`)
- `waldronlab/cBioPortalData#109`, pull request `waldronlab/cBioPortalData#110` (its `R/maskUnassayedCNA.R` in `upstream/bioconductor-cBioPortalData-maskUnassayedCNA.R`, its tests in `upstream/test_maskUnassayedCNA.R`)
- `MSKCC-Epi-Bio/gnomeR#357`, pull request `MSKCC-Epi-Bio/gnomeR#358` (CNA `-1` asymmetry & `high_level_cna_only = TRUE` dead `cna2` assignment fix)

## Citation & Standards Identifiers

- **Synapse DataCite DOI:** `10.7303/syn79158428`
- **ELIXIR bio.tools:** `biotools:supercell_oncology_benchmark`
- **FAIRsharing:** `FAIRsharing:9544`
- **License:** Apache-2.0

### Air-Gapped Clinical Containers & Workflow Modules
- **Docker / Apptainer:** `docker build -t panel-coverage-guard:2.4.0 . && docker run --rm panel-coverage-guard:2.4.0 --self-test`
- **Nextflow DSL2 / Snakemake / Bioconda:** Ready-to-use modules and pinned `meta.yaml` recipe in `workflows/` (see `workflows/README.md`).

## Program 11 Milestone 1 Clinical Validation & Upstream Integrations

- **Live Recruiting Biomarker Trial Assay Guard (`ClinicalTrials.gov v2`, n=98 trials, 38,991 planned patients across `MTAP`, `BRCA2`, `PTEN`, `CDKN2A`, `RB1`):** **294/294 (100.0%)** reflex-IHC recovery across unassayed-panel, low-purity (<30% + CHIP), and plasma ctDNA blind spots with **0/98 (0.0%)** high-purity diploid false promotions.
- **Criterion-Level Trial Eligibility Precision (`TREC Clinical Trials` & `TrialGPT`, `doi:10.1038/s41467-024-53081-z`):** Lifted 100%-judged TrialGPT 9-cancer human-physician P@10 from `0.2667` to **0.6444** (`NDCG@10` `0.7263`) and held-out TREC CT 2023 condensed cP@10' from `0.64` to **0.72** (`6/50` cross-family blind exclusions, 0 forced).
- **Upstream Open-Source PRs:** `MSKCC-Epi-Bio/gnomeR#358` (fixes verified `high_level_cna_only = TRUE` dead assignment in `.cna_gene_binary()` referencing `#357`), with `waldronlab/cBioPortalData` (`#109`) and `cBioPortal/cbioportal-core` (`#244`) patch branches ready.
- **Standards Registries:** DataCite DOI `10.7303/syn79158428`, ELIXIR `biotools:supercell_oncology_benchmark` (v1.6.0), `FAIRsharing:9544` (`SC-OCB`), and live zero-PHI verifier at `https://supercell.im/benchmark#interactive-guard`.
