# Clinical Pipeline Integrations (`panel-coverage-guard` v2.4.0)

Drop-in, zero-dependency, air-gapped wrappers for hospital oncology pipelines.

## 1. Docker / Singularity / Apptainer (Air-Gapped Clinical Compute)
```bash
docker build -t panel-coverage-guard:2.4.0 .
docker run --rm panel-coverage-guard:2.4.0 --self-test
docker run --rm -v "$PWD/study:/data" panel-coverage-guard:2.4.0 /data \
  --audit-json /data/audit.json --out-mask /data/data_CNA_verified.txt
```
Convert for HPC / hospital Singularity/Apptainer:
```bash
apptainer build panel-coverage-guard_2.4.0.sif docker-daemon://panel-coverage-guard:2.4.0
apptainer exec panel-coverage-guard_2.4.0.sif panel-coverage-guard --self-test
```

## 2. Nextflow DSL2
Include `workflows/nextflow/panel_coverage_guard.nf` in your somatic CNA/trial-matching pipeline to mask unassayed silent zeros (`Blind Spot #1`) and flag `-1` LOH suppression / `<30%` purity homdel collapse (`Blind Spot #2`) before downstream prevalence or clinical trial matching.

## 3. Snakemake
Include `workflows/snakemake/panel_coverage_guard.smk` to generate verified `data_CNA_verified.txt` and structured `audit.json` artifacts automatically per study directory.

## 4. Bioconda Recipe
`workflows/bioconda/meta.yaml` pins the official GitHub Release `v2.4.0` sdist (`SHA-256: c735b7380d053dd969278afbc778dabeaa0143646a978be391aa178020cb86c9`), `noarch: python`, with `--version` and `--self-test` recipe checks.
