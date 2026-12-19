// Nextflow DSL2 module for panel-coverage-guard v2.4.0 (Apache-2.0)
// Usage: include { PANEL_COVERAGE_GUARD; TRIAL_ELIGIBILITY_GUARD } from './workflows/nextflow/panel_coverage_guard.nf'

process PANEL_COVERAGE_GUARD {
    tag "${study_id}"
    publishDir "${params.outdir}/panel_coverage_guard", mode: 'copy'

    input:
    tuple val(study_id), path(study_dir)
    val genes_csv

    output:
    tuple val(study_id), path("${study_id}_audit.json"), path("${study_id}_data_CNA_verified.txt"), emit: verified

    script:
    def genes_arg = genes_csv ? "--genes ${genes_csv}" : ""
    """
    panel-coverage-guard ${study_dir} \
        ${genes_arg} \
        --fetch-cbioportal-panels \
        --audit-json ${study_id}_audit.json \
        --out-mask ${study_id}_data_CNA_verified.txt
    """
}

process TRIAL_ELIGIBILITY_GUARD {
    tag "${case_id}"
    publishDir "${params.outdir}/trial_guard", mode: 'copy'

    input:
    tuple val(case_id), path(case_json)

    output:
    tuple val(case_id), path("${case_id}_trial_guard.json"), emit: verdict

    script:
    """
    panel-coverage-guard --trial-guard-json ${case_json} > ${case_id}_trial_guard.json
    """
}
