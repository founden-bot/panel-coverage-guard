# Snakemake rules for panel-coverage-guard v2.4.0 (Apache-2.0)
# Include in your Snakefile: include: "workflows/snakemake/panel_coverage_guard.smk"

rule panel_coverage_guard_audit:
    input:
        study_dir="data/{study}"
    output:
        audit="results/panel_guard/{study}_audit.json",
        masked="results/panel_guard/{study}_data_CNA_verified.txt"
    params:
        genes=config.get("panel_guard_genes", "")
    shell:
        """
        GENES_FLAG=""
        if [ -n "{params.genes}" ]; then GENES_FLAG="--genes {params.genes}"; fi
        panel-coverage-guard {input.study_dir} $GENES_FLAG \
            --fetch-cbioportal-panels \
            --audit-json {output.audit} \
            --out-mask {output.masked}
        """

rule trial_eligibility_guard:
    input:
        case_json="cases/{case_id}.json"
    output:
        verdict="results/trial_guard/{case_id}_trial_guard.json"
    shell:
        "panel-coverage-guard --trial-guard-json {input.case_json} > {output.verdict}"
