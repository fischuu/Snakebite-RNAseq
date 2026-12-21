rule report__differential:
    """Report on the module differential: results, data volume and resources"""
    input:
        module_results(rules.differential, "differential"),
    output:
        pdf=PIPELINE_REPORT / "differential.pdf",
        folder=directory(PIPELINE_REPORT / "differential"),
    log:
        PIPELINE_REPORT / "differential.log",
    benchmark:
        PIPELINE_REPORT / "differential_benchmark.tsv"
    container:
        REPORT_IMAGE
    params:
        script=REPORT_SCRIPT,
        pipeline_folder=config["pipeline_folder"],
        features=config["features-file"],
        sample_file=config["sample-file"],
        project_folder=WD,
        rule_table=lambda wc: report_rule_table("differential"),
        version=version,
        snakemake_version=SNAKEMAKE_VERSION,
    threads: esc("cpus", "report__differential")
    resources:
        runtime=esc("runtime", "report__differential"),
        mem_mb=esc("mem_mb", "report__differential"),
        cpus_per_task=esc("cpus", "report__differential"),
        slurm_partition=esc("partition", "report__differential"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'report__differential')['nvme']}",
        attempt=esc("attempt", "report__differential"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {params.script} module=differential project={params.project_folder} \
            pipeline={params.pipeline_folder} features={params.features} samples={params.sample_file} \
            output={output.pdf} version={params.version} snakemake={params.snakemake_version} \
            rules={params.rule_table:q}
        """
