rule report__qc:
    """Report on the module qc: results, data volume and resources"""
    input:
        module_results(rules.qc, "qc"),
    output:
        pdf=PIPELINE_REPORT / "qc.pdf",
        folder=directory(PIPELINE_REPORT / "qc"),
    log:
        PIPELINE_REPORT / "qc.log",
    benchmark:
        PIPELINE_REPORT / "qc_benchmark.tsv"
    container:
        REPORT_IMAGE
    params:
        script=REPORT_SCRIPT,
        pipeline_folder=config["pipeline_folder"],
        features=config["features-file"],
        sample_file=config["sample-file"],
        project_folder=WD,
        rule_table=lambda wc: report_rule_table("qc"),
        version=version,
        snakemake_version=SNAKEMAKE_VERSION,
    threads: esc("cpus", "report__qc")
    resources:
        runtime=esc("runtime", "report__qc"),
        mem_mb=esc("mem_mb", "report__qc"),
        cpus_per_task=esc("cpus", "report__qc"),
        slurm_partition=esc("partition", "report__qc"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'report__qc')['nvme']}",
        attempt=esc("attempt", "report__qc"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {params.script} module=qc project={params.project_folder} \
            pipeline={params.pipeline_folder} features={params.features} samples={params.sample_file} \
            output={output.pdf} version={params.version} snakemake={params.snakemake_version} \
            rules={params.rule_table:q}
        """
