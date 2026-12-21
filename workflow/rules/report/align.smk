rule report__align:
    """Report on the module align: results, data volume and resources"""
    input:
        module_results(rules.align, "align"),
    output:
        pdf=PIPELINE_REPORT / "align.pdf",
        folder=directory(PIPELINE_REPORT / "align"),
    log:
        PIPELINE_REPORT / "align.log",
    benchmark:
        PIPELINE_REPORT / "align_benchmark.tsv"
    container:
        REPORT_IMAGE
    params:
        script=REPORT_SCRIPT,
        pipeline_folder=config["pipeline_folder"],
        features=config["features-file"],
        sample_file=config["sample-file"],
        project_folder=WD,
        rule_table=lambda wc: report_rule_table("align"),
        version=version,
        snakemake_version=SNAKEMAKE_VERSION,
    threads: esc("cpus", "report__align")
    resources:
        runtime=esc("runtime", "report__align"),
        mem_mb=esc("mem_mb", "report__align"),
        cpus_per_task=esc("cpus", "report__align"),
        slurm_partition=esc("partition", "report__align"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'report__align')['nvme']}",
        attempt=esc("attempt", "report__align"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {params.script} module=align project={params.project_folder} \
            pipeline={params.pipeline_folder} features={params.features} samples={params.sample_file} \
            output={output.pdf} version={params.version} snakemake={params.snakemake_version} \
            rules={params.rule_table:q}
        """
