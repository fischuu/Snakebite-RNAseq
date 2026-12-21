rule qc__expression__compare:
    """Compare the samples by the expression of their genes: distances, main axes, and samples that stand apart"""
    input:
        GENE_COUNTS,
    output:
        logcpm=EXPRESSION / "logcpm.tsv",
        samples=EXPRESSION / "samples.tsv",
        pca=EXPRESSION / "pca.tsv",
        variance=EXPRESSION / "pca_variance.tsv",
        ics=EXPRESSION / "ics.tsv",
        correlation=EXPRESSION / "correlation.tsv",
    log:
        EXPRESSION / "expression.log",
    benchmark:
        EXPRESSION / "benchmark/expression.tsv"
    container:
        docker["edger"]
    params:
        script_folder=SCRIPT_FOLDER,
        folder=EXPRESSION,
        genes=params["qc"]["expression"]["genes"],
        components=params["qc"]["expression"]["ics_components"],
    threads: esc("cpus", "qc__expression__compare")
    resources:
        runtime=esc("runtime", "qc__expression__compare"),
        mem_mb=esc("mem_mb", "qc__expression__compare"),
        cpus_per_task=esc("cpus", "qc__expression__compare"),
        slurm_partition=esc("partition", "qc__expression__compare"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'qc__expression__compare')['nvme']}",
        attempt=esc("attempt", "qc__expression__compare"),
    shell:
        """
        exec > {log} 2>&1
        debug "genes={params.genes} components={params.components}"
        Rscript --vanilla {params.script_folder}/R/compare_samples.R {input} {params.folder} {params.genes} {params.components}
        """


rule qc__expression:
    """How similar the samples are"""
    input:
        rules.qc__expression__compare.output,
