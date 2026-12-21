rule differential__edger__test:
    """Test all comparisons with one model of all samples"""
    input:
        counts=GENE_COUNTS if COUNTS_FOR_TESTS == "featurecounts" else TABLES / "salmon_gene_counts.tsv",
        design=DESIGN_FILE,
    output:
        tables=[EDGER / "genes" / f"{contrast}.tsv" for contrast in CONTRASTS],
        summary=EDGER / "summary.tsv",
        dispersions=EDGER / "dispersions.tsv",
    log:
        EDGER / "edger.log",
    benchmark:
        EDGER / "benchmark/edger.tsv"
    container:
        docker["edger"]
    params:
        script_folder=SCRIPT_FOLDER,
        folder=EDGER,
        formula=params["differential"]["edger"]["formula"],
        numbers=params["differential"]["edger"]["numbers"] or "-",
        min_count=params["differential"]["edger"]["min_count"],
        fdr=params["differential"]["edger"]["fdr"],
        fold_change=params["differential"]["edger"]["fold_change"],
        contrasts=[f"{name}={','.join(parts)}" for name, parts in CONTRASTS.items()],
    threads: esc("cpus", "differential__edger__test")
    resources:
        runtime=esc("runtime", "differential__edger__test"),
        mem_mb=esc("mem_mb", "differential__edger__test"),
        cpus_per_task=esc("cpus", "differential__edger__test"),
        slurm_partition=esc("partition", "differential__edger__test"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'differential__edger__test')['nvme']}",
        attempt=esc("attempt", "differential__edger__test"),
    shell:
        """
        exec > {log} 2>&1
        debug "formula={params.formula} contrasts={params.contrasts}"
        Rscript --vanilla {params.script_folder}/R/differential_expression.R {input.counts} {input.design} {params.folder} "{params.formula}" "{params.numbers}" \
            {params.min_count} {params.fdr} {params.fold_change} {params.contrasts:q}
        """


rule differential__edger:
    """The genes that differ, for each comparison of params.yaml"""
    input:
        contrasts_or_stop,
        [EDGER / "summary.tsv"] if CONTRASTS else [],
