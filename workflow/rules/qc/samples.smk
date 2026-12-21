rule qc__samples__table:
    """One line for each sample with its main numbers, and which of them are beyond a limit"""
    input:
        fastp=[FASTP / f"{sample_id}.{library_id}_fastp.json" for sample_id, library_id in SAMPLE_LIBRARY],
        contaminants=rules.preprocess__bowtie2.input,
        star=[STAR / f"{sample_id}.Log.final.out" for sample_id in SAMPLES],
        strandedness=[STRANDEDNESS / f"{sample_id}.tsv" for sample_id in SAMPLES],
        metrics=[RNASEQ_METRICS / f"{sample_id}.rnaseq_metrics.txt" for sample_id in SAMPLES],
        duplicates=[DUPLICATES / f"{sample_id}.duplicates.txt" for sample_id in SAMPLES],
        summaries=[FEATURECOUNTS / f"{sample_id}.tsv.summary" for sample_id in SAMPLES],
        salmon=[SALMON / f"{sample_id}/aux_info/meta_info.json" for sample_id in SAMPLES],
        counts=GENE_COUNTS,
        outliers=rules.qc__expression__compare.output.samples,
        sheet=config["sample-file"],
    output:
        QC_SAMPLES / "samples.tsv",
    log:
        QC_SAMPLES / "samples.log",
    benchmark:
        QC_SAMPLES / "benchmark/samples.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
        limits=lambda wildcards: " ".join(f"{name}={value}" for name, value in params["qc"]["samples"].items()),
        contaminants=CONTAMINANTS,
    threads: esc("cpus", "qc__samples__table")
    resources:
        runtime=esc("runtime", "qc__samples__table"),
        mem_mb=esc("mem_mb", "qc__samples__table"),
        cpus_per_task=esc("cpus", "qc__samples__table"),
        slurm_partition=esc("partition", "qc__samples__table"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'qc__samples__table')['nvme']}",
        attempt=esc("attempt", "qc__samples__table"),
    shell:
        """
        exec > {log} 2>&1
        debug "limits={params.limits}"
        python3 {params.script_folder}/sample_table.py --sheet {input.sheet} --results results --output {output} \
            --limits {params.limits} --contaminants {params.contaminants}
        """


rule qc__samples:
    """The table of all samples"""
    input:
        rules.qc__samples__table.output,
