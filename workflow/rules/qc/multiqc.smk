rule qc__multiqc__run:
    """One page with the numbers of all tools for all samples"""
    input:
        rules.reads__fastqc.input,
        rules.preprocess__fastp.input,
        rules.preprocess__clean.input,
        rules.align__star.input,
        [BAMS / f"{sample_id}.stats.txt" for sample_id in SAMPLES],
        rules.qc__gatk.input,
        [FEATURECOUNTS / f"{sample_id}.tsv.summary" for sample_id in SAMPLES],
        [SALMON / f"{sample_id}/aux_info/meta_info.json" for sample_id in SAMPLES],
    output:
        html=MULTIQC / "multiqc_report.html",
        data=directory(MULTIQC / "multiqc_report_data"),
    log:
        MULTIQC / "multiqc.log",
    benchmark:
        MULTIQC / "benchmark/multiqc.tsv"
    container:
        docker["multiqc"]
    params:
        folder=MULTIQC,
        folders=f"{READS} {FASTP} {CLEAN_READS} {STAR} {BAMS} {RNASEQ_METRICS} {DUPLICATES} {FEATURECOUNTS} {SALMON}",
        name=f"Snakebite-RNAseq {version}",
    threads: esc("cpus", "qc__multiqc__run")
    resources:
        runtime=esc("runtime", "qc__multiqc__run"),
        mem_mb=esc("mem_mb", "qc__multiqc__run"),
        cpus_per_task=esc("cpus", "qc__multiqc__run"),
        slurm_partition=esc("partition", "qc__multiqc__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'qc__multiqc__run')['nvme']}",
        attempt=esc("attempt", "qc__multiqc__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "folders={params.folders}"
        # Folders and not files, as the names of some hundred samples would be too long for one command. The mapping to the
        # contaminants isn't in it, as MultiQC would take it for another mapping of the same samples
        multiqc --force --no-version-check --title "{params.name}" --filename multiqc_report.html --outdir {params.folder} \
            --ignore "*.bam" --ignore "*.fq.gz" {params.folders}
        """


rule qc__multiqc:
    """The page with the numbers of all tools"""
    input:
        rules.qc__multiqc__run.output.html,
