rule quantify__salmon__quant:
    """Estimate how much there is of each annotated transcript in one sample, from its reads"""
    input:
        index=rules.reference__salmon__index.output,
        forward_=clean_reads_of_sample(1),
        reverse_=clean_reads_of_sample(2),
    output:
        quant=SALMON / "{sample_id}/quant.sf",
        library=SALMON / "{sample_id}/lib_format_counts.json",
        meta=SALMON / "{sample_id}/aux_info/meta_info.json",
    log:
        SALMON / "{sample_id}.log",
    benchmark:
        SALMON / "benchmark/{sample_id}.tsv"
    container:
        docker["salmon"]
    params:
        folder=lambda wildcards: SALMON / wildcards.sample_id,
        library_type=salmon_library_type(STRANDEDNESS_SETTING),
        samplings=params["quantify"]["salmon"]["samplings"],
        extra=params["quantify"]["salmon"]["extra"],
    threads: esc("cpus", "quantify__salmon__quant")
    resources:
        runtime=esc("runtime", "quantify__salmon__quant"),
        mem_mb=esc("mem_mb", "quantify__salmon__quant"),
        cpus_per_task=esc("cpus", "quantify__salmon__quant"),
        slurm_partition=esc("partition", "quantify__salmon__quant"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__salmon__quant')['nvme']}",
        attempt=esc("attempt", "quantify__salmon__quant"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "sample={wildcards.sample_id} library_type={params.library_type} threads={threads} extra={params.extra}"
        salmon quant --threads {threads} --index {input.index} --libType {params.library_type} \
            --mates1 {input.forward_} --mates2 {input.reverse_} \
            --numGibbsSamples {params.samplings} {params.extra} \
            --output {params.folder}

        mv "$try_log" {log}
        """


rule quantify__salmon__import:
    """Add up salmon's transcripts to genes, with a correction for samples that use longer or shorter transcripts of a gene"""
    input:
        quants=[SALMON / f"{sample_id}/quant.sf" for sample_id in SAMPLES],
        transcripts=TRANSCRIPTS_TABLE,
    output:
        counts=TABLES / "salmon_gene_counts.tsv",
        tpm=TABLES / "salmon_gene_tpm.tsv",
        transcript_counts=TABLES / "salmon_transcript_counts.tsv",
        transcript_tpm=TABLES / "salmon_transcript_tpm.tsv",
        rds=TABLES / "salmon_tximport.rds",
    log:
        TABLES / "salmon.log",
    benchmark:
        TABLES / "benchmark/salmon.tsv"
    container:
        docker["tximport"]
    params:
        script_folder=SCRIPT_FOLDER,
        folder=TABLES,
    threads: esc("cpus", "quantify__salmon__import")
    resources:
        runtime=esc("runtime", "quantify__salmon__import"),
        mem_mb=esc("mem_mb", "quantify__salmon__import"),
        cpus_per_task=esc("cpus", "quantify__salmon__import"),
        slurm_partition=esc("partition", "quantify__salmon__import"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__salmon__import')['nvme']}",
        attempt=esc("attempt", "quantify__salmon__import"),
    shell:
        """
        exec > {log} 2>&1
        Rscript --vanilla {params.script_folder}/R/import_salmon.R {input.transcripts} {params.folder}/salmon {input.quants}
        """


rule quantify__salmon:
    """Salmon's estimates of all samples, for transcripts and for genes"""
    input:
        rules.quantify__salmon__import.output,
