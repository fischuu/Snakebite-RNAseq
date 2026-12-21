rule assemble__stringtie__run:
    """Assemble the transcripts of one sample from its alignments, with the annotation as a guide"""
    input:
        bam=SAMPLE_BAM,
        gtf=GENES_GTF,
        strandedness=SAMPLE_STRANDEDNESS,
    output:
        STRINGTIE / "{sample_id}.gtf",
    log:
        STRINGTIE / "{sample_id}.log",
    benchmark:
        STRINGTIE / "benchmark/{sample_id}.tsv"
    container:
        docker["stringtie"]
    params:
        extra=params["assemble"]["stringtie"]["extra"],
    threads: esc("cpus", "assemble__stringtie__run")
    resources:
        runtime=esc("runtime", "assemble__stringtie__run"),
        mem_mb=esc("mem_mb", "assemble__stringtie__run"),
        cpus_per_task=esc("cpus", "assemble__stringtie__run"),
        slurm_partition=esc("partition", "assemble__stringtie__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'assemble__stringtie__run')['nvme']}",
        attempt=esc("attempt", "assemble__stringtie__run"),
    shell:
        """
        exec > {log} 2>&1
        # Empty for a library without strands
        strand=$(awk '$1 == "stringtie" {{print $2}}' {input.strandedness})
        debug "sample={wildcards.sample_id} strand=$strand threads={threads} extra={params.extra}"
        stringtie {input.bam} -G {input.gtf} -o {output} -l {wildcards.sample_id} -p {threads} $strand {params.extra}
        """


rule assemble__stringtie__merge:
    """Join the transcripts of all samples and those of the annotation into one set"""
    input:
        gtfs=[STRINGTIE / f"{sample_id}.gtf" for sample_id in SAMPLES],
        annotation=GENES_GTF,
    output:
        ASSEMBLED_GTF,
    log:
        MERGED / "transcripts.log",
    benchmark:
        MERGED / "benchmark/transcripts.tsv"
    container:
        docker["stringtie"]
    params:
        min_tpm=params["assemble"]["stringtie"]["merge_min_tpm"],
        min_length=params["assemble"]["stringtie"]["merge_min_length"],
        extra=params["assemble"]["stringtie"]["merge_extra"],
    threads: esc("cpus", "assemble__stringtie__merge")
    resources:
        runtime=esc("runtime", "assemble__stringtie__merge"),
        mem_mb=esc("mem_mb", "assemble__stringtie__merge"),
        cpus_per_task=esc("cpus", "assemble__stringtie__merge"),
        slurm_partition=esc("partition", "assemble__stringtie__merge"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'assemble__stringtie__merge')['nvme']}",
        attempt=esc("attempt", "assemble__stringtie__merge"),
    shell:
        """
        exec > {log} 2>&1
        debug "min_tpm={params.min_tpm} min_length={params.min_length} extra={params.extra}"
        # Only -T limits the expression. Without -F 0, StringTie would also ask for an FPKM of 1
        stringtie --merge -G {input.annotation} -o {output} -p {threads} \
            -F 0 -T {params.min_tpm} -m {params.min_length} {params.extra} {input.gtfs}
        """


rule assemble__stringtie:
    """The transcripts of each sample, and the set made from all of them"""
    input:
        [STRINGTIE / f"{sample_id}.gtf" for sample_id in SAMPLES],
        ASSEMBLED_GTF,
