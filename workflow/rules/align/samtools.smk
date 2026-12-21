rule align__samtools__sort:
    """Sort the alignments of one sample by position"""
    input:
        rules.align__star__map.output.bam,
    output:
        SAMPLE_BAM,
    log:
        BAMS / "{sample_id}.log",
    benchmark:
        BAMS / "benchmark/{sample_id}.tsv"
    container:
        docker["samtools"]
    threads: esc("cpus", "align__samtools__sort")
    resources:
        runtime=esc("runtime", "align__samtools__sort"),
        mem_mb=esc("mem_mb", "align__samtools__sort"),
        cpus_per_task=esc("cpus", "align__samtools__sort"),
        slurm_partition=esc("partition", "align__samtools__sort"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__samtools__sort')['nvme']}",
        attempt=esc("attempt", "align__samtools__sort"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "sample={wildcards.sample_id} threads={threads} mem_mb={resources.mem_mb}"

        # Files of an earlier attempt that was killed
        rm -f {output}.part.*
        samtools sort -@ {threads} -m $(({resources.mem_mb} * 6 / 10 / {threads}))M -T {output}.part -o {output} {input}

        mv "$try_log" {log}
        """


rule align__samtools__stats:
    """Numbers of the alignments of one sample"""
    input:
        bam=SAMPLE_BAM,
        bai=SAMPLE_BAI,
    output:
        stats=BAMS / "{sample_id}.stats.txt",
        contigs=BAMS / "{sample_id}.idxstats.tsv",
    log:
        BAMS / "{sample_id}.stats.log",
    benchmark:
        BAMS / "benchmark/{sample_id}.stats.tsv"
    container:
        docker["samtools"]
    threads: esc("cpus", "align__samtools__stats")
    resources:
        runtime=esc("runtime", "align__samtools__stats"),
        mem_mb=esc("mem_mb", "align__samtools__stats"),
        cpus_per_task=esc("cpus", "align__samtools__stats"),
        slurm_partition=esc("partition", "align__samtools__stats"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__samtools__stats')['nvme']}",
        attempt=esc("attempt", "align__samtools__stats"),
    shell:
        """
        exec > {log} 2>&1
        samtools stats -@ {threads} {input.bam} > {output.stats}
        samtools idxstats {input.bam} > {output.contigs}
        """


rule align__samtools:
    """The sorted alignments of all samples, with their indexes and numbers"""
    input:
        [
            BAMS / f"{sample_id}.{ending}"
            for sample_id in SAMPLES
            for ending in ("bam", "bam.bai", "stats.txt", "idxstats.tsv")
        ],
