rule align__star__map:
    """Map all libraries of one sample to the genome, across splice junctions"""
    input:
        index=rules.reference__star__index.output,
        forward_=clean_reads_of_sample(1),
        reverse_=clean_reads_of_sample(2),
    output:
        bam=temp(STAR / "{sample_id}.unsorted.bam"),
        stats=STAR / "{sample_id}.Log.final.out",
        junctions=STAR / "{sample_id}.SJ.out.tab",
        counts=STAR / "{sample_id}.ReadsPerGene.out.tab",
    log:
        STAR / "{sample_id}.log",
    benchmark:
        STAR / "benchmark/{sample_id}.tsv"
    container:
        docker["star"]
    params:
        forward_=lambda wildcards, input: ",".join(input.forward_),
        reverse_=lambda wildcards, input: ",".join(input.reverse_),
        read_groups=read_groups,
        splicing=splicing_options(params["align"]["star"]),
        places=params["align"]["star"]["places"],
        mismatches=params["align"]["star"]["mismatches"],
        extra=params["align"]["star"]["extra"],
    threads: esc("cpus", "align__star__map")
    resources:
        runtime=esc("runtime", "align__star__map"),
        mem_mb=esc("mem_mb", "align__star__map"),
        cpus_per_task=esc("cpus", "align__star__map"),
        slurm_partition=esc("partition", "align__star__map"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__star__map')['nvme']}",
        attempt=esc("attempt", "align__star__map"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "sample={wildcards.sample_id} threads={threads} splicing={params.splicing} extra={params.extra}"

        # Next to the results, as the temporary files can be larger than $TMPDIR
        work={output.bam}.tmp
        rm -rf "$work"
        mkdir -p "$work"

        STAR --runThreadN {threads} \
            --genomeDir {input.index} \
            --readFilesIn {params.forward_} {params.reverse_} \
            --readFilesCommand gzip -dc \
            --outSAMattrRGline {params.read_groups} \
            {params.splicing} \
            --outFilterMultimapNmax {params.places} \
            --outFilterMismatchNmax 999 \
            --outFilterMismatchNoverReadLmax {params.mismatches} \
            --alignSJoverhangMin 8 \
            --alignSJDBoverhangMin 1 \
            --quantMode GeneCounts \
            --outSAMtype BAM Unsorted \
            --outSAMunmapped Within \
            --outSAMattributes NH HI AS NM MD \
            --outTmpDir "$work/star" \
            --outFileNamePrefix "$work/" \
            {params.extra}

        mv "$work/Aligned.out.bam" {output.bam}
        mv "$work/Log.final.out" {output.stats}
        mv "$work/SJ.out.tab" {output.junctions}
        mv "$work/ReadsPerGene.out.tab" {output.counts}
        rm -rf "$work"

        mv "$try_log" {log}
        """


rule align__star:
    """STAR's numbers for all samples"""
    input:
        [
            STAR / f"{sample_id}.{ending}"
            for sample_id in SAMPLES
            for ending in ("Log.final.out", "SJ.out.tab", "ReadsPerGene.out.tab")
        ],
