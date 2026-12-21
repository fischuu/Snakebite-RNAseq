rule qc__gatk__rnaseq_metrics:
    """Where the bases of one sample are: exons, introns, between genes, ribosomal RNA, and the start or the end of transcripts"""
    input:
        bam=SAMPLE_BAM,
        bai=SAMPLE_BAI,
        refflat=rules.reference__annotation__prepare.output.refflat,
        rrna=rules.reference__annotation__prepare.output.rrna,
        strandedness=SAMPLE_STRANDEDNESS,
    output:
        RNASEQ_METRICS / "{sample_id}.rnaseq_metrics.txt",
    log:
        RNASEQ_METRICS / "{sample_id}.log",
    benchmark:
        RNASEQ_METRICS / "benchmark/{sample_id}.tsv"
    container:
        docker["gatk"]
    threads: esc("cpus", "qc__gatk__rnaseq_metrics")
    resources:
        runtime=esc("runtime", "qc__gatk__rnaseq_metrics"),
        mem_mb=esc("mem_mb", "qc__gatk__rnaseq_metrics"),
        cpus_per_task=esc("cpus", "qc__gatk__rnaseq_metrics"),
        slurm_partition=esc("partition", "qc__gatk__rnaseq_metrics"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'qc__gatk__rnaseq_metrics')['nvme']}",
        attempt=esc("attempt", "qc__gatk__rnaseq_metrics"),
    shell:
        """
        exec > {log} 2>&1
        strand=$(awk '$1 == "picard" {{print $2}}' {input.strandedness})
        debug "sample={wildcards.sample_id} strand=$strand mem_mb={resources.mem_mb}"
        gatk --java-options "-Xmx$(({resources.mem_mb} * 8 / 10))M" CollectRnaSeqMetrics \
            --INPUT {input.bam} --OUTPUT {output} \
            --REF_FLAT {input.refflat} --RIBOSOMAL_INTERVALS {input.rrna} \
            --STRAND_SPECIFICITY "$strand" --VALIDATION_STRINGENCY LENIENT --TMP_DIR "${{TMPDIR:-/tmp}}"
        """


rule qc__gatk__duplicates:
    """How many read pairs of one sample are copies of others

    Only the number is of interest. In RNA, many pairs of a strongly expressed gene start and end at the same places by
    chance, so removing duplicates would remove expression.
    """
    input:
        bam=SAMPLE_BAM,
        bai=SAMPLE_BAI,
    output:
        DUPLICATES / "{sample_id}.duplicates.txt",
    log:
        DUPLICATES / "{sample_id}.log",
    benchmark:
        DUPLICATES / "benchmark/{sample_id}.tsv"
    container:
        docker["gatk"]
    params:
        distance=params["qc"]["duplicates"]["distance"],
    threads: esc("cpus", "qc__gatk__duplicates")
    resources:
        runtime=esc("runtime", "qc__gatk__duplicates"),
        mem_mb=esc("mem_mb", "qc__gatk__duplicates"),
        cpus_per_task=esc("cpus", "qc__gatk__duplicates"),
        slurm_partition=esc("partition", "qc__gatk__duplicates"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'qc__gatk__duplicates')['nvme']}",
        attempt=esc("attempt", "qc__gatk__duplicates"),
    shell:
        """
        exec > {log} 2>&1
        debug "sample={wildcards.sample_id} distance={params.distance} mem_mb={resources.mem_mb}"

        # Next to the results, as the temporary files can be larger than $TMPDIR
        work={output}.tmp
        rm -rf "$work"
        mkdir -p "$work"
        gatk --java-options "-Xmx$(({resources.mem_mb} * 8 / 10))M" MarkDuplicates \
            --INPUT {input.bam} --OUTPUT /dev/null --METRICS_FILE {output} \
            --OPTICAL_DUPLICATE_PIXEL_DISTANCE {params.distance} --VALIDATION_STRINGENCY LENIENT --TMP_DIR "$work"
        rm -rf "$work"
        """


rule qc__gatk:
    """The numbers of all samples on where their bases are, and on copies"""
    input:
        [RNASEQ_METRICS / f"{sample_id}.rnaseq_metrics.txt" for sample_id in SAMPLES],
        [DUPLICATES / f"{sample_id}.duplicates.txt" for sample_id in SAMPLES],
