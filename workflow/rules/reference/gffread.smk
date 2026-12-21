rule reference__gffread__transcripts:
    """The sequence of each annotated transcript, cut out of the genome, so that both always fit together"""
    input:
        fasta=GENOME_FASTA,
        fai=GENOME_FAI,
        gtf=GENES_GTF,
    output:
        TRANSCRIPTS / "transcripts.fa",
    log:
        TRANSCRIPTS / "transcripts.log",
    benchmark:
        TRANSCRIPTS / "benchmark/transcripts.tsv"
    container:
        docker["gffread"]
    threads: esc("cpus", "reference__gffread__transcripts")
    resources:
        runtime=esc("runtime", "reference__gffread__transcripts"),
        mem_mb=esc("mem_mb", "reference__gffread__transcripts"),
        cpus_per_task=esc("cpus", "reference__gffread__transcripts"),
        slurm_partition=esc("partition", "reference__gffread__transcripts"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__gffread__transcripts')['nvme']}",
        attempt=esc("attempt", "reference__gffread__transcripts"),
    shell:
        """
        exec > {log} 2>&1
        gffread -w {output} -g {input.fasta} {input.gtf}
        echo "$(grep -c '^>' {output}) transcripts"
        """


rule reference__gffread:
    """The sequences of the transcripts"""
    input:
        rules.reference__gffread__transcripts.output,
