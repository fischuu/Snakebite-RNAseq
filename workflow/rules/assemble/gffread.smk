rule assemble__gffread__transcripts:
    """The sequences of the assembled transcripts, to look for what the new ones are"""
    input:
        gtf=ASSEMBLED_GTF,
        fasta=GENOME_FASTA,
        fai=GENOME_FAI,
    output:
        ASSEMBLED_TRANSCRIPTS / "transcripts.fa",
    log:
        ASSEMBLED_TRANSCRIPTS / "transcripts.log",
    benchmark:
        ASSEMBLED_TRANSCRIPTS / "benchmark/transcripts.tsv"
    container:
        docker["gffread"]
    threads: esc("cpus", "assemble__gffread__transcripts")
    resources:
        runtime=esc("runtime", "assemble__gffread__transcripts"),
        mem_mb=esc("mem_mb", "assemble__gffread__transcripts"),
        cpus_per_task=esc("cpus", "assemble__gffread__transcripts"),
        slurm_partition=esc("partition", "assemble__gffread__transcripts"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'assemble__gffread__transcripts')['nvme']}",
        attempt=esc("attempt", "assemble__gffread__transcripts"),
    shell:
        """
        exec > {log} 2>&1
        gffread -w {output} -g {input.fasta} {input.gtf}
        echo "$(grep -c '^>' {output}) transcripts"
        """


rule assemble__gffread:
    """The sequences of the assembled transcripts"""
    input:
        rules.assemble__gffread__transcripts.output,
