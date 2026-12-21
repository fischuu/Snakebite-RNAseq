rule helpers__samtools__index_bam:
    """samtools index of a BAM"""
    input:
        "{prefix}.bam",
    output:
        "{prefix}.bam.bai",
    log:
        "{prefix}.bam.bai.log",
    benchmark:
        "benchmark/{prefix}.bam.bai.tsv"
    container:
        docker["samtools"]
    threads: esc("cpus", "helpers__samtools__index_bam")
    resources:
        runtime=esc("runtime", "helpers__samtools__index_bam"),
        mem_mb=esc("mem_mb", "helpers__samtools__index_bam"),
        cpus_per_task=esc("cpus", "helpers__samtools__index_bam"),
        slurm_partition=esc("partition", "helpers__samtools__index_bam"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'helpers__samtools__index_bam')['nvme']}",
        attempt=esc("attempt", "helpers__samtools__index_bam"),
    shell:
        "samtools index -@ {threads} {input} > {log} 2>&1"


rule helpers__samtools__faidx_fa:
    """samtools faidx of a plain FASTA"""
    input:
        "{prefix}.fa",
    output:
        "{prefix}.fa.fai",
    log:
        "{prefix}.fa.fai.log",
    benchmark:
        "benchmark/{prefix}.fa.fai.tsv"
    container:
        docker["samtools"]
    threads: esc("cpus", "helpers__samtools__faidx_fa")
    resources:
        runtime=esc("runtime", "helpers__samtools__faidx_fa"),
        mem_mb=esc("mem_mb", "helpers__samtools__faidx_fa"),
        cpus_per_task=esc("cpus", "helpers__samtools__faidx_fa"),
        slurm_partition=esc("partition", "helpers__samtools__faidx_fa"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'helpers__samtools__faidx_fa')['nvme']}",
        attempt=esc("attempt", "helpers__samtools__faidx_fa"),
    shell:
        "samtools faidx {input} > {log} 2>&1"
