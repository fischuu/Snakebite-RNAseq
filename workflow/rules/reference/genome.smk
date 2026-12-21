rule reference__genome__prepare:
    """Unpack the genome, as STAR, salmon and gffread can't read it compressed"""
    input:
        features["genome"],
    output:
        GENOME_FASTA,
    log:
        GENOME / "genome.log",
    benchmark:
        GENOME / "benchmark/genome.tsv"
    container:
        docker["samtools"]
    threads: esc("cpus", "reference__genome__prepare")
    resources:
        runtime=esc("runtime", "reference__genome__prepare"),
        mem_mb=esc("mem_mb", "reference__genome__prepare"),
        cpus_per_task=esc("cpus", "reference__genome__prepare"),
        slurm_partition=esc("partition", "reference__genome__prepare"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__genome__prepare')['nvme']}",
        attempt=esc("attempt", "reference__genome__prepare"),
    shell:
        """
        exec > {log} 2>&1
        debug "genome={input}"

        # By its content, as the ending of a file can be wrong
        if gzip -t {input} 2> /dev/null; then
            gzip -dc {input} > {output}
        else
            cat {input} > {output}
        fi
        echo "$(grep -c '^>' {output}) sequences"
        """


rule reference__genome:
    """The unpacked genome and its index"""
    input:
        GENOME_FASTA,
        GENOME_FAI,
