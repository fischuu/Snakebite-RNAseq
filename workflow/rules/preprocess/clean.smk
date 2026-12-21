rule preprocess__clean__link:
    """Give the reads after the last contaminant one name, so that no later rule has to know how many there were

    One job for each of the two files. Snakemake sets the time of all outputs after a job, one after the other. An output here is the same
    file as its input, so with both in one job the second input would become newer than the first output, which Snakemake refuses.
    The input gets the new time too. That does no harm as long as no other rule reads it, as that one would then run again.
    """
    input:
        reads_after_last_contaminant,
    output:
        temp(CLEAN_READS / f"{LIBRARY}_{{end}}.fq.gz"),
    log:
        CLEAN_READS / f"{LIBRARY}_{{end}}.log",
    benchmark:
        CLEAN_READS / f"benchmark/{LIBRARY}_{{end}}.tsv"
    container:
        docker["samtools"]
    threads: esc("cpus", "preprocess__clean__link")
    resources:
        runtime=esc("runtime", "preprocess__clean__link"),
        mem_mb=esc("mem_mb", "preprocess__clean__link"),
        cpus_per_task=esc("cpus", "preprocess__clean__link"),
        slurm_partition=esc("partition", "preprocess__clean__link"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__clean__link')['nvme']}",
        attempt=esc("attempt", "preprocess__clean__link"),
    shell:
        """
        exec > {log} 2>&1
        debug "library={wildcards.sample_id}.{wildcards.library_id} end={wildcards.end} reads={input}"
        # A hard link takes no space, and the reads stay when Snakemake deletes the name that they had before
        ln -f {input} {output} || cp {input} {output}
        """


rule preprocess__clean:
    """FastQC of the clean reads. The reads themselves are temporary"""
    input:
        [
            CLEAN_READS / f"{sample_id}.{library_id}_{end}_fastqc.zip"
            for sample_id, library_id in SAMPLE_LIBRARY
            for end in (1, 2)
        ],
