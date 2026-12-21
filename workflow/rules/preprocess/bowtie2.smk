rule preprocess__bowtie2__build:
    """Index of one contaminant for Bowtie 2"""
    input:
        lambda wildcards: features["decontamination"][wildcards.contaminant],
    output:
        index=touch(CONTAMINANT_INDEX / "{contaminant}"),
    log:
        CONTAMINANT_INDEX / "{contaminant}.log",
    benchmark:
        CONTAMINANT_INDEX / "benchmark/{contaminant}.tsv"
    container:
        docker["bowtie2"]
    threads: esc("cpus", "preprocess__bowtie2__build")
    resources:
        runtime=esc("runtime", "preprocess__bowtie2__build"),
        mem_mb=esc("mem_mb", "preprocess__bowtie2__build"),
        cpus_per_task=esc("cpus", "preprocess__bowtie2__build"),
        slurm_partition=esc("partition", "preprocess__bowtie2__build"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__bowtie2__build')['nvme']}",
        attempt=esc("attempt", "preprocess__bowtie2__build"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "contaminant={wildcards.contaminant} fasta={input} threads={threads}"

        if gzip -t {input} 2> /dev/null; then unpack="gzip -dc"; else unpack="cat"; fi
        # Databases of ribosomal RNA, such as SILVA, write U, and the reads have T
        $unpack {input} | sed '/^>/!y/Uu/Tt/' > {output.index}.tmp.fa
        bowtie2-build --threads {threads} {output.index}.tmp.fa {output.index}
        rm {output.index}.tmp.fa

        mv "$try_log" {log}
        """


rule preprocess__bowtie2__map:
    """Keep the read pairs of one library with neither read on one contaminant"""
    input:
        index=CONTAMINANT_INDEX / "{contaminant}",
        forward_=reads_for_contaminant(1),
        reverse_=reads_for_contaminant(2),
    output:
        forward_=temp(CONTAMINANT_MAPPING / "non{contaminant}" / f"{LIBRARY}_1.fq.gz"),
        reverse_=temp(CONTAMINANT_MAPPING / "non{contaminant}" / f"{LIBRARY}_2.fq.gz"),
        counts=CONTAMINANT_MAPPING / "{contaminant}" / f"{LIBRARY}.tsv",
    log:
        CONTAMINANT_MAPPING / "{contaminant}" / f"{LIBRARY}.log",
    benchmark:
        CONTAMINANT_MAPPING / "{contaminant}" / f"benchmark/{LIBRARY}.tsv"
    container:
        docker["bowtie2"]
    params:
        extra=params["preprocess"]["bowtie2"]["extra"],
    threads: esc("cpus", "preprocess__bowtie2__map")
    resources:
        runtime=esc("runtime", "preprocess__bowtie2__map"),
        mem_mb=esc("mem_mb", "preprocess__bowtie2__map"),
        cpus_per_task=esc("cpus", "preprocess__bowtie2__map"),
        slurm_partition=esc("partition", "preprocess__bowtie2__map"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__bowtie2__map')['nvme']}",
        attempt=esc("attempt", "preprocess__bowtie2__map"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "library={wildcards.sample_id}.{wildcards.library_id} contaminant={wildcards.contaminant} threads={threads} extra={params.extra}"

        # -f 12: read unmapped and mate unmapped. Bowtie 2 writes the two reads of a pair one after the other, so nothing
        # has to be sorted. It reports one place for each read, however many there are, so ribosomal RNA is no problem for it
        bowtie2 --threads {threads} -x {input.index} -1 {input.forward_} -2 {input.reverse_} {params.extra} \
            | samtools view -u -f 12 - \
            | samtools fastq -n -0 /dev/null -s /dev/null -c 1 -1 {output.forward_} -2 {output.reverse_} -

        pairs=$(awk '/reads; of these:/ {{print $1}}' "$try_log")
        left=$(($(gzip -dc {output.forward_} | wc -l) / 4))
        printf 'pairs\\t%d\\nremoved\\t%d\\n' "$pairs" "$((pairs - left))" > {output.counts}

        mv "$try_log" {log}
        """


rule preprocess__bowtie2:
    """What was removed from all libraries, for each contaminant of features.yaml"""
    input:
        [
            CONTAMINANT_MAPPING / contaminant / f"{sample_id}.{library_id}.tsv"
            for contaminant in CONTAMINANTS
            for sample_id, library_id in SAMPLE_LIBRARY
        ],
