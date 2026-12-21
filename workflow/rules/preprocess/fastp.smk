rule preprocess__fastp__run:
    """Remove adapters and poor reads of one library"""
    input:
        forward_=READS / f"{LIBRARY}_1.fq.gz",
        reverse_=READS / f"{LIBRARY}_2.fq.gz",
    output:
        forward_=temp(FASTP / f"{LIBRARY}_1.fq.gz"),
        reverse_=temp(FASTP / f"{LIBRARY}_2.fq.gz"),
        html=FASTP / f"{LIBRARY}_fastp.html",
        json=FASTP / f"{LIBRARY}_fastp.json",
    log:
        FASTP / f"{LIBRARY}.log",
    benchmark:
        FASTP / f"benchmark/{LIBRARY}.tsv"
    container:
        docker["fastp"]
    params:
        adapters=adapter_options,
        length_required=params["preprocess"]["fastp"]["length_required"],
        extra=params["preprocess"]["fastp"]["extra"],
    threads: esc("cpus", "preprocess__fastp__run")
    resources:
        runtime=esc("runtime", "preprocess__fastp__run"),
        mem_mb=esc("mem_mb", "preprocess__fastp__run"),
        cpus_per_task=esc("cpus", "preprocess__fastp__run"),
        slurm_partition=esc("partition", "preprocess__fastp__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__fastp__run')['nvme']}",
        attempt=esc("attempt", "preprocess__fastp__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "library={wildcards.sample_id}.{wildcards.library_id} threads={threads} adapters={params.adapters} extra={params.extra}"
        fastp \
            --in1 {input.forward_} \
            --in2 {input.reverse_} \
            --out1 {output.forward_} \
            --out2 {output.reverse_} \
            --html {output.html} \
            --json {output.json} \
            --report_title "{wildcards.sample_id}.{wildcards.library_id}" \
            {params.adapters} \
            --length_required {params.length_required} \
            --thread {threads} \
            {params.extra}
        """


rule preprocess__fastp:
    """The numbers of fastp for all libraries. The trimmed reads are temporary, as the raw reads and the alignments stay"""
    input:
        [
            FASTP / f"{sample_id}.{library_id}_fastp.json"
            for sample_id, library_id in SAMPLE_LIBRARY
        ],
