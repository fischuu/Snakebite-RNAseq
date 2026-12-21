rule align__strandedness__detect:
    """Find out how the libraries of one sample are stranded, and write it in the words of each tool that has to know it

    A wrong setting loses most of the counts and stops nothing. So the data decide, unless the user has set it.
    """
    input:
        rules.align__star__map.output.counts,
    output:
        SAMPLE_STRANDEDNESS,
    log:
        STRANDEDNESS / "{sample_id}.log",
    benchmark:
        STRANDEDNESS / "benchmark/{sample_id}.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
        setting=STRANDEDNESS_SETTING,
        stranded=params["align"]["strandedness"]["stranded"],
        unstranded=params["align"]["strandedness"]["unstranded"],
        min_reads=params["align"]["strandedness"]["min_reads"],
    threads: esc("cpus", "align__strandedness__detect")
    resources:
        runtime=esc("runtime", "align__strandedness__detect"),
        mem_mb=esc("mem_mb", "align__strandedness__detect"),
        cpus_per_task=esc("cpus", "align__strandedness__detect"),
        slurm_partition=esc("partition", "align__strandedness__detect"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__strandedness__detect')['nvme']}",
        attempt=esc("attempt", "align__strandedness__detect"),
    shell:
        """
        exec > {log} 2>&1
        debug "sample={wildcards.sample_id} setting={params.setting}"
        python3 {params.script_folder}/strandedness.py --sample {wildcards.sample_id} --counts {input} --output {output} \
            --setting {params.setting} --stranded {params.stranded} --unstranded {params.unstranded} --min-reads {params.min_reads}
        """


rule align__strandedness:
    """How the libraries of all samples are stranded"""
    input:
        [STRANDEDNESS / f"{sample_id}.tsv" for sample_id in SAMPLES],
