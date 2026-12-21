rule quantify__stringtie__estimate:
    """Estimate how much there is of each assembled transcript in one sample"""
    input:
        bam=SAMPLE_BAM,
        gtf=ASSEMBLED_GTF,
        strandedness=SAMPLE_STRANDEDNESS,
    output:
        STRINGTIE_ESTIMATES / "{sample_id}.gtf",
    log:
        STRINGTIE_ESTIMATES / "{sample_id}.log",
    benchmark:
        STRINGTIE_ESTIMATES / "benchmark/{sample_id}.tsv"
    container:
        docker["stringtie"]
    threads: esc("cpus", "quantify__stringtie__estimate")
    resources:
        runtime=esc("runtime", "quantify__stringtie__estimate"),
        mem_mb=esc("mem_mb", "quantify__stringtie__estimate"),
        cpus_per_task=esc("cpus", "quantify__stringtie__estimate"),
        slurm_partition=esc("partition", "quantify__stringtie__estimate"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__stringtie__estimate')['nvme']}",
        attempt=esc("attempt", "quantify__stringtie__estimate"),
    shell:
        """
        exec > {log} 2>&1
        strand=$(awk '$1 == "stringtie" {{print $2}}' {input.strandedness})
        debug "sample={wildcards.sample_id} strand=$strand threads={threads}"
        # -e takes the transcripts as they are, and assembles no others
        stringtie {input.bam} -e -G {input.gtf} -o {output} -p {threads} $strand
        """


rule quantify__stringtie__join:
    """One table with the estimates of all samples for the assembled transcripts"""
    input:
        transcripts=rules.assemble__gffcompare__table.output.transcripts,
        estimates=[STRINGTIE_ESTIMATES / f"{sample_id}.gtf" for sample_id in SAMPLES],
    output:
        TABLES / "assembled_transcript_tpm.tsv",
    log:
        TABLES / "assembled_transcript_tpm.log",
    benchmark:
        TABLES / "benchmark/assembled_transcript_tpm.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
    threads: esc("cpus", "quantify__stringtie__join")
    resources:
        runtime=esc("runtime", "quantify__stringtie__join"),
        mem_mb=esc("mem_mb", "quantify__stringtie__join"),
        cpus_per_task=esc("cpus", "quantify__stringtie__join"),
        slurm_partition=esc("partition", "quantify__stringtie__join"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__stringtie__join')['nvme']}",
        attempt=esc("attempt", "quantify__stringtie__join"),
    shell:
        """
        exec > {log} 2>&1
        python3 {params.script_folder}/join_counts.py --from stringtie --annotation {input.transcripts} --output {output} {input.estimates}
        """


rule quantify__stringtie:
    """The estimates of all samples for the assembled transcripts"""
    input:
        rules.quantify__stringtie__join.output,
