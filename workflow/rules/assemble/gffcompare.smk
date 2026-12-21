rule assemble__gffcompare__run:
    """Compare the assembled transcripts with the annotation: which are known, which are new"""
    input:
        gtf=ASSEMBLED_GTF,
        annotation=GENES_GTF,
    output:
        gtf=GFFCOMPARE / "assembled.annotated.gtf",
        stats=GFFCOMPARE / "assembled.stats",
        tracking=GFFCOMPARE / "assembled.tracking",
        loci=GFFCOMPARE / "assembled.loci",
    log:
        GFFCOMPARE / "assembled.log",
    benchmark:
        GFFCOMPARE / "benchmark/assembled.tsv"
    container:
        docker["gffcompare"]
    params:
        prefix=GFFCOMPARE / "assembled",
    threads: esc("cpus", "assemble__gffcompare__run")
    resources:
        runtime=esc("runtime", "assemble__gffcompare__run"),
        mem_mb=esc("mem_mb", "assemble__gffcompare__run"),
        cpus_per_task=esc("cpus", "assemble__gffcompare__run"),
        slurm_partition=esc("partition", "assemble__gffcompare__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'assemble__gffcompare__run')['nvme']}",
        attempt=esc("attempt", "assemble__gffcompare__run"),
    shell:
        """
        exec > {log} 2>&1
        # -T, as it would write two more tables next to the input, in the folder of StringTie
        gffcompare -T -r {input.annotation} -o {params.prefix} {input.gtf}
        """


rule assemble__gffcompare__table:
    """One line for each assembled transcript, with the gene that it belongs to and what is new about it"""
    input:
        gtf=rules.assemble__gffcompare__run.output.gtf,
        reference=TRANSCRIPTS_TABLE,
    output:
        transcripts=GFFCOMPARE / "transcripts.tsv",
        genes=GFFCOMPARE / "genes.tsv",
    log:
        GFFCOMPARE / "transcripts.log",
    benchmark:
        GFFCOMPARE / "benchmark/transcripts.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
    threads: esc("cpus", "assemble__gffcompare__table")
    resources:
        runtime=esc("runtime", "assemble__gffcompare__table"),
        mem_mb=esc("mem_mb", "assemble__gffcompare__table"),
        cpus_per_task=esc("cpus", "assemble__gffcompare__table"),
        slurm_partition=esc("partition", "assemble__gffcompare__table"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'assemble__gffcompare__table')['nvme']}",
        attempt=esc("attempt", "assemble__gffcompare__table"),
    shell:
        """
        exec > {log} 2>&1
        python3 {params.script_folder}/assembled_transcripts.py --gtf {input.gtf} --reference {input.reference} \
            --transcripts {output.transcripts} --genes {output.genes}
        """


rule assemble__gffcompare:
    """The comparison of the assembled transcripts with the annotation"""
    input:
        rules.assemble__gffcompare__run.output,
        rules.assemble__gffcompare__table.output,
