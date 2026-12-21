rule reference__annotation__prepare:
    """Check the genes against the genome, and write the tables of genes and transcripts that the later modules need"""
    input:
        annotation=features["annotation"],
        fai=GENOME_FAI,
    output:
        gtf=GENES_GTF,
        genes=GENES_TABLE,
        transcripts=TRANSCRIPTS_TABLE,
        refflat=ANNOTATION / "genes.refflat",
        rrna=ANNOTATION / "rrna.interval_list",
        summary=ANNOTATION / "summary.tsv",
    log:
        ANNOTATION / "annotation.log",
    benchmark:
        ANNOTATION / "benchmark/annotation.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
    threads: esc("cpus", "reference__annotation__prepare")
    resources:
        runtime=esc("runtime", "reference__annotation__prepare"),
        mem_mb=esc("mem_mb", "reference__annotation__prepare"),
        cpus_per_task=esc("cpus", "reference__annotation__prepare"),
        slurm_partition=esc("partition", "reference__annotation__prepare"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__annotation__prepare')['nvme']}",
        attempt=esc("attempt", "reference__annotation__prepare"),
    shell:
        """
        exec > {log} 2>&1
        debug "annotation={input.annotation}"
        python3 {params.script_folder}/prepare_annotation.py --annotation {input.annotation} --fai {input.fai} \
            --gtf {output.gtf} --genes {output.genes} --transcripts {output.transcripts} \
            --refflat {output.refflat} --rrna {output.rrna} --summary {output.summary}
        """


rule reference__annotation:
    """The checked genes, and the tables made from them"""
    input:
        rules.reference__annotation__prepare.output,
