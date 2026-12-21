rule quantify__featurecounts__genes:
    """Count the read pairs of one sample in the exons of each annotated gene"""
    input:
        bam=SAMPLE_BAM,
        gtf=GENES_GTF,
        strandedness=SAMPLE_STRANDEDNESS,
    output:
        counts=FEATURECOUNTS / "{sample_id}.tsv",
        summary=FEATURECOUNTS / "{sample_id}.tsv.summary",
    log:
        FEATURECOUNTS / "{sample_id}.log",
    benchmark:
        FEATURECOUNTS / "benchmark/{sample_id}.tsv"
    container:
        docker["subread"]
    params:
        extra=params["quantify"]["featurecounts"]["extra"],
    threads: esc("cpus", "quantify__featurecounts__genes")
    resources:
        runtime=esc("runtime", "quantify__featurecounts__genes"),
        mem_mb=esc("mem_mb", "quantify__featurecounts__genes"),
        cpus_per_task=esc("cpus", "quantify__featurecounts__genes"),
        slurm_partition=esc("partition", "quantify__featurecounts__genes"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__featurecounts__genes')['nvme']}",
        attempt=esc("attempt", "quantify__featurecounts__genes"),
    shell:
        """
        exec > {log} 2>&1
        strand=$(awk '$1 == "featurecounts" {{print $2}}' {input.strandedness})
        debug "sample={wildcards.sample_id} strand=$strand threads={threads} extra={params.extra}"
        # -p says that the reads are pairs, and only --countReadPairs counts a pair as one
        featureCounts -T {threads} -p --countReadPairs -s "$strand" -t exon -g gene_id {params.extra} \
            -a {input.gtf} -o {output.counts} {input.bam}
        """


rule quantify__featurecounts__assembled:
    """Count the read pairs of one sample in the genes that StringTie assembled, with the new ones among them"""
    input:
        bam=SAMPLE_BAM,
        gtf=ASSEMBLED_GTF,
        strandedness=SAMPLE_STRANDEDNESS,
    output:
        counts=FEATURECOUNTS_ASSEMBLED / "{sample_id}.tsv",
        summary=FEATURECOUNTS_ASSEMBLED / "{sample_id}.tsv.summary",
    log:
        FEATURECOUNTS_ASSEMBLED / "{sample_id}.log",
    benchmark:
        FEATURECOUNTS_ASSEMBLED / "benchmark/{sample_id}.tsv"
    container:
        docker["subread"]
    params:
        extra=params["quantify"]["featurecounts"]["extra"],
    threads: esc("cpus", "quantify__featurecounts__assembled")
    resources:
        runtime=esc("runtime", "quantify__featurecounts__assembled"),
        mem_mb=esc("mem_mb", "quantify__featurecounts__assembled"),
        cpus_per_task=esc("cpus", "quantify__featurecounts__assembled"),
        slurm_partition=esc("partition", "quantify__featurecounts__assembled"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__featurecounts__assembled')['nvme']}",
        attempt=esc("attempt", "quantify__featurecounts__assembled"),
    shell:
        """
        exec > {log} 2>&1
        strand=$(awk '$1 == "featurecounts" {{print $2}}' {input.strandedness})
        debug "sample={wildcards.sample_id} strand=$strand threads={threads} extra={params.extra}"
        featureCounts -T {threads} -p --countReadPairs -s "$strand" -t exon -g gene_id {params.extra} \
            -a {input.gtf} -o {output.counts} {input.bam}
        """


rule quantify__featurecounts__join:
    """One table with the counts of all samples, for the annotated genes and for the assembled ones"""
    input:
        genes=GENES_TABLE,
        counts=[FEATURECOUNTS / f"{sample_id}.tsv" for sample_id in SAMPLES],
        assembled_genes=rules.assemble__gffcompare__table.output.genes,
        assembled=[FEATURECOUNTS_ASSEMBLED / f"{sample_id}.tsv" for sample_id in SAMPLES],
    output:
        genes=GENE_COUNTS,
        assembled=TABLES / "assembled_gene_counts.tsv",
    log:
        TABLES / "gene_counts.log",
    benchmark:
        TABLES / "benchmark/gene_counts.tsv"
    container:
        docker["python"]
    params:
        script_folder=SCRIPT_FOLDER,
    threads: esc("cpus", "quantify__featurecounts__join")
    resources:
        runtime=esc("runtime", "quantify__featurecounts__join"),
        mem_mb=esc("mem_mb", "quantify__featurecounts__join"),
        cpus_per_task=esc("cpus", "quantify__featurecounts__join"),
        slurm_partition=esc("partition", "quantify__featurecounts__join"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__featurecounts__join')['nvme']}",
        attempt=esc("attempt", "quantify__featurecounts__join"),
    shell:
        """
        exec > {log} 2>&1
        python3 {params.script_folder}/join_counts.py --from featurecounts --annotation {input.genes} --output {output.genes} {input.counts}
        python3 {params.script_folder}/join_counts.py --from featurecounts --annotation {input.assembled_genes} --output {output.assembled} {input.assembled}
        """


rule quantify__featurecounts:
    """The counts of all samples and genes"""
    input:
        rules.quantify__featurecounts__join.output,
        [
            folder / f"{sample_id}.tsv.summary"
            for folder in (FEATURECOUNTS, FEATURECOUNTS_ASSEMBLED)
            for sample_id in SAMPLES
        ],
