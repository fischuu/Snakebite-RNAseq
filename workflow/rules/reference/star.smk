rule reference__star__index:
    """Index of the genome for STAR, with the splice junctions of the annotation"""
    input:
        fasta=GENOME_FASTA,
        fai=GENOME_FAI,
        gtf=GENES_GTF,
    output:
        directory(GENOME_INDEX / "index"),
    log:
        GENOME_INDEX / "index.log",
    benchmark:
        GENOME_INDEX / "benchmark/index.tsv"
    container:
        docker["star"]
    params:
        overhang=params["reference"]["star"]["overhang"],
        extra=params["reference"]["star"]["extra"],
    threads: esc("cpus", "reference__star__index")
    resources:
        runtime=esc("runtime", "reference__star__index"),
        mem_mb=esc("mem_mb", "reference__star__index"),
        cpus_per_task=esc("cpus", "reference__star__index"),
        slurm_partition=esc("partition", "reference__star__index"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__star__index')['nvme']}",
        attempt=esc("attempt", "reference__star__index"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "threads={threads} mem_mb={resources.mem_mb} overhang={params.overhang} extra={params.extra}"

        # The two sizes that STAR's manual wants to be smaller for a small genome, and for one with many scaffolds
        sa_bases=$(awk '{{bases += $2}} END {{n = int(log(bases) / log(2) / 2 - 1); print (n > 14 ? 14 : n)}}' {input.fai})
        bin_bits=$(awk '{{bases += $2}} END {{n = int(log(bases / NR) / log(2)); print (n > 18 ? 18 : (n < 8 ? 8 : n))}}' {input.fai})
        echo "genomeSAindexNbases $sa_bases, genomeChrBinNbits $bin_bits"

        rm -rf {output} {output}.tmp
        mkdir -p {output}
        STAR --runMode genomeGenerate --runThreadN {threads} \
            --genomeDir {output} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang {params.overhang} \
            --genomeSAindexNbases "$sa_bases" \
            --genomeChrBinNbits "$bin_bits" \
            --limitGenomeGenerateRAM $(({resources.mem_mb} * 900000)) \
            --outTmpDir {output}.tmp \
            --outFileNamePrefix {output}/ \
            {params.extra}
        rm -rf {output}.tmp

        mv "$try_log" {log}
        """


rule reference__star:
    """The index of STAR"""
    input:
        rules.reference__star__index.output,
