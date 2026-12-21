rule reference__salmon__index:
    """Index of the transcripts for salmon, with the genome as decoy

    Reads from introns, or from places between the genes, then stay with the genome. Without the decoy, salmon puts them
    onto the most similar transcript.
    """
    input:
        transcripts=rules.reference__gffread__transcripts.output,
        fasta=GENOME_FASTA,
        fai=GENOME_FAI,
    output:
        directory(SALMON_INDEX / "index"),
    log:
        SALMON_INDEX / "index.log",
    benchmark:
        SALMON_INDEX / "benchmark/index.tsv"
    container:
        docker["salmon"]
    params:
        decoys=switch(params["reference"]["salmon"]["decoys"], "reference: salmon: decoys"),
        kmer=params["reference"]["salmon"]["kmer"],
    threads: esc("cpus", "reference__salmon__index")
    resources:
        runtime=esc("runtime", "reference__salmon__index"),
        mem_mb=esc("mem_mb", "reference__salmon__index"),
        cpus_per_task=esc("cpus", "reference__salmon__index"),
        slurm_partition=esc("partition", "reference__salmon__index"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__salmon__index')['nvme']}",
        attempt=esc("attempt", "reference__salmon__index"),
    shell:
        """
        try_log={log}.try{resources.attempt}
        exec > "$try_log" 2>&1
        debug "threads={threads} decoys={params.decoys} kmer={params.kmer}"

        # Next to the results, as the sequences are as large as the genome
        work={output}.tmp
        rm -rf {output} "$work"
        mkdir -p "$work"
        if [ "{params.decoys}" = "True" ]; then
            cat {input.transcripts} {input.fasta} > "$work/sequences.fa"
            cut -f 1 {input.fai} > "$work/decoys.txt"
            salmon index --threads {threads} --transcripts "$work/sequences.fa" --decoys "$work/decoys.txt" \
                --kmerLen {params.kmer} --index {output}
        else
            salmon index --threads {threads} --transcripts {input.transcripts} --kmerLen {params.kmer} --index {output}
        fi
        rm -rf "$work"

        mv "$try_log" {log}
        """


rule reference__salmon:
    """The index of salmon"""
    input:
        rules.reference__salmon__index.output,
