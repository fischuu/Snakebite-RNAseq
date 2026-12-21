rule align__coverage__run:
    """Coverage of one sample along the genome, in reads per million, for each strand of the genes"""
    input:
        bam=SAMPLE_BAM,
        strandedness=SAMPLE_STRANDEDNESS,
    output:
        directory(COVERAGE / "{sample_id}"),
    log:
        COVERAGE / "{sample_id}.log",
    benchmark:
        COVERAGE / "benchmark/{sample_id}.tsv"
    container:
        docker["star"]
    threads: esc("cpus", "align__coverage__run")
    resources:
        runtime=esc("runtime", "align__coverage__run"),
        mem_mb=esc("mem_mb", "align__coverage__run"),
        cpus_per_task=esc("cpus", "align__coverage__run"),
        slurm_partition=esc("partition", "align__coverage__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__coverage__run')['nvme']}",
        attempt=esc("attempt", "align__coverage__run"),
    shell:
        """
        exec > {log} 2>&1
        library=$(awk '$1 == "used" {{print $2}}' {input.strandedness})
        debug "sample={wildcards.sample_id} library=$library"

        work={output}.tmp
        rm -rf {output} "$work"
        mkdir -p {output} "$work"
        if [ "$library" = "unstranded" ]; then strands=Unstranded; else strands=Stranded; fi
        STAR --runMode inputAlignmentsFromBAM --runThreadN {threads} \
            --inputBAMfile {input.bam} \
            --outWigType bedGraph \
            --outWigStrand "$strands" \
            --outWigNorm RPM \
            --outTmpDir "$work/star" \
            --outFileNamePrefix "$work/"

        # STAR's str1 is the strand of the first read of a pair, which is the one of the gene only in a forward library
        case "$library" in
            unstranded) names="both -" ;;
            forward) names="plus minus" ;;
            reverse) names="minus plus" ;;
        esac
        number=1
        for name in $names; do
            if [ "$name" != "-" ]; then
                gzip -c "$work/Signal.Unique.str$number.out.bg" > {output}/{wildcards.sample_id}.$name.bedgraph.gz
            fi
            number=$((number + 1))
        done
        rm -rf "$work"
        """


rule align__coverage:
    """Coverage of all samples along the genome"""
    input:
        [COVERAGE / sample_id for sample_id in SAMPLES],
