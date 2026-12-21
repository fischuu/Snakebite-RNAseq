def libraries_of_sample(wildcards):
    """The names of a sample's libraries, in the order of the sample sheet"""
    return [library_id for sample_id, library_id in SAMPLE_LIBRARY if sample_id == wildcards.sample_id]


def clean_reads_of_sample(end):
    """Function giving one mate's clean reads of all libraries of a sample, forward and reverse in the same order"""

    def reads(wildcards):
        return [
            CLEAN_READS / f"{wildcards.sample_id}.{library_id}_{end}.fq.gz"
            for library_id in libraries_of_sample(wildcards)
        ]

    return reads


def read_groups(wildcards):
    """The read groups for STAR, one for each library in the order of the files, separated by a comma with spaces"""
    return " , ".join(
        f"ID:{wildcards.sample_id}.{library_id} SM:{wildcards.sample_id} LB:{library_id} PL:ILLUMINA"
        for library_id in libraries_of_sample(wildcards)
    )


def splicing_options(settings):
    """STAR's options for a genome with introns, or for one without, such as bacteria or contigs of a metagenome"""
    if switch(settings["introns"], "align: star: introns") == "True":
        longest = int(settings["max_intron"])
        return (
            f"--twopassMode {settings['twopass']} --outFilterType BySJout --outSAMstrandField intronMotif"
            f" --alignIntronMin 20 --alignIntronMax {longest} --alignMatesGapMax {longest}"
        )
    return "--twopassMode None --alignIntronMax 1"
