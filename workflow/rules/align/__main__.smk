include: "__functions__.smk"
include: "star.smk"
include: "samtools.smk"
include: "strandedness.smk"
include: "coverage.smk"


rule align:
    """Map the reads of each sample to the genome, and find out how the libraries are stranded"""
    input:
        rules.align__star.input,
        rules.align__samtools.input,
        rules.align__strandedness.input,
        PIPELINE_REPORT / "align.pdf",


rule align_extra:
    """Coverage along the genome for a browser such as IGV. It isn't part of the module align, as it takes much space"""
    input:
        rules.align__coverage.input,
