include: "__functions__.smk"
include: "fastp.smk"
include: "bowtie2.smk"
include: "clean.smk"


rule preprocess:
    """Remove adapters, poor reads, and the reads of contaminants such as ribosomal RNA"""
    input:
        rules.preprocess__fastp.input,
        rules.preprocess__bowtie2.input,
        rules.preprocess__clean.input,
        PIPELINE_REPORT / "preprocess.pdf",
