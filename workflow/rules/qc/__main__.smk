include: "gatk.smk"
include: "expression.smk"
include: "samples.smk"
include: "multiqc.smk"


rule qc:
    """Look whether each sample is good, and fits the others"""
    input:
        rules.qc__gatk.input,
        rules.qc__expression.input,
        rules.qc__samples.input,
        rules.qc__multiqc.input,
        PIPELINE_REPORT / "qc.pdf",
