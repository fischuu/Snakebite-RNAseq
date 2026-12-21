include: "__functions__.smk"
include: "featurecounts.smk"
include: "salmon.smk"
include: "stringtie.smk"


rule quantify:
    """Count the reads of each gene and transcript"""
    input:
        rules.quantify__featurecounts.input,
        rules.quantify__salmon.input,
        rules.quantify__stringtie.input,
        PIPELINE_REPORT / "quantify.pdf",
