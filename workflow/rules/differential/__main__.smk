include: "__functions__.smk"
include: "edger.smk"


rule differential:
    """Find the genes whose expression differs between groups of samples"""
    input:
        rules.differential__edger.input,
        PIPELINE_REPORT / "differential.pdf",
