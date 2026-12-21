include: "genome.smk"
include: "annotation.smk"
include: "gffread.smk"
include: "star.smk"
include: "salmon.smk"


rule reference:
    """Check the genome and its genes, and build the indexes of STAR and salmon"""
    input:
        rules.reference__genome.input,
        rules.reference__annotation.input,
        rules.reference__gffread.input,
        rules.reference__star.input,
        rules.reference__salmon.input,
        PIPELINE_REPORT / "reference.pdf",
