include: "stringtie.smk"
include: "gffcompare.smk"
include: "gffread.smk"


rule assemble:
    """Assemble the transcripts of all samples, and compare them with the annotation"""
    input:
        rules.assemble__stringtie.input,
        rules.assemble__gffcompare.input,
        rules.assemble__gffread.input,
        PIPELINE_REPORT / "assemble.pdf",
