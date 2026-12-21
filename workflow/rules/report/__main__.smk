include: "__functions__.smk"
include: "align.smk"
include: "assemble.smk"
include: "differential.smk"
include: "preprocess.smk"
include: "qc.smk"
include: "quantify.smk"
include: "reads.smk"
include: "reference.smk"


rule report:
    """Generate the report of every module of the rule all. The module differential is optional, and has its own target report_differential"""
    input:
        rules.report__align.output,
        rules.report__assemble.output,
        rules.report__preprocess.output,
        rules.report__qc.output,
        rules.report__quantify.output,
        rules.report__reads.output,
        rules.report__reference.output,


rule report_align:
    """Report on the module align"""
    input:
        rules.report__align.output,


rule report_assemble:
    """Report on the module assemble"""
    input:
        rules.report__assemble.output,


rule report_differential:
    """Report on the module differential"""
    input:
        rules.report__differential.output,


rule report_preprocess:
    """Report on the module preprocess"""
    input:
        rules.report__preprocess.output,


rule report_qc:
    """Report on the module qc"""
    input:
        rules.report__qc.output,


rule report_quantify:
    """Report on the module quantify"""
    input:
        rules.report__quantify.output,


rule report_reads:
    """Report on the module reads"""
    input:
        rules.report__reads.output,


rule report_reference:
    """Report on the module reference"""
    input:
        rules.report__reference.output,
