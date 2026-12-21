# The flow diagram of Snakebite-RNAseq. Run from this folder: Rscript flowchart.R
library("DiagrammeR")
library("DiagrammeRsvg")
library("rsvg")

graph <- grViz("
  digraph snakebite_rnaseq {
    graph [layout = dot, rankdir = TB, fontname = Helvetica, nodesep = 0.3, ranksep = 0.4, labeljust = l]
    node [shape = box, style = 'rounded,filled', fillcolor = '#DCEAF7', fontname = Helvetica, fontsize = 11]
    edge [arrowhead = vee, color = '#555555']

    fastq [label = 'Reads of RNA\nFASTQ, one pair per lane', shape = folder, fillcolor = '#F2F2F2']
    genome [label = 'Genome (FASTA)\nand its genes (GTF)', shape = folder, fillcolor = '#F2F2F2']

    subgraph cluster_reads {
      label = 'reads'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      fastqc [label = 'FastQC']
    }
    subgraph cluster_reference {
      label = 'reference'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      prepare [label = 'Check of genome and genes,\nindexes of STAR and salmon']
    }
    subgraph cluster_preprocess {
      label = 'preprocess'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      fastp [label = 'fastp\nper lane']
      contaminants [label = 'Bowtie 2\nremoves contaminants,\nsuch as ribosomal RNA', fillcolor = '#FFF2CC']
    }
    subgraph cluster_align {
      label = 'align'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      star [label = 'STAR, two rounds\nper sample']
      strand [label = 'How is the library\nstranded?']
    }
    subgraph cluster_assemble {
      label = 'assemble'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      stringtie [label = 'StringTie\nper sample, then joint']
      gffcompare [label = 'gffcompare\nknown or new?']
    }
    subgraph cluster_quantify {
      label = 'quantify'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      salmon [label = 'salmon, tximport\ntranscripts and genes']
      featurecounts [label = 'featureCounts\ngenes']
      estimate [label = 'StringTie, featureCounts\nassembled transcripts and genes']
    }
    subgraph cluster_qc {
      label = 'qc'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      picard [label = 'Picard\nexons, introns, duplicates']
      compare [label = 'Samples compared\ncorrelation, PCA, ICS']
      samples [label = 'Table of the samples\nPASS or WARN']
      multiqc [label = 'MultiQC']
    }
    subgraph cluster_differential {
      label = 'differential (optional)'; style = 'rounded,dashed'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      edger [label = 'edgeR\ndifferences between groups', fillcolor = '#FFF2CC']
    }
    report [label = 'A report for each module (PDF)', fillcolor = '#D9EAD3']

    fastq -> fastqc
    fastq -> fastp
    genome -> prepare
    fastp -> contaminants
    contaminants -> star
    contaminants -> salmon
    prepare -> star
    prepare -> salmon
    star -> strand
    strand -> stringtie
    stringtie -> gffcompare
    gffcompare -> estimate
    strand -> featurecounts
    strand -> picard
    featurecounts -> compare
    featurecounts -> edger
    picard -> samples
    compare -> samples
    picard -> multiqc
    samples -> report
    multiqc -> report [style = invis]
    estimate -> report
    salmon -> report
    edger -> report [style = dashed]
  }
")

svg <- export_svg(graph)
writeLines(svg, "flowchart.svg")
rsvg_png(charToRaw(svg), "flowchart.png", width = 2400)
