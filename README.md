# Overview

Snakebite-RNAseq goes from the paired short reads of bulk RNA to the expression of genes and transcripts, with a verdict for each
sample, with transcripts that the annotation doesn't have, and with tests for the differences between groups. It works for any
species that has a genome and an annotation of its genes.

- **Counts that you can trust.** STAR maps the reads and featureCounts counts them for each gene. Salmon estimates the expression of
  each transcript on a way of its own, and the reports compare the two.
- **The type of the library comes from the data.** Which strand a kit keeps is the setting that most often goes wrong, and a wrong one
  loses most of the counts without any error. The pipeline finds it out for each sample, and warns if one differs from the others.
- **Checks before conclusions.** Ribosomal RNA, DNA, broken RNA, duplicates, and samples unlike the others come together in one table,
  with PASS or WARN and the reasons. Nothing is removed without you.
- **More than the annotation.** StringTie assembles the transcripts of all samples, and the result says which are known, which are new
  isoforms of a known gene, and which may be new genes.
- **Differences between groups** with edgeR, if you describe the groups. Batches and other properties can be in the formula.

![Flow diagram of the pipeline](flowchart/flowchart.png)

The yellow steps are optional.

The pipeline is organised in modules, which can run one-by-one, and the user can also run individual tools. It runs on HPC
systems with SLURM, and all required software is bundled in containers. Each module has a PDF report, with its figures, its tables
and a text for the methods section of a paper.

| Module | What it does |
|--------|--------------|
| `reads` | Links the raw reads, and checks their quality with FastQC |
| `reference` | Checks that the genome and its genes fit together, and builds the indexes of STAR and salmon |
| `preprocess` | Removes adapters and poor reads with fastp, and the reads of contaminants such as ribosomal RNA |
| `align` | Maps the reads of each sample with STAR, and finds out how the libraries are stranded |
| `assemble` | Assembles the transcripts of all samples with StringTie, and compares them with the annotation |
| `quantify` | Counts the reads of genes (featureCounts) and estimates transcripts (salmon, StringTie) |
| `qc` | Reads in exons, introns and between genes, duplicates, similarity of the samples, a table with a verdict for each sample, MultiQC |
| `differential` | Genes that differ between groups, with edgeR (optional, not part of the rule `all`) |

# Installation, Setup and running the pipeline

- What the modules do, and why these tools: [Overview](docs/01-Overview.md)
- Install the pipeline and its reference files: [Installation](docs/02-Installation.md)
- Prepare the configuration files: [Setup](docs/03-Setup.md)
- Run the pipeline, and find your way in the results: [Usage](docs/04-Usage.md)
- Settings for total RNA, poor samples, bacteria and other special data: [Library types](docs/05-Library-types.md)
- The most common errors: [Troubleshooting](docs/10-Troubleshooting.md)

A project of version 1.0 or before can't go on with this version. The [CHANGELOG](CHANGELOG) says what is different, and why.

# Demo run

To see the whole pipeline work before you have data of your own, there is a demo with public data: RNA-seq of yeast grown with and without oxygen,
three replicates each.

```bash
python3 workflow/scripts/setup_demo.py --project <new folder> --account <SLURM account>
```

It downloads the reads from ENA, the genome, its genes and the ribosomal RNA to remove, checks them and sets up the project folder. See
[demo/README.md](demo/README.md) for the data, what to expect and how to cite them.

# Contact

Please use the issue tracker on GitHub.

## References

Reads and alignments:
- [`FastQC`](https://github.com/s-andrews/FastQC)
- [`fastp`](https://github.com/OpenGene/fastp)
- [`Bowtie 2`](https://github.com/BenLangmead/bowtie2)
- [`STAR`](https://github.com/alexdobin/STAR)
- [`SAMtools`](https://github.com/samtools/samtools)
- [`Picard`](https://github.com/broadinstitute/picard), as a part of [`GATK`](https://github.com/broadinstitute/gatk)
- [`MultiQC`](https://github.com/MultiQC/MultiQC)

Genes and transcripts:
- [`featureCounts`](https://subread.sourceforge.net/)
- [`salmon`](https://github.com/COMBINE-lab/salmon)
- [`tximport`](https://bioconductor.org/packages/tximport/)
- [`StringTie`](https://github.com/gpertea/stringtie)
- [`gffcompare`](https://github.com/gpertea/gffcompare) and [`gffread`](https://github.com/gpertea/gffread)
- [`edgeR`](https://bioconductor.org/packages/edgeR/)

The report of each module lists its tools with their versions and their papers. Please cite them.

# Provenance and acknowledgements

This is a new implementation of the pipeline that was here up to version 1.0, which is in the history of this repository. It keeps its
main path of fastp, STAR, StringTie and featureCounts, and the [CHANGELOG](CHANGELOG) lists what changed.

The layout, the configuration, the resource escalation and the report code come from
[Snakebite-Holoruminant-MetaG](https://github.com/fischuu/Snakebite-Holoruminant-MetaG) (version 0.7.0), which was re-implemented from code that was originally derived from
[`mg_assembly`](https://github.com/3d-omics/mg_assembly). Its README describes this in detail. The module layout, the rule naming
scheme and some helper code are shared with `mg_quant`, whose notice is in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

Several settings follow [nf-core/rnaseq](https://nf-co.re/rnaseq), without any of its code.

The pipeline was developed with AI assistance (Claude Code).
