# Overview

The pipeline starts with the FASTQ files of paired short reads from bulk RNA, and ends with tables of the expression of genes and
transcripts, a description of each sample, and the transcripts that were found besides the known ones.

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

![Flow diagram of the pipeline](../flowchart/flowchart.png)

The yellow steps are optional.

# The steps, and why they are done in this way

**The pipeline finds out how each library is stranded.** Most kits keep the information which strand of the DNA a read comes from, and
they do it in one of two ways. The tools have to know it. With the wrong setting nothing stops, but nearly no read counts for its gene. STAR
counts each gene in all three ways, and the pipeline takes the one that fits. A sample that differs from the others gets a warning, because
it was probably made with another kit or at another time. If most reads fit one strand but many don't, the library is unclear, often because
of DNA in the sample.

**Contaminants go first, and ribosomal RNA is one of them.** You can name any number of sequences in `config/features.yaml`, and reads that map
to them are removed one after the other, as pairs, also if only one of the two reads maps. This is done by Bowtie 2 and not by STAR: a read of ribosomal
RNA fits hundreds of sequences in a database, which makes STAR slow, or lets it count the read as unmapped. No contaminants are set by default,
and the share of ribosomal RNA is measured with the annotation in any case.

**Trimming is gentle.** fastp removes adapters and reads that are very poor or very short. Trimming by quality doesn't make the counts
of genes better ([Liao and Shi 2020](https://doi.org/10.1093/nargab/lqaa068)), as STAR leaves out the poor end of a read itself.

**STAR maps each sample twice.** The first mapping finds splice junctions that aren't in the annotation, and the second one uses them.
All libraries of a sample are mapped in one go, each with its own read group.

**Two ways to the expression.** featureCounts counts read pairs in the exons of a gene, and leaves out a pair that fits two genes. These are plain
counts, which every test for differences can use. Salmon compares the reads with the sequences of the transcripts, and shares a read between
those that it fits. Only this way can it say something about transcripts. Its index has the genome as well, so that reads from introns
don't end up on a transcript. The report of `quantify` shows where the two disagree, which is mostly in families of similar genes.

**Transcripts are assembled in each sample and then merged**, and StringTie measures the joint set again in all samples. A transcript that was
only seen in one sample so has a value in all of them. Assemblies of short reads have mistakes, and gffcompare helps to judge them: a known
gene with another combination of exons is credible, and a new gene with one exon often isn't.

**Duplicates are counted and stay.** In RNA, a strongly expressed gene gives many reads that start at the same place without having been copied. Removing
them would lower exactly these genes. A high share still says something, as it means that little RNA went into the library.

**Samples are judged and not removed.** `results/qc/samples/samples.tsv` has all numbers of a sample in one line, with `PASS` or `WARN` and the reason. The
limits are in `config/params.yaml`. The report of `qc` also shows which samples are like which others: the correlation, the principal components, and
independent components, which are good at finding outliers.

# Why these tools

- In a comparison of 45 laboratories and 140 ways of analysis, the largest differences came from how the RNA was enriched and whether the library was stranded,
  so from the laboratory. Every step of the analysis added to them too ([Wang et al. 2024](https://doi.org/10.1038/s41467-024-50420-y)). The
  combination of STAR, featureCounts and edgeR is among those that the authors recommend, as is the annotation of Ensembl.
- STAR with salmon is also the default of [nf-core/rnaseq](https://nf-co.re/rnaseq), the most used pipeline for this kind of data. The options of STAR
  and the limits for the type of the library follow it. One difference: there, salmon uses the alignments of STAR. Here, it works alone, so that a
  mistake of one shows in the comparison with the other.
- The type of the library is often missing in public data, and a wrong one changes the result
  ([Signal and Kahlke 2022](https://doi.org/10.1186/s12859-022-04572-7), [Srinivasan et al. 2020](https://doi.org/10.1093/bfgp/elaa010)).
- For RNA without ribosomal RNA (total RNA), version 3 of StringTie has a mode for RNA that isn't spliced yet
  ([Shinder et al. 2026](https://doi.org/10.1038/s41592-026-03080-3)). [Library types](05-Library-types.md) says how to switch it on.

# What the pipeline doesn't do

- Single reads, long reads, and kits that only read the 3' end.
- UMIs. Reads with them can be used, but the UMIs aren't.
- Tests for splicing. [rMATS-turbo](https://github.com/Xinglab/rmats-turbo) does that with the BAM files in `results/align/bam/`.
- The search for other species in the reads. Snakebite-QC does this, before any analysis.
- Functions and pathways of the genes that differ. The tables of `differential` have the ids of the genes, which the tools for this take.
- Single cells.

# Next steps

[Installation](02-Installation.md)
