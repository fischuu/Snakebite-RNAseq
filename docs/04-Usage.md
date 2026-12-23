<a name="toc"></a>
# Table of content
- The [`reads`](#reads) module
- The [`reference`](#reference) module
- The [`preprocess`](#preprocess) module
- The [`align`](#align) module
- The [`assemble`](#assemble) module
- The [`quantify`](#quantify) module
- The [`qc`](#qc) module
- The [`differential`](#differential) module (opt-in)

# Usage

The pipeline can run the entire workflow at once, but normally it is better to run one module after the other. Any
missing earlier step runs automatically. Add `-np` to a command for a dry run that only prints the commands.

```
# Everything but the optional module
bash run_Snakebite-RNAseq.sh all

# One module, with its report in Rreports/<module>.pdf
bash run_Snakebite-RNAseq.sh <module>

# One tool of a module
bash run_Snakebite-RNAseq.sh <module>__<tool>

# Only the report of a module
bash run_Snakebite-RNAseq.sh report_<module>
```

## Demo run

A fixed public dataset goes through the whole pipeline: stranded RNA-seq of baker's yeast in chemostats with and without oxygen, three biological
replicates each, 7.7 to 8.5 million read pairs per sample. Use it to see every step and result before you have data of your own, or to try a change on
something known.

```bash
# What would be downloaded, and from where
python3 workflow/scripts/setup_demo.py --list

# Make the project, download and check the files, write the sample sheet, the design and the settings. Run it on a login node, as it needs the network
python3 workflow/scripts/setup_demo.py --project /scratch/project_XXXXXXX/RNAseq_demo --account project_XXXXXXX
```

The script starts nothing. It ends with what is missing, and with the commands to go on with, which are the same as for any project.
[demo/README.md](../demo/README.md) describes the data, what to expect, and how to cite them.

## A good way through a project

1. `bash run_Snakebite-RNAseq.sh align` maps the reads. Read `Rreports/align.pdf`: are all libraries of the same type, and do most reads map?
2. `bash run_Snakebite-RNAseq.sh qc` counts the genes and judges the samples. Read `Rreports/qc.pdf`. Samples with `WARN` may need more reads, or may
   have poor RNA. A sample among those of another group may have been swapped.
3. Describe the groups in `config/design.tsv`, without the samples that you don't trust, and write the comparisons into `config/params.yaml`.
4. `bash run_Snakebite-RNAseq.sh differential` tests them.
5. `bash run_Snakebite-RNAseq.sh all` runs the rest, which is mainly the assembly of transcripts.

Decide about a sample by its quality and before you look at the differences. Leaving out samples until the result looks right makes the result wrong.

New samples can be added later: add them to `config/samples.tsv` and run the target again. Only their own steps and the joint ones run.

## The results to start from

| File | What it has |
|------|-------------|
| `results/qc/samples/samples.tsv` | One line per sample, with `PASS` or `WARN` and the reasons |
| `results/quantify/tables/gene_counts.tsv` | Read pairs of each gene in each sample, from featureCounts. Take these for your own tests |
| `results/quantify/tables/salmon_gene_tpm.tsv` | Expression of each gene in transcripts per million (TPM), for figures and to compare genes with each other |
| `results/quantify/tables/salmon_transcript_tpm.tsv` | The same for each transcript of the annotation |
| `results/quantify/tables/salmon_tximport.rds` | Counts and lengths of the genes for R, as the function `tximport` gives them |
| `results/assemble/gffcompare/transcripts.tsv` | All assembled transcripts, and whether each is known, a new isoform or a new gene |
| `results/assemble/merged/transcripts.gtf` | The same transcripts for a genome browser and for other tools |
| `results/differential/edger/genes/<comparison>.tsv` | All tested genes with the change, the p value and the false discovery rate |
| `results/align/bam/` | The alignments, which a genome browser such as IGV can open |
| `Rreports/` | A PDF for each module, and its tables and figures as files |

## Checking copied results

Each finished job also computes the md5 of its results. At the end of a run, they are in one list per tool folder, next to
the folder: `results/<module>/<tool>.md5`. After copying or moving results together with these lists, check them:

```
python3 $PIPELINEFOLDER/workflow/scripts/result_checksums.py check <copied folder>
```

To switch this off, set `result_checksums: "False"` in `config/config.yaml`.

<a name="reads"></a>
## 'reads'-module

Links the raw reads into `results/reads/` under the names `<sample_id>.<library_id>`, and checks them with FastQC. Some of FastQC's tests fail for every
good RNA library: the first bases aren't random, as the primers aren't, and many sequences are there more than once, as some genes are expressed strongly.

```
bash run_Snakebite-RNAseq.sh reads
```

Back to [Table of contents](#toc)

<a name="reference"></a>
## 'reference'-module

Prepares the genome and its genes, and does it only once per project:

- `reference__genome`: unpacks or links the genome, and makes its index.
- `reference__annotation`: checks that the annotation fits the genome, and stops if the two have no chromosome name in common, or if a gene ends behind its
  chromosome. It writes `genes.tsv` and `transcripts.tsv`, with the name, type, place and length of each. Genes that only have coding parts, as in many files of
  bacteria, get an exon, so that all tools can use them.
- `reference__gffread`: the sequences of the transcripts.
- `reference__star` and `reference__salmon`: the indexes. STAR needs about 10 times the size of the genome as memory.

```
bash run_Snakebite-RNAseq.sh reference
```

Back to [Table of contents](#toc)

<a name="preprocess"></a>
## 'preprocess'-module

- `preprocess__fastp`: removes adapters and poor reads, for each library.
- `preprocess__bowtie2`: maps the reads to each contaminant of `config/features.yaml`, one after the other, and goes on with those that don't map.
- `preprocess__clean`: the reads that are left, in `results/preprocess/clean/`, with FastQC.

```
bash run_Snakebite-RNAseq.sh preprocess
```

Back to [Table of contents](#toc)

<a name="align"></a>
## 'align'-module

- `align__star`: maps all libraries of a sample together, each with its own read group.
- `align__samtools`: sorts the alignments and counts them, in `results/align/bam/`.
- `align__strandedness`: finds out how the libraries are stranded, for `assemble`, `quantify` and `qc`.

```
bash run_Snakebite-RNAseq.sh align
```

The coverage along the genome for a browser isn't made by default, as it takes much space. It comes in reads per million, and for stranded
libraries in one file per strand:

```
bash run_Snakebite-RNAseq.sh align_extra
```

Back to [Table of contents](#toc)

<a name="assemble"></a>
## 'assemble'-module

- `assemble__stringtie`: assembles the transcripts of each sample, and merges them into one set together with the annotation.
- `assemble__gffcompare`: compares this set with the annotation. The column `kind` of `transcripts.tsv` has the result:

| `kind` | Meaning |
|--------|---------|
| `known` | The same introns as an annotated transcript, or a part of it |
| `new isoform` | Belongs to a known gene, with another combination of exons |
| `new gene` | Between the known genes, within an intron, or on the other strand of a gene |
| `artefact` | Probably no transcript of its own, such as RNA that isn't spliced yet, or the run-on behind a gene |

  `class_code` has the more exact [code of gffcompare](https://ccb.jhu.edu/software/stringtie/gffcompare.shtml).
- `assemble__gffread`: the sequences of these transcripts.

A new gene that has only one exon, or that is in one sample only, is mostly none. Look at it in a browser before you believe it.

```
bash run_Snakebite-RNAseq.sh assemble
```

Back to [Table of contents](#toc)

<a name="quantify"></a>
## 'quantify'-module

- `quantify__featurecounts`: the read pairs of each annotated gene, and of each assembled one.
- `quantify__salmon`: the expression of each annotated transcript, and of the genes as the sum of their transcripts (tximport).
- `quantify__stringtie`: the expression of each assembled transcript in all samples.

All tables are in `results/quantify/tables/`, with the names and types of the genes in the first columns and one column for each sample.

```
bash run_Snakebite-RNAseq.sh quantify
```

Back to [Table of contents](#toc)

<a name="qc"></a>
## 'qc'-module

- `qc__gatk`: how many bases are in exons, introns, between genes and in ribosomal RNA, the coverage along the transcripts, and duplicates.
- `qc__expression`: compares the samples by the expression of their genes: correlation, principal and independent components. It needs 3 samples or more, and 6 for the
  independent components.
- `qc__samples`: `results/qc/samples/samples.tsv`, with a verdict for each sample. `WARN` means that one of the limits in `config/params.yaml` is
  exceeded, that the type of the library is unclear or differs from the other samples, or that the sample is unlike the others. The column `reasons` says which.
- `qc__multiqc`: all quality reports in one page.

```
bash run_Snakebite-RNAseq.sh qc
```

Back to [Table of contents](#toc)

<a name="differential"></a>
## 'differential'-module

Tests which genes differ between groups, with edgeR. It is optional, as nobody but you knows the groups. It needs two things:

`config/design.tsv` describes the samples, see [Setup](03-Setup.md). `config/params.yaml` has the comparisons and the formula:

```
differential:
  edger:
    formula: "~ group"
    contrasts:
      treatment: "group,treated,control"
      recovery: "group,recovered,control"
```

A comparison has a name that you choose, and then the column, the group and the reference. A positive change means more in the group than in the reference.

- **Batches.** If the samples were prepared in several rounds, add the column to the formula: `"~ group + batch"`. Each batch needs samples of several groups.
  If all treated samples are in one batch, nobody can tell the two apart, and the pipeline stops and says so.
- **Pairs**, such as before and after from the same animal: add a column for the animal, `"~ group + animal"`.
- **Numbers**, such as the age, also have to be named in `numbers: "age"`. Otherwise each age counts as a group.
- **Two properties that act together**: make one column with both, such as `treated_female`, and compare its groups. Formulas with `*` don't work with `contrasts`.

With less than about 5 samples in a group, many of the genes that differ won't be found, and some of those that are found won't be found again in a new
experiment. `fold_change: 1.2` asks for genes that change more than 1.2 times, which is better than removing small changes afterwards.

```
bash run_Snakebite-RNAseq.sh differential
```

Back to [Table of contents](#toc)
