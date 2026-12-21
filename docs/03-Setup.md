# Setting up the pipeline

All settings are in the project folder, so the pipeline folder stays as it is.

## run_Snakebite-RNAseq.sh

Starts the pipeline. Set `projectFolder`, the folders for Apptainer, and check that the folders after `-B` include all folders
that the project reads from.

## config/samples.tsv

A table with tabs between the columns, one row per library, which mostly is a lane:

| Column | Content |
|--------|---------|
| `sample_id` | Name of the sample. The same in `config/design.tsv` |
| `library_id` | Name of the lane or library, such as `L001`. It has to be unique within a sample |
| `forward_filename`, `reverse_filename` | The FASTQ files, gzipped |
| `forward_adapter`, `reverse_adapter` | The adapters. If they are empty, fastp only finds them where the two reads of a pair overlap, which is nearly everywhere |

Don't join the lanes of a sample before. The pipeline maps them together, and keeps apart which read came from which lane.

Two libraries of one sample have to be made with the same kind of kit. If one is stranded and the other isn't, the sample is
unclear, see [Library types](05-Library-types.md).

With the reads in the folder `reads/`, this script writes the table:

```
bash $PIPELINEFOLDER/workflow/scripts/createSampleSheet.sh
```

It knows the names of Illumina (`cow01_S1_L001_R1_001.fastq.gz` is the sample `cow01` with the library `S1_L001`) and of ENA
(`ERR123_1.fastq.gz`). `--help` shows its options for other names, and `--adapters nextera` sets the other common adapters.

## config/design.tsv

The groups of the samples, with tabs between the columns. Without groups, leave the file as it is, and everything but the module `differential` works.

```
sample_id	group	batch
cow01	treated	first
cow02	treated	second
cow03	control	first
cow04	control	second
```

Each column after `sample_id` is a property with a name that you choose. The first one gives the colours in the reports. A sample that
isn't in this file is still mapped, counted and judged, but the tests don't use it. This is the way to leave out a poor sample.

## config/features.yaml

The genome, its genes and the contaminants, see [Installation](02-Installation.md).

## config/config.yaml

`pipeline_folder` is the folder of the pipeline. `result_checksums` says whether each job writes the md5 of its results. `resource_sets` has the sizes of the
SLURM jobs. The defaults are for CSC's Roihu, so check them on another system. The smallest, `tiny`, is for steps that take seconds.
`test_error: "True"` adds the rule `test_error`, which fails on purpose, to try out retries on a cluster. It is for developers, and off without the line.

## config/escalation.yaml

Which resource sets each rule tries. When a job fails, the next one is a new job with the next set.

## config/params.yaml

The parameters of the tools, with a comment for each. The defaults suit poly(A) libraries of an animal or a plant with Illumina reads from 75 bases.
These depend on your data:

| Setting | When to change it |
|---------|-------------------|
| `align: strandedness: library` | Only if `auto` can't decide. The report of `align` shows what it found |
| `align: star: introns` | `"False"` for bacteria, and for contigs of a metagenome |
| `align: star: max_intron` | Less for small genomes, such as 10000 for fungi |
| `reference: star: overhang` | The read length minus 1, for reads shorter than 75 bases |
| `assemble: stringtie: extra` | `"-N"` for total RNA |
| `qc: duplicates: distance` | 100 for older sequencers without a patterned flow cell (HiSeq 2500, MiSeq, NextSeq 500) |
| `qc: samples` | The limits for `WARN`. `min_pairs`, `min_genes` and `min_exonic` depend most on the species and the library |
| `differential: edger` | The formula and the comparisons, see [Usage](04-Usage.md#differential) |

[Library types](05-Library-types.md) has complete settings for total RNA, for old samples, and for species without introns.

## config/profiles/

The SLURM settings of each cluster. Set `slurm_account` to your project.

# Next steps

[Usage](04-Usage.md)
