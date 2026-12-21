# Troubleshooting

- The log of a rule is next to its results. If a job failed, `<log>.try<N>` has the log of each attempt.
- SLURM's own output is in `.snakemake/slurm_logs/`.
- A container can't see a file: check the folders after `-B` in `run_Snakebite-RNAseq.sh`.
- `PIPELINE_DEBUG=1 bash run_Snakebite-RNAseq.sh <target>` also shows the settings of each rule.

## It stops before the first job

The message says which file and which setting to change. The most common ones are a FASTQ file that is in the sample sheet twice, a
`library_id` that is used twice within a sample, and a file of `config/features.yaml` that isn't there.

## `reference__annotation__prepare` fails

The genome and the annotation don't belong together. Either their chromosomes have different names, mostly `1` in one file and `chr1` in the other, or the
annotation is for another version of the genome. The log `results/reference/annotation/annotation.log` says which. Take both from the same source.

## `reference__star__index` runs out of memory

STAR needs about 10 bytes of memory for each base of the genome, so 30 GB for a mammal, and far more for large plant genomes. The next attempt gets more. If that
isn't enough, set `reference: star: extra` to `"--genomeSAsparseD 2"`, which halves the memory and makes the mapping slower.

## Few reads map

Look at the table in the report of `align` that says why.

- **Too short**: STAR aligned less than two thirds of the pair. Often the adapters are still there, so check the columns of the adapters in the sample sheet and the
  report of `preprocess`. Or the reads come from another species. Take some of them from `results/preprocess/clean/` and search for them with BLAST, or use Snakebite-QC.
- **Too many places**: mostly ribosomal RNA. Put it under `decontamination` in `config/features.yaml`.

## Many reads map, and few are counted

The report of `quantify` shows the reasons of featureCounts.

- **No gene** (`Unassigned_NoFeatures`): compare with the bases in introns and between the genes in the report of `qc`. Many in both come from DNA, many in introns only from total RNA. If
  both are low, look whether the type of the library is right.
- **Several genes** (`Unassigned_Ambiguity`): genes that overlap. High for unstranded libraries.
- **Several places** (`Unassigned_MultiMapping`): families of similar genes, or a genome with alternative haplotypes. Take the one without them.

## A sample is `unclear` or has another type than the others

See [Library types](05-Library-types.md).

## A sample is unlike the others

Look at its other numbers first. If it has few reads, many duplicates or broken RNA, this is the reason. If all of them are good, and it is among the samples of another group
in the heat map of `qc`, it may have been swapped. If one gene separates it, such as those of blood, the piece of tissue was different.

## `differential` stops

- "two of its columns say the same": two properties in the formula can't be told apart, such as a group whose samples were all in one batch. Remove one, and keep in mind that the
  difference can come from either.
- "needs more samples or a shorter formula": each property takes samples away from the estimate of the variation.

## No gene differs

Look at the PCA in the report of `qc`. If the groups aren't apart there, the difference is small compared with the variation between the samples. More samples help then, and more
reads don't. If another property separates the samples, put it into the formula.
