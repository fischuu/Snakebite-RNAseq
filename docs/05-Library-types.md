# Library types

The defaults suit libraries with poly(A) selection from good RNA of an animal or a plant. This page says what to change for other data. All settings are in
`config/params.yaml`, if nothing else is said.

## Which strand?

| Type | Which read has the sequence of the RNA | Examples |
|------|----------------------------------------|----------|
| `reverse` | The second | Kits with dUTP, so most stranded ones: TruSeq Stranded, NEBNext Ultra II Directional |
| `forward` | The first | Some kits with ligation to the RNA, such as ScriptSeq |
| `unstranded` | Half of each | TruSeq RNA without "Stranded", SMART-Seq with Nextera |

You don't have to know it. `results/align/strandedness/` has the result for each sample, and the report of `align` a figure. If it says `unclear`:

- Between 55% and 80% of the reads fit one strand. Mostly a stranded library with DNA in it. The report of `qc` then shows many bases between the genes. The sample is
  counted as unstranded. If you know the type, set `align: strandedness: library`, which then holds for all samples.
- There are too few reads on genes. The sample failed, or the annotation is for something else.

If samples of one project have different types, each is counted in its own way. Compare them with care, as the two kits differ in more than the strand.

## Total RNA (ribosomal RNA removed)

These libraries also have RNA without poly(A), and much RNA that isn't spliced yet. So fewer reads are in exons, often about half of them.

```
assemble:
  stringtie:
    extra: "-N"  # Takes the RNA that isn't spliced yet into account
qc:
  samples:
    min_exonic: 25
```

Put ribosomal RNA under `decontamination` in `config/features.yaml`, see [Installation](02-Installation.md), as its rest differs from sample to sample.

Don't put libraries with poly(A) selection and total RNA into one comparison. The method would be the largest difference between them.

## Old, poor or fixed samples

In broken RNA, libraries with poly(A) selection only have the 3' ends of the transcripts. The column `bias` of the sample table shows it. Such samples can still be used for
genes, if all of them are alike, but hardly for transcripts. So use `gene_counts.tsv` and ignore what `assemble` found.

If the samples differ in this, put the number into the design and the formula. Copy the column `bias` from `results/qc/samples/samples.tsv` into
`config/design.tsv`, and set:

```
differential:
  edger:
    formula: "~ group + bias"
    numbers: "bias"
```

This can't help if all samples of one group are poor.

## Short reads

For reads with less than 75 bases, such as 2 x 50:

```
reference:
  star:
    overhang: 49  # The read length minus 1
  salmon:
    kmer: 23
```

## Small genomes with introns

In fungi and other species with small genomes, introns are short and genes are close together:

```
align:
  star:
    max_intron: 10000
```

## Bacteria and archaea

```
align:
  star:
    introns: "False"
```

- The annotation has to be a GTF file, where `gene_id` names the genes. Ensembl Genomes has one for most species. Genes that only have `CDS` lines are fine.
- Use the ribosomal RNA of bacteria as contaminant, see [Installation](02-Installation.md).
- Neighbouring genes of bacteria are often on one RNA (operons), so one transcript of `assemble` can have several genes. Take the counts of the annotated
  genes.

## Metatranscriptomes

Reads of a whole community can be mapped to the contigs of a metagenome, with `introns: "False"` as for bacteria. This was the mode `meta` up to version 1.0. The
genome is then the FASTA file of the contigs, and the annotation has the genes that were predicted on them. The output of Prodigal becomes a GTF file with:

```
awk -F '\t' -v OFS='\t' '$3 == "CDS" {
    split($9, parts, /[=;_]/)
    $9 = "gene_id \"" $1 "_" parts[3] "\"; transcript_id \"" $1 "_" parts[3] "\";"
    print
}' genes.gff > genes.gtf
```

The genes get the names that Prodigal gives them in its protein file, so they fit to annotations of these proteins.

Two things are different from one species: a gene can have more reads because it is more active, or because there is more of the species. And most limits in
`qc: samples` don't fit.

## Data that don't fit

- **UMIs**: the pipeline doesn't use them. Take them out of the reads before, or they count as bases of the RNA. `preprocess: fastp: extra` can do it, with fastp's
  options `--umi`, `--umi_loc` and `--umi_len`.
- **3' kits** such as QuantSeq, and **single reads**: not supported.

# Next steps

[Troubleshooting](10-Troubleshooting.md)
