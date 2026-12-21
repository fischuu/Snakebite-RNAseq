# Requirements

- A Linux system with SLURM
- Snakemake 9 with the SLURM executor plugin (`snakemake-executor-plugin-slurm`)
- Singularity or Apptainer

Snakemake downloads the containers at the first start.

# Installation

```
# Go to the folder where you would like to keep the pipeline
cd <folder>

git clone https://github.com/fischuu/Snakebite-RNAseq.git

# The folder of the pipeline, for the commands below
export PIPELINEFOLDER=$(pwd)/Snakebite-RNAseq
```

# Creating a project

```
# Each data set gets a project folder of its own
mkdir -p <project folder>
cd <project folder>

cp -r $PIPELINEFOLDER/config .
cp $PIPELINEFOLDER/run_Snakebite-RNAseq.sh .
mkdir -p reads resources/reference
```

# Reference files

Two files are needed: the genome as FASTA, and its genes as GTF. **Take both from the same source and the same release**, as other sources name the
chromosomes differently. The module `reference` checks this first, and stops if they don't fit.

- **The genome without alternative haplotypes.** With them, many genes are there twice, and a read that fits both copies counts for neither. At Ensembl, take
  `primary_assembly`. If there is none, the genome has no such sequences, and `toplevel` is right.
- **The annotation as GTF**, and not GFF3. Ensembl, GENCODE and NCBI have both.

## Cattle

The genome ARS-UCD2.0 with the genes of Ensembl, about 0.9 GB together:

```
cd resources/reference
release=https://ftp.ensembl.org/pub/release-116
wget $release/fasta/bos_taurus/dna/Bos_taurus.ARS-UCD2.0.dna_sm.toplevel.fa.gz
wget $release/gtf/bos_taurus/Bos_taurus.ARS-UCD2.0.116.gtf.gz
cd ../..
```

In `config/features.yaml`:

```
genome: "resources/reference/Bos_taurus.ARS-UCD2.0.dna_sm.toplevel.fa.gz"
annotation: "resources/reference/Bos_taurus.ARS-UCD2.0.116.gtf.gz"
```

## Human

About 1.1 GB together:

```
cd resources/reference
release=https://ftp.ensembl.org/pub/release-116
wget $release/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
wget $release/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
cd ../..
```

## Other species

[Ensembl](https://www.ensembl.org/info/data/ftp/index.html) and [Ensembl Genomes](https://ensemblgenomes.org/) have files with the same names for
most animals, plants, fungi and bacteria.

# Ribosomal RNA and other contaminants (optional)

Libraries with poly(A) selection have a few percent of ribosomal RNA, and it disturbs little. In libraries where it was removed (total RNA), its share differs from
sample to sample, and then it is better to take out the rest. These files of [SortMeRNA](https://github.com/sortmerna/sortmerna) have representative sequences of
SILVA and Rfam for all animals, plants and fungi, about 40 MB:

```
cd resources/reference
rrna=https://raw.githubusercontent.com/sortmerna/sortmerna/v4.3.4/data/rRNA_databases
for file in silva-euk-18s-id95 silva-euk-28s-id98 rfam-5.8s-database-id98 rfam-5s-database-id98; do
    wget $rrna/$file.fasta
done
cat silva-euk-*.fasta rfam-*.fasta > rrna_eukaryotes.fa
cd ../..
```

For bacteria and archaea, the files are called `silva-bac-16s-id90`, `silva-bac-23s-id98`, `silva-arc-16s-id95` and `silva-arc-23s-id98`.

Any other FASTA file can be a contaminant as well, such as the genome of a bacterium from the laboratory, or PhiX, which Illumina adds to
control the sequencing:

```
cd resources/reference
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/819/615/GCF_000819615.1_ViralProj14015/GCF_000819615.1_ViralProj14015_genomic.fna.gz
cd ../..
```

In `config/features.yaml`, with names that you choose:

```
decontamination:
  rrna: "resources/reference/rrna_eukaryotes.fa"
  phix: "resources/reference/GCF_000819615.1_ViralProj14015_genomic.fna.gz"
```

If a contaminant is the genome of a species with introns, such as a fungus, set `preprocess: bowtie2: extra: "--local"` in `config/params.yaml`. Bowtie 2
doesn't know introns, and with this option it also finds reads that fit only in part, because they go over a junction.

Leave out species that share sequences with yours. Removing the reads of another mammal would remove most of your own.

# Next steps

[Setup](03-Setup.md)
