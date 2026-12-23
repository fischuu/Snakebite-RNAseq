# Demo run

A fixed public dataset that goes through the whole pipeline. Use it to see every step and every result before you have data of your own,
and to try a change of the pipeline or of the cluster on something known.

```bash
python3 workflow/scripts/setup_demo.py --list
python3 workflow/scripts/setup_demo.py \
    --project /scratch/project_XXXXXXX/RNAseq_demo \
    --account project_XXXXXXX
```

The first command shows what would be downloaded. The second one makes the project folder as for any project, downloads the reads and the
references on the computer where you call it, so on a login node, checks them, and writes the sample sheet, the design and the settings. It
starts nothing: it ends with the commands to go on with. If a download breaks, call it again with the same folder.

**In Snakekeeper**, the button **Demo** of this pipeline does all of this and starts the run when everything is there. It offers the runs of
`runs.tsv`: `all` and `core`. By hand, `--run <name>` prepares one of them.

## The data

Baker's yeast (*Saccharomyces cerevisiae*, strain CEN.PK113-7D) with and without oxygen, from the European Nucleotide Archive (ENA), study
[PRJNA531619](https://www.ebi.ac.uk/ena/browser/view/PRJNA531619): "Young Genes are More Responsive to Environmental Stress than Ancient
Genes in Budding Yeasts". The study grew three species of yeast in chemostats, under standard conditions and under several kinds of stress. In a
chemostat, all cultures grow at the same speed, so the difference between two groups isn't one of growth. The demo takes two conditions of
*S. cerevisiae*, with all three biological replicates of each:

| Run | Sample | Group | Name in the study | Read pairs | Bases |
|-----|--------|-------|-------------------|------------|-------|
| [SRR8933537](https://www.ebi.ac.uk/ena/browser/view/SRR8933537) | aerobic_1 | aerobic | SCEstan1 | 7,821,325 | 1.18 Gb |
| [SRR8933536](https://www.ebi.ac.uk/ena/browser/view/SRR8933536) | aerobic_2 | aerobic | SCEstan2 | 8,485,968 | 1.28 Gb |
| [SRR8933535](https://www.ebi.ac.uk/ena/browser/view/SRR8933535) | aerobic_3 | aerobic | SCEstan3 | 8,389,148 | 1.27 Gb |
| [SRR8933512](https://www.ebi.ac.uk/ena/browser/view/SRR8933512) | anaerobic_1 | anaerobic | SCEanaer1 | 7,729,208 | 1.17 Gb |
| [SRR8933511](https://www.ebi.ac.uk/ena/browser/view/SRR8933511) | anaerobic_2 | anaerobic | SCEanaer2 | 8,484,354 | 1.28 Gb |
| [SRR8933506](https://www.ebi.ac.uk/ena/browser/view/SRR8933506) | anaerobic_3 | anaerobic | SCEanaer3 | 7,820,071 | 1.18 Gb |

ENA calls the first group "Standard Chemostat" and the second one "Anaerobic Chemostat". The name aerobic is ours, for the group that isn't
anaerobic. Illumina NextSeq 500, 2 x 75 or 76 bases, poly(A) selection, with the kit TruSeq mRNA Stranded HT. The demo takes the files whole.

The genome is the reference R64-1-1 of strain S288C, with its genes, both from Ensembl release 116. The file of the genes has the number 63 in its
name, which is the matching release of Ensembl Genomes. The ribosomal RNA to remove comes from two files of SortMeRNA 4.3.4, with
representative sequences of SILVA for the 18S and 28S rRNA of all animals, plants and fungi.

Why these data: the genome of yeast has only 12 million bases, so the index is small and the mapping fast. The libraries are stranded, and the paper
names the kit, so the type that the pipeline finds can be checked. And what yeast does without oxygen is well known, so you can tell whether the
list of genes makes sense.

## Cite the data

If you show results of this demo, cite the data and not only the pipeline:

- Doughty TW, Domenzain I, Millan-Oropeza A, Montini N, de Groot PA, Pereira R, Nielsen J, Henry C, Daran JG, Siewers V, Morrissey JP (2020).
  Stress-induced expression is enriched for evolutionarily young genes in diverse budding yeasts. Nature Communications 11: 2144.
  https://doi.org/10.1038/s41467-020-16073-3
- The reads: European Nucleotide Archive, study PRJNA531619 (SRP193133), runs SRR8933506, SRR8933511, SRR8933512, SRR8933535, SRR8933536 and
  SRR8933537. https://www.ebi.ac.uk/ena/browser/view/PRJNA531619
- The genome: Engel SR, Dietrich FS, Fisk DG, et al. (2014). The reference genome sequence of Saccharomyces cerevisiae: then and now.
  G3 Genes|Genomes|Genetics 4(3): 389-398. https://doi.org/10.1534/g3.113.008995
- The ribosomal RNA: Quast C, Pruesse E, Yilmaz P, et al. (2013). The SILVA ribosomal RNA gene database project: improved data processing and
  web-based tools. Nucleic Acids Research 41(D1): D590-D596. https://doi.org/10.1093/nar/gks1219
- The selection of these sequences: Kopylova E, Noé L, Touzet H (2012). SortMeRNA: fast and accurate filtering of ribosomal RNAs in
  metatranscriptomic data. Bioinformatics 28(24): 3211-3217. https://doi.org/10.1093/bioinformatics/bts611

The paper names PRJNA531619 as the place of its reads. Data in ENA can be used without restrictions, see
https://www.ebi.ac.uk/ena/browser/about/data-reuse .

## What you need

- The demo brings the reads, the genome, the genes and the ribosomal RNA. No other database or reference has to be installed by hand.
- Snakemake, its SLURM plugin and Apptainer, as in `docs/02-Installation.md`. The containers are loaded at the first start, which needs a network
  on the computer where you start the pipeline.
- 4.2 GB for the downloads, and room for the containers and the results. Nobody has measured these yet. 50 GB is a cautious guess.

The demo changes these settings of the project:

| Setting | Value | Why |
|---------|-------|-----|
| `genome`, `annotation` | the files of the demo | The names of the files in `resources/reference/` |
| `decontamination` | `rrna_18s`, `rrna_28s` | Two contaminants, so that this step has something to do |
| `align: star: max_intron` | 10000 | The value for fungi in `docs/05-Library-types.md`. The longest annotated intron has 2,483 bases |
| `qc: duplicates: distance` | 100 | NextSeq 500 has no patterned flow cell |
| `qc: samples: min_pairs` | 5000000 | Each sample has 8 million pairs, so the default of 10 million would give a warning for all |
| `qc: samples: min_genes` | 5000 | Yeast has 7,127 annotated genes, and the default of 8,000 is for an animal |
| `differential: edger: contrasts` | `anaerobic` | The group anaerobic against the group aerobic |

## Run it

The script prints the commands. The whole pipeline and the comparison of the groups, which isn't part of `all`:

```bash
bash run_Snakebite-RNAseq.sh all
bash run_Snakebite-RNAseq.sh differential
```

One module after the other works too: `reads`, `reference`, `preprocess`, `align`, `assemble`, `quantify`, `qc`, and then `differential`.
`align_extra` isn't part of `all` either. It writes the coverage along the genome for a browser.

The jobs ask for the resources of `config/config.yaml`, which are made for large genomes. For yeast they are far too much, but they work.

## What to expect

**The demo has not been run on a cluster yet**, so there are no expected numbers to compare with. What was tried is a quick look at the first 140,000
forward reads of each sample, without the tools of the pipeline: pieces of 25 bases were looked up in the annotated transcripts.

`Rreports/` gets one PDF for each module. From the paper, and from that quick look, you should see:

- **Library type**: `reverse` for all six samples, as the kit of the paper keeps the strand with dUTP. In the quick look, 78 to 82 % of the forward
  reads were on the opposite strand of a gene, and about 1 % on the strand of the gene.
- **Ribosomal RNA**: little, about 1 % of the reads, as the libraries have poly(A) selection.
- **Similarity of the samples**: the two groups are clearly apart.
- **Groups**: many genes differ. A positive change means more without oxygen. In the quick look, these known genes changed:
  - more without oxygen: `DAN1`, `TIR1`, `TIR3` and `TIR4` (proteins of the cell wall), `AUS1` (uptake of sterols), `HEM13` (heme) and `COX5B`
  - less without oxygen: `ADH2`, `ACS1` and `ALD4` (use of ethanol and acetate), `JEN1` (uptake of lactate) and `CYC1` (respiration)
- **Assembly**: mostly known transcripts. Few genes of yeast have introns, and the annotation has hardly any untranslated ends, so
  neighbouring genes can become one transcript, and some bases count as between the genes although they belong to one.

If `DAN1` and `ADH2` change the other way round, the groups are mixed up. If they don't change at all, something is wrong with the counts.

## Limits

- Three replicates for each group are the least for a useful test. More would find more genes with small changes.
- The reads are from the strain CEN.PK113-7D, and the genome is from S288C. The two are close, but a gene that only one
  of them has is missing or empty.
- Yeast can't show everything: it has 380 annotated introns, so junctions, isoforms and the second mapping of STAR have little to do.
- Each sample has one library, so the merging of lanes isn't shown.
- The names of the reads at ENA don't have the place on the flow cell any more. So optical duplicates can't be told
  from the others, and the setting for their distance should have no effect here.
- Only the 18S and 28S rRNA is removed. A little 5S, 5.8S and mitochondrial rRNA can stay.
- Time and memory of a run on yeast say nothing about a run on a genome that is 200 times larger.
