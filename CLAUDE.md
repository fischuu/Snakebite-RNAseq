# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Paired short reads of bulk RNA to the expression of genes and transcripts: fastp, removal of contaminants (Bowtie 2), STAR, StringTie with
gffcompare, featureCounts, salmon, quality of the samples, and edgeR as the optional module `differential`. Snakebite-RNAseq is a Snakemake
pipeline on the shared Snakebite architecture. It runs on HPC (SLURM) with every tool in a container (`config/.docker.yml`).

**The pipeline follows the Snakebite standard** for layout, syntax and philosophy. Its written rules are in
`../Snakebite-standard/skill/references/`. When something isn't described there, look at how the other pipelines do it. These parts are
shared by all of them: `workflow/rules/helpers/`, `workflow/rules/report/__functions__.smk`, `workflow/scripts/result_checksums.py`,
`workflow/scripts/R/render_report.R`, `report_helpers.R`, and the lower half of `workflow/Snakefile`. Don't fix a mistake in them only
here: `sync.py` in `Snakebite-standard` carries a fix to all pipelines.

## Part of Snakepit

This repository is one part of Snakepit: the Snakebite pipelines, Snakekeeper, Snakenest and the website snakep.it. A change here can need
changes in the others. The guidelines for all parts are in the repository `Snakebite-standard`, which belongs next to this one:

| In `../Snakebite-standard/` | Is |
|---|---|
| `CHANGE_MAP.md` | What else changes when something changes. Read it before you change something that others could notice |
| `skill/references/` | The written rules of the pipelines: layout, rules, configuration, checks |
| `python3 check.py --fast` | Looks whether all parts still fit together. Run it after such a change |
| `python3 sync.py` | Carries the code that all pipelines share. Don't copy it by hand |

If it isn't there, clone it next to this repository. If you have no access to it, say in the description of your change which shared files you touched.

## Running the pipeline

```bash
bash run_Snakebite-RNAseq.sh <module_or_rule> [snakemake args...]

# dry run (always do this first when editing rules)
bash run_Snakebite-RNAseq.sh <module_or_rule> -np
```

Modules, in the order of the pipeline: `reads` → `reference` → `preprocess` → `align` → `assemble` → `quantify` → `qc` → `differential`. A single tool runs as `<module>__<tool>`.

## Conventions

- `workflow/rules/folders.smk` has every output path. A rule never spells out `results/...` itself.
- Rule names are `<module>__<tool>__<action>`. `<module>__<tool>` only collects the outputs of its tool, and `<module>` those
  of its tools and the report.
- Every rule takes threads and resources from `esc("...", "<its own name>")`, and has a line in `config/escalation.yaml`.
  No `retries:` on a rule: the loop at the end of the Snakefile sets them, one attempt per resource set.
- Logs are next to the results, benchmarks in `benchmark/` there. `debug "..."` lines show the settings of a rule with
  `PIPELINE_DEBUG=1`.
- Don't name a Python variable `report` in a Snakemake file, as Snakemake takes it for its keyword.
- The version is the first entry of `CHANGELOG`. Every change adds an entry there, newest first.
- `demo/` is the demo of the pipeline: a fixed public dataset that goes through all of it. `demo/files.tsv` has the files with their
  addresses and checksums, `demo/samples.tsv` the sample sheet, `demo/settings.tsv` the settings that differ from `config/`, and
  `demo/README.md` what the data are and how to cite them. `workflow/scripts/setup_demo.py` makes a project from it on a login node. It
  is no rule, as compute nodes may have no network. The script and `tests/functions/test_demo.py` are shared by all pipelines. If a setting or a column
  of the sample sheet gets another name, change the demo too: the test sets up a project with it.
- `docs/pipeline.yaml` says what the pipeline and each module are for, and http://snakep.it is made from it. Change it when a module is
  added, a result moves or the tests get further. Its text is public.

## Design decisions

- **The type of the library is a result and not a setting.** `align__strandedness__detect` writes `results/align/strandedness/<sample_id>.tsv`, which has it in the
  words of each tool (featureCounts 0/1/2, StringTie `--fr`/`--rf`, Picard). Each rule that needs it reads its line with `awk`. A new tool gets its own line in `WORDS` of
  `strandedness.py`. Salmon is the exception, as it finds it out itself (`A`), so the report can compare both.
- **Contaminants are mapped with Bowtie 2 and not with STAR.** STAR counts a read beyond `--outFilterMultimapNmax` as unmapped, so much ribosomal RNA passes as clean. Tried on 2026-12-20
  with the real tools and 2,000 simulated pairs, 301 of them ribosomal: against 2,000 similar sequences, Bowtie 2 found all 301 in 8 to 11 seconds of CPU time, STAR 93 with its defaults and with a limit of 10,000 places, and all only with
  `--winAnchorMultimapNmax 10000` in 30 seconds. With the 40 sequences of the test data, STAR needed 212 seconds. `preprocess__bowtie2__build` also turns U into T, as SILVA writes U.
- **`preprocess__clean__link` makes one link per job.** Snakemake touches each output after a job, which also moves the time of the input if it is a hard link. With both reads in one
  job, output 1 was older than input 2, and the job failed.
- **Libraries are trimmed one by one and mapped together.** `clean_reads_of_sample()` and `read_groups()` have to give the libraries in the same order.
- **Salmon works alone and not on STAR's alignments**, so that the two can be compared. The genome is in its index as a decoy.
- **The tools read `results/reference/annotation/annotation.gtf`**, never the user's file. `prepare_annotation.py` leaves out chromosomes that the genome doesn't have, and gives genes
  with only `CDS` lines an exon. `genes.tsv` and `transcripts.tsv` next to it are the names and types for all later tables.
- **`join_counts.py` takes the rows from an annotation table**, so each table has all genes in the same order, and an id that isn't in the annotation stops it.
- **StringTie's merge needs `-F 0`.** Only `-T` (TPM) limits the expression then, as our setting says.
- **The sample comparison doesn't read the design.** Otherwise each change of `design.tsv` would calculate it again, and it has to judge the samples without knowing the groups.
- **ICS is our own code** (`ics_axes()`, cov and cov4), as the container of edgeR doesn't have the package. It gives the same as `ICS::ics2` with these two scatters.
- **Saturation is a formula and no subsampling.** `expected_found()` calculates how many genes or junctions a part of the reads would find.
- **edgeR with `legacy = FALSE`.** This is the method of edgeR 4, and an older edgeR has another default.
- **Duplicates are counted and never removed.**
- **BioContainers have BusyBox.** In their containers, `gzip`, `sort`, `awk`, `grep` and others know only short options, so write
  `gzip -dc` and not `gzip --decompress --stdout`. Only rules with `docker["python"]` have the GNU tools. This isn't seen in a dry run.
- **Left out on purpose:** single reads, UMIs, splicing tests, the search for other species (Snakebite-QC does it), and functions of genes. `docs/01-Overview.md` says it to the users.

## Reports

`workflow/rules/report/<module>.smk` renders `workflow/scripts/R/<module>.Rmd` with the functions of `report_helpers.R`. They use
`pdflatex` and may not need the network. If a rule's output changes, change the parser in its report too.

## Tests

**Every function has a test.** After changing or adding one, run `python3 tests/functions/run.py --prove` (needs pandas) and
`Rscript tests/functions/run.R --prove`, and see `tests/functions/README.md` for how to write a test.
The other tests are in `tests/README.md`.
