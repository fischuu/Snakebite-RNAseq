# Tests

Checks to run when you change the pipeline.

| Test | What it proves | What it needs |
|------|----------------|---------------|
| `functions/run.py --prove`, `functions/run.R --prove` | Every function of the pipeline does what it should, and a test notices if one does nothing. See `functions/README.md` | Python with pandas, R with the packages of the reports |
| `reports/check_module_targets.py <pipeline folder> [snakemake]` | The target of each module makes its own report and no other, without a loop, in a dry run | Snakemake |
| `resources/check_resource_sets.py [config] [escalation]` | Every resource set fits the published limits of CSC's Roihu, and every set in `escalation.yaml` exists | PyYAML |
| `settings/check_messages.py <pipeline folder> [snakemake]` | Wrong settings stop the pipeline before the first job, with a message that says what to change | Snakemake, PyYAML |
| `real_tools/run.sh <project> <targets>` | The pipeline works from the reads to the reports with its real containers | Docker, Snakemake |
| `real_tools/check_results.py <project>` | The results of such a run are right: the types of the libraries, the counts, the new transcripts, the genes that differ and so on that were put into the data | Python |

The resource escalation and the checksums of the results are shared by all Snakebite pipelines. Their
tests are in Snakebite-Holoruminant-MetaG (`tests/escalation/`, `tests/result_checksums/`).

## The run with the real tools

`data/make_data.py` simulates four control and four treated samples with a genome of about a million bases and 160 genes. 20 genes differ 4 times, 6 genes and 12 isoforms aren't
in the annotation, and several samples have a problem of their own: another type of library, broken RNA with DNA, bacteria, duplicates. So every answer is known.

```bash
bash tests/real_tools/make_project.sh <new folder>
bash tests/real_tools/run.sh <new folder> all differential
python3 tests/real_tools/check_results.py <new folder>
```

`make_project.sh` needs PyYAML (`PYTHON=<path>` for another Python), and `run.sh` takes `SNAKEMAKE=<path>` and `CORES=<n>`.
`shim/singularity` stands in for Apptainer and starts the containers with Docker, without a network, as on a compute node.

On a Mac with an Apple chip, Docker imitates an Intel processor. This makes the run slow, and MultiQC can't work there at all. So the
stand-in writes a placeholder for it, and only MultiQC is then not tested.

**State of 2026-12-21:** the simulated project went through all 224 jobs with the real containers on a Mac with an Apple chip, in 33 minutes, and `check_results.py`
found everything that was put into the data. Only MultiQC was the placeholder. The run found one problem that the earlier stand-ins couldn't show: STAR was far too slow
as the mapper of the contaminants, and missed most ribosomal RNA in a database of similar sequences, so Bowtie 2 does that step now (see `CLAUDE.md`).

What a run with simulated data can't show in any case: how the tools do with real genomes, the resources of the jobs, and everything about SLURM.
