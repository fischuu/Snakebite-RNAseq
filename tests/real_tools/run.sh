#!/usr/bin/env bash
# Run targets of the real pipeline, with its real containers, in a test project on a computer that has Docker but no
# Apptainer. Usage: run.sh <project> <target> [more options of Snakemake]
#   tests/real_tools/make_project.sh <project> makes the project. Set SNAKEMAKE if the snakemake to use isn't the first one in
#   the PATH, CORES for the number of cores (default 8), and DOCKER_MEMORY for the memory of a container (default 7g).
set -euo pipefail
project=$(cd "$1" && pwd -P); shift
pipeline="$(cd "$(dirname "$0")/../.." && pwd -P)"
export PROJECT="$project" PIPELINE="$pipeline" PATH="$pipeline/tests/real_tools/shim:$PATH"
cd "$project"
"${SNAKEMAKE:-snakemake}" -s "$pipeline/workflow/Snakefile" \
    --configfile config/config.yaml --config "pipeline_folder=$pipeline/" --cores "${CORES:-8}" \
    --use-singularity --singularity-prefix docker_images --latency-wait 5 --scheduler greedy --printshellcmds "$@"
