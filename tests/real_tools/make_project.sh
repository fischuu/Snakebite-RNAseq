#!/usr/bin/env bash
# Make a project for run.sh: simulated reads (tests/data/make_data.py) and the settings that fit them.
# Usage: make_project.sh <new folder> [read pairs per sample]. Set PYTHON if python3 has no PyYAML
set -euo pipefail
pipeline="$(cd "$(dirname "$0")/../.." && pwd -P)"
python="${PYTHON:-python3}"
"$python" "$pipeline/tests/data/make_data.py" "$@"
project=$(cd "$1" && pwd -P)

for file in "$pipeline"/config/* "$pipeline/config/.docker.yml"; do
    case "$file" in */samples.tsv | */design.tsv | */README.md) ;; *) cp -r "$file" "$project/config/" ;; esac
done
"$python" - "$project" <<'PYTHON'
import pathlib, sys, yaml

config = pathlib.Path(sys.argv[1]) / "config"


def change(name, edit):
    path = config / name
    values = yaml.safe_load(path.read_text())
    edit(values)
    path.write_text("---\n" + yaml.safe_dump(values, sort_keys=False))


def main_settings(values):
    # As small as this computer, with the second set a bit larger so that a retry is a difference
    for name, resources in values["resource_sets"].items():
        resources["cpus"] = {"small": 1, "part": 1}.get(name, 4)
        resources["mem_mb"] = {"small": 3000, "part": 4000}.get(name, 7000)


def features(values):
    values["decontamination"] = {"rrna": "resources/reference/rrna.fa", "bacterium": "resources/reference/bacterium.fa.gz"}


def parameters(values):
    values["align"]["star"]["max_intron"] = 5000
    # What is right for a genome of 160 genes
    values["qc"]["samples"].update(min_pairs=15000, min_genes=120)
    values["qc"]["expression"]["genes"] = 100
    values["quantify"]["salmon"]["samplings"] = 5
    values["differential"]["edger"].update(formula="~ group + batch", contrasts={"treatment": "group,treated,control"})


change("config.yaml", main_settings)
change("features.yaml", features)
change("params.yaml", parameters)
PYTHON
echo "The project is ready in $project"
