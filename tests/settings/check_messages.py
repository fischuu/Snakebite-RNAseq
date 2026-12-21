#!/usr/bin/env python3
"""Check that wrong settings stop the pipeline before the first job, with a message that says what to change.

Usage: check_messages.py <pipeline folder> [snakemake]

Each case is a dry run in a temporary project with the repository's configuration and one mistake. The first cases are
settings that are right, and have to pass. It needs Snakemake and PyYAML, but no containers and no data.
"""
import pathlib
import shutil
import subprocess
import sys
import tempfile

import yaml

SAMPLES = ("cow", "bull", "calf", "heifer")
HEADER = "sample_id\tlibrary_id\tforward_filename\treverse_filename\tforward_adapter\treverse_adapter\n"
SHEET = HEADER + "".join(f"{name}\tL001\treads/{name}_1.fq.gz\treads/{name}_2.fq.gz\t\t\n" for name in SAMPLES)
DESIGN = "sample_id\tgroup\tbatch\ncow\ttreated\ta\nbull\ttreated\tb\ncalf\tcontrol\ta\nheifer\tcontrol\tb\n"
CONTRAST = {"differential/edger/contrasts": {"treatment": "group,treated,control"}}


def put(settings, path, value):
    *parents, last = path.split("/")
    for key in parents:
        if settings.get(key) is None:
            settings[key] = {}
        settings = settings[key]
    settings[last] = value


# Name, changes (file: {path: value}, or the text of a file), target, and what the message has to contain (None if it passes)
CASES = [
    ("the defaults", {}, "all", None),
    ("contaminants", {"features.yaml": {"decontamination": {"rrna": "genome.fa.gz", "phix": "genome.fa.gz"}}}, "all", None),
    ("no contaminants at all", {"features.yaml": {"decontamination": {}}}, "all", None),
    ("a species without introns", {"params.yaml": {"align/star/introns": "False"}}, "all", None),
    ("a known type of the library", {"params.yaml": {"align/strandedness/library": "Reverse"}}, "all", None),
    ("the coverage", {}, "align_extra", None),
    ("a comparison", {"config/design.tsv": DESIGN, "params.yaml": CONTRAST}, "differential", None),
    ("a comparison with a batch and salmon", {"config/design.tsv": DESIGN, "params.yaml": {**CONTRAST, "differential/edger/formula": "~ group + batch", "differential/edger/counts": "salmon"}}, "differential", None),
    ("a design without some samples", {"config/design.tsv": DESIGN + "# a comment\n"}, "all", None),
    ("no sample sheet columns", {"config/samples.tsv": SHEET.replace("\t", " ")}, "all", "separated by tabs"),
    ("a sample sheet of version 1.0", {"config/samples.tsv": SHEET.replace("forward_filename", "read1").replace("reverse_filename", "read2")}, "all", "forward_filename was read1"),
    ("a space in a name", {"config/samples.tsv": SHEET.replace("cow\tL001", "my cow\tL001")}, "all", "Names in sample_id with other characters"),
    ("no library", {"config/samples.tsv": SHEET.replace("cow\tL001", "cow\t")}, "all", "Rows without sample_id or library_id"),
    ("a library twice", {"config/samples.tsv": SHEET + "cow\tL001\treads/x_1.fq.gz\treads/x_2.fq.gz\t\t\n"}, "all", "Duplicate (sample_id, library_id)"),
    ("a file twice", {"config/samples.tsv": SHEET + "cow\tL002\treads/bull_1.fq.gz\treads/x_2.fq.gz\t\t\n"}, "all", "same forward/reverse file"),
    ("no genome", {"features.yaml": {"genome": "nowhere.fa"}}, "all", "genome in features.yaml: nowhere.fa doesn't exist"),
    ("no genes", {"features.yaml": {"annotation": ""}}, "all", "annotation in features.yaml is empty"),
    ("genes as GFF3", {"features.yaml": {"annotation": "genes.gff3"}, "genes.gff3": ""}, "all", "has to be a GTF file"),
    ("no file for a contaminant", {"features.yaml": {"decontamination": {"rrna": "nowhere.fa"}}}, "all", "decontamination: rrna in features.yaml: nowhere.fa doesn't exist"),
    ("a contaminant with a wrong name", {"features.yaml": {"decontamination": {"E. coli": "genome.fa.gz"}}}, "all", "become names of folders"),
    ("a wrong switch", {"params.yaml": {"align/star/introns": "some"}}, "all", "align: star: introns"),
    ("a wrong type of the library", {"params.yaml": {"align/strandedness/library": "1"}}, "all", '"unstranded", "forward" or "reverse"'),
    ("another sample in the design", {"config/design.tsv": DESIGN + "horse\tcontrol\ta\n"}, "all", "not in the sample sheet: horse"),
    ("a design without tabs", {"config/design.tsv": DESIGN.replace("\t", " ")}, "all", "has to be sample_id"),
    ("an empty field in the design", {"config/design.tsv": DESIGN.replace("cow\ttreated", "cow\t")}, "all", "empty fields for: cow"),
    ("differential without comparisons", {}, "differential", "needs comparisons"),
    ("a comparison without a design", {"params.yaml": CONTRAST}, "differential", "0 of the samples in the design have group treated"),
    ("a comparison with a wrong group", {"config/design.tsv": DESIGN, "params.yaml": {"differential/edger/contrasts": {"a": "group,treatd,control"}}}, "differential", "have group treatd"),
    ("a comparison with two parts", {"config/design.tsv": DESIGN, "params.yaml": {"differential/edger/contrasts": {"a": "treated,control"}}}, "differential", "column,group,reference"),
    ("a formula with another column", {"config/design.tsv": DESIGN, "params.yaml": {**CONTRAST, "differential/edger/formula": "~ group + sex"}}, "differential", "the design has no sex"),
    ("other counts", {"params.yaml": {"differential/edger/counts": "kallisto"}}, "all", '"featurecounts" or "salmon"'),
]


def main():
    pipeline = pathlib.Path(sys.argv[1]).resolve()
    snakemake = sys.argv[2] if len(sys.argv) > 2 else "snakemake"
    failed = 0
    for name, changes, target, expected in CASES:
        with tempfile.TemporaryDirectory() as folder:
            project = pathlib.Path(folder)
            shutil.copytree(pipeline / "config", project / "config")
            (project / "reads").mkdir()
            for sample in (*SAMPLES, "x"):
                for read in "12":
                    (project / f"reads/{sample}_{read}.fq.gz").touch()
            for file in ("genome.fa.gz", "genes.gtf.gz"):
                (project / file).touch()
            (project / "config/samples.tsv").write_text(SHEET)
            changes = {"features.yaml": {}, **changes}
            changes["features.yaml"] = {"genome": "genome.fa.gz", "annotation": "genes.gtf.gz", **changes["features.yaml"]}
            for file, change in changes.items():
                if isinstance(change, str):
                    (project / file).write_text(change)
                    continue
                settings = yaml.safe_load((project / "config" / file).read_text())
                for path, value in change.items():
                    put(settings, path, value)
                (project / "config" / file).write_text(yaml.safe_dump(settings))
            run = subprocess.run(
                [snakemake, "-s", str(pipeline / "workflow/Snakefile"), "--configfile", "config/config.yaml", "--config",
                 f"pipeline_folder={pipeline}/", "--cores", "8", "-n", "--quiet", "rules", "--", target],
                cwd=project, capture_output=True, text=True)
            output = run.stdout + run.stderr
            good = run.returncode == 0 if expected is None else run.returncode != 0 and expected in output
            print(f"{'ok    ' if good else 'FAILED'} {name}", flush=True)
            if not good:
                failed += 1
                print("       " + "\n       ".join(output.strip().splitlines()[-12:]))
    print("All messages are right" if not failed else f"{failed} cases failed")
    sys.exit(1 if failed else 0)


main()
