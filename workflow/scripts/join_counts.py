#!/usr/bin/env python3
"""Join the files of all samples into one table: a row for each gene or transcript, and a column for each sample.

The first columns come from the annotation table, so that the result can be read without it. The samples are in the order of the files,
and get the names of these files.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

ATTRIBUTE = re.compile(r'(\w+) "([^"]*)"')
FRONT = ("transcript_id", "gene_id", "gene_name", "gene_biotype", "kind", "class_code", "reference_gene")


def read_featurecounts(lines):
    """{gene: count} from the output of featureCounts for one BAM file, which has the count in its last column"""
    counts = {}
    for line in lines:
        if not line.startswith(("#", "Geneid\t")):
            fields = line.rstrip("\n").split("\t")
            counts[fields[0]] = fields[-1]
    return counts


def read_stringtie(lines):
    """{transcript: TPM} from a GTF file of StringTie"""
    values = {}
    for line in lines:
        if line.startswith("#") or line.split("\t", 3)[2:3] != ["transcript"]:
            continue
        attributes = dict(ATTRIBUTE.findall(line))
        values[attributes["transcript_id"]] = attributes.get("TPM", "0")
    return values


READERS = {"featurecounts": read_featurecounts, "stringtie": read_stringtie}


def join(annotation, samples):
    """Rows of the joined table: the annotation's first columns, then the value of each sample, or 0

    annotation: the rows of the table as dictionaries. samples: {name: {id: value}}. The id is the first column.
    """
    front = [column for column in annotation[0] if column in FRONT] if annotation else ["gene_id"]
    yield [*front, *samples]
    for row in annotation:
        yield [*(row[column] for column in front), *(values.get(row[next(iter(row))], "0") for values in samples.values())]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--from", dest="source", required=True, choices=READERS)
    parser.add_argument("--annotation", required=True, help="table whose first column has the ids of the rows")
    parser.add_argument("--output", required=True)
    parser.add_argument("files", nargs="+")
    args = parser.parse_args()

    with open(args.annotation, newline="") as handle:
        annotation = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    samples = {}
    for file in args.files:
        with open(file) as handle:
            samples[Path(file).stem] = READERS[args.source](handle)
    known = {row[next(iter(row))] for row in annotation}
    for name, values in samples.items():
        strange = [key for key in values if key not in known]
        if strange:
            sys.exit(f"{name} has {len(strange)} ids that {args.annotation} doesn't have, such as {strange[0]}. Were the files made from different annotations?")
    with open(args.output, "w") as out:
        for row in join(annotation, samples):
            print(*row, sep="\t", file=out)
    print(f"{len(annotation)} rows and {len(samples)} samples")


if __name__ == "__main__":
    main()
