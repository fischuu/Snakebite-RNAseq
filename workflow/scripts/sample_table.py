#!/usr/bin/env python3
"""One row per sample with its main numbers from all modules, and a verdict with the reasons.

A sample beyond a limit gets WARN. Nothing is removed because of it, as only a person can say whether a sample is still of use.
"""
import argparse
import csv
import json
from pathlib import Path


def read_sheet(path):
    """{sample: [libraries]} in the order of the sample sheet"""
    samples = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader((line for line in handle if line.strip() and not line.startswith("#")), delimiter="\t"):
            samples.setdefault(row["sample_id"], []).append(row["library_id"])
    return samples


def read_star_log(path):
    """Read pairs that went in, and those that fit one place, several, too many, or none, from Log.final.out of STAR"""
    values = {}
    with open(path) as handle:
        for line in handle:
            name, bar, value = line.partition("|")
            if bar:
                values[name.strip()] = value.strip()
    pairs, one, several, too_many = (int(values[name]) for name in (
        "Number of input reads", "Uniquely mapped reads number", "Number of reads mapped to multiple loci", "Number of reads mapped to too many loci"))
    return dict(pairs=pairs, one=one, several=several, too_many=too_many, none=pairs - one - several - too_many)


def read_picard(path):
    """The first row of numbers in a metrics file of Picard, as {column: text}"""
    with open(path) as handle:
        lines = [line.rstrip("\n") for line in handle]
    start = next(number for number, line in enumerate(lines) if line.startswith("## METRICS CLASS"))
    return dict(zip(lines[start + 1].split("\t"), lines[start + 2].split("\t")))


def number(text):
    """A number, or None for an empty field or Picard's question mark"""
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def percent(part, whole):
    """A share in percent, or None if there is nothing to divide by"""
    return 100 * part / whole if whole else None


def read_pairs(path):
    """The lines of a file with a name and a value in each"""
    with open(path) as handle:
        return dict(line.rstrip("\n").split("\t", 1) for line in handle if "\t" in line)


def read_genes_detected(path, least=10):
    """{sample: number of genes with at least so many read pairs} from the joined table of counts"""
    with open(path, newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        names = next(rows)
        detected = dict.fromkeys(names, 0)
        for row in rows:
            for name, value in zip(names[3:], row[3:]):
                detected[name] += float(value) >= least
    return {name: detected[name] for name in names[3:]}


def row_of(sample, libraries, results, contaminants, genes, outliers):
    """All numbers of one sample"""
    fastp = [json.loads((results / f"preprocess/fastp/{sample}.{library}_fastp.json").read_text())["summary"] for library in libraries]
    raw = sum(numbers["before_filtering"]["total_reads"] for numbers in fastp) // 2
    trimmed = sum(numbers["after_filtering"]["total_reads"] for numbers in fastp) // 2
    removed = {}
    for contaminant in contaminants:
        removed[contaminant] = sum(int(read_pairs(results / f"preprocess/bowtie2/{contaminant}/{sample}.{library}.tsv")["removed"]) for library in libraries)
    star = read_star_log(results / f"align/star/{sample}.Log.final.out")
    strands = read_pairs(results / f"align/strandedness/{sample}.tsv")
    metrics = read_picard(results / f"qc/rnaseq_metrics/{sample}.rnaseq_metrics.txt")
    duplicates = read_picard(results / f"qc/duplicates/{sample}.duplicates.txt")
    summary = read_pairs(results / f"quantify/featurecounts/{sample}.tsv.summary")
    counted = int(summary["Assigned"])
    salmon = json.loads((results / f"quantify/salmon/{sample}/aux_info/meta_info.json").read_text())

    def share(column):
        value = number(metrics.get(column))
        return None if value is None else 100 * value

    coding, utr = share("PCT_CODING_BASES"), share("PCT_UTR_BASES")
    five_to_three = number(metrics.get("MEDIAN_5PRIME_TO_3PRIME_BIAS"))
    return {
        "sample_id": sample,
        "libraries": len(libraries),
        "raw_pairs": raw,
        "trimmed_pct": percent(raw - trimmed, raw),
        # A name of their own, as a contaminant is often called rrna, and there is another share of ribosomal RNA below
        **{f"removed_{name}_pct": percent(pairs, trimmed) for name, pairs in removed.items()},
        "clean_pairs": star["pairs"],
        "mapped_pairs": star["one"],
        "mapped_pct": percent(star["one"], star["pairs"]),
        "several_places_pct": percent(star["several"], star["pairs"]),
        "unmapped_pct": percent(star["none"] + star["too_many"], star["pairs"]),
        "library_type": strands["detected"],
        "forward_pct": number(strands["forward_pct"]),
        "exonic_pct": None if coding is None or utr is None else coding + utr,
        "intronic_pct": share("PCT_INTRONIC_BASES"),
        "intergenic_pct": share("PCT_INTERGENIC_BASES"),
        "rrna_pct": share("PCT_RIBOSOMAL_BASES"),
        "bias": 1 / five_to_three if five_to_three else None,
        "duplicates_pct": share_of(duplicates.get("PERCENT_DUPLICATION")),
        "library_size": number(duplicates.get("ESTIMATED_LIBRARY_SIZE")),
        "counted_pairs": counted,
        "counted_pct": percent(counted, star["one"]),
        "salmon_mapped_pct": number(salmon.get("percent_mapped")),
        "genes": genes.get(sample, 0),
        "median_correlation": number(outliers.get(sample, {}).get("median_correlation")),
        "outlier": outliers.get(sample, {}).get("outlier", "no"),
    }


def share_of(text):
    """A share from 0 to 1 as percent"""
    value = number(text)
    return None if value is None else 100 * value


def reasons_for(row, limits, used):
    """Why a person should look at this sample. A number that is missing is no reason"""
    def below(column, limit):
        return row[column] is not None and row[column] < limits[limit]

    def above(column, limit):
        return row[column] is not None and row[column] > limits[limit]

    found = []
    if below("mapped_pairs", "min_pairs"):
        found.append(f"only {row['mapped_pairs'] / 1e6:.1f} million mapped pairs")
    if below("mapped_pct", "min_mapped"):
        found.append(f"{row['mapped_pct']:.0f}% of the pairs map to one place")
    if below("exonic_pct", "min_exonic"):
        found.append(f"only {row['exonic_pct']:.0f}% of the bases are in exons")
    if above("intergenic_pct", "max_intergenic"):
        found.append(f"{row['intergenic_pct']:.0f}% of the bases are between the genes, so there can be DNA in the sample")
    if above("rrna_pct", "max_rrna"):
        found.append(f"{row['rrna_pct']:.0f}% ribosomal RNA")
    if above("duplicates_pct", "max_duplicates"):
        found.append(f"{row['duplicates_pct']:.0f}% duplicates")
    if above("bias", "max_bias"):
        found.append(f"the 3' ends have {row['bias']:.1f} times the coverage of the 5' ends, so the RNA can be broken")
    if below("genes", "min_genes"):
        found.append(f"only {row['genes']} genes with 10 pairs or more")
    if row["library_type"] == "unclear":
        found.append("it isn't clear how the library is stranded")
    elif row["library_type"] != used:
        found.append(f"the library is {row['library_type']}, and it was counted as {used}")
    if row["outlier"] == "yes":
        found.append("its expression is unlike that of the other samples")
    return found


def add_mixed_types(rows):
    """Say it if a sample has another type of library than most. Such samples come from another kit, or they were mixed up"""
    types = [row["library_type"] for row in rows if row["library_type"] != "unclear"]
    if len(set(types)) < 2:
        return
    usual = max(set(types), key=types.count)
    if 2 * types.count(usual) <= len(types):
        return
    for row in rows:
        if row["library_type"] not in (usual, "unclear"):
            row["reasons"] = "; ".join(filter(None, [row["reasons"], f"the library is {row['library_type']}, and most others are {usual}"]))
            row["verdict"] = "WARN"


def shown(value):
    """A field of the table: nothing for a missing number, and three digits are enough"""
    if value is None:
        return ""
    return f"{value:.3f}" if isinstance(value, float) and value != int(value) else f"{value:.0f}" if isinstance(value, float) else str(value)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sheet", required=True, help="the sample sheet")
    parser.add_argument("--results", required=True, type=Path, help="the folder results of the project")
    parser.add_argument("--output", required=True)
    parser.add_argument("--limits", nargs="+", required=True, help="name=value")
    parser.add_argument("--contaminants", nargs="*", default=[])
    args = parser.parse_args()

    limits = {name: float(value) for name, value in (entry.split("=") for entry in args.limits)}
    genes = read_genes_detected(args.results / "quantify/tables/gene_counts.tsv")
    with open(args.results / "qc/expression/samples.tsv", newline="") as handle:
        outliers = {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}

    rows = []
    for sample, libraries in read_sheet(args.sheet).items():
        row = row_of(sample, libraries, args.results, args.contaminants, genes, outliers)
        found = reasons_for(row, limits, read_pairs(args.results / f"align/strandedness/{sample}.tsv")["used"])
        row["verdict"] = "WARN" if found else "PASS"
        row["reasons"] = "; ".join(found)
        rows.append(row)
    add_mixed_types(rows)
    for row in rows:
        print(f"{row['verdict']} {row['sample_id']}: {row['reasons'] or 'all within the limits'}")
    with open(args.output, "w") as out:
        print(*rows[0], sep="\t", file=out)
        for row in rows:
            print(*map(shown, row.values()), sep="\t", file=out)


if __name__ == "__main__":
    main()
