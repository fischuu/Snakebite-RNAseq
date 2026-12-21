#!/usr/bin/env python3
"""Compare the results of a test project with what make_data.py put into its reads.

Usage: check_results.py <project>. Needs only Python. Prints one line per check, and ends with 1 if one fails.
The limits leave room for what short reads can't show, such as a transcript with few of them.
"""
import pathlib
import re
import sys

SAMPLES = [f"ctrl{n}" for n in range(1, 5)] + [f"treat{n}" for n in range(1, 5)]
failed = []


def check(name, good, shown):
    print(f"{'ok    ' if good else 'FAILED'} {name}: {shown}")
    if not good:
        failed.append(name)


def table(path):
    lines = [line.rstrip("\n").split("\t") for line in open(path)]
    return [dict(zip(lines[0], line)) for line in lines[1:]]


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [0.0] * len(values)
    position = 0
    while position < len(order):
        end = position
        while end < len(order) and values[order[end]] == values[order[position]]:
            end += 1
        for index in order[position:end]:
            result[index] = (position + end - 1) / 2
        position = end
    return result


def correlation(first, second):
    """Spearman's"""
    first, second = ranks(first), ranks(second)
    middle = (len(first) - 1) / 2
    above = sum((a - middle) * (b - middle) for a, b in zip(first, second))
    return above / (sum((a - middle) ** 2 for a in first) * sum((b - middle) ** 2 for b in second)) ** 0.5


def transcripts_of(path):
    """{transcript: (chromosome, strand, introns, start, end)} of a GTF file"""
    exons = {}
    for line in open(path):
        fields = line.rstrip("\n").split("\t")
        if len(fields) == 9 and fields[2] == "exon":
            name = re.search(r'transcript_id "([^"]+)"', fields[8])[1]
            exons.setdefault(name, (fields[0], fields[6], []))[2].append((int(fields[3]), int(fields[4])))
    result = {}
    for name, (chromosome, strand, places) in exons.items():
        places.sort()
        result[name] = (chromosome, strand, tuple((a[1], b[0]) for a, b in zip(places, places[1:])), places[0][0], places[-1][1])
    return result


def reads_and_samples(project, rows):
    """What the sample table says about the problems that single samples have"""
    types = {name: row["library_type"] for name, row in rows.items()}
    check("type of the libraries", all(types[s] == ("forward" if s == "treat4" else "reverse") for s in SAMPLES), types)
    values = {name: float(row["removed_rrna_pct"]) for name, row in rows.items()}
    check("ribosomal RNA is removed (about 15%)", all(12 < value < 17 for value in values.values()), values)
    values = {name: float(row["removed_bacterium_pct"]) for name, row in rows.items()}
    check("the bacterium is in treat3 only (10%)", 8 < values["treat3"] < 12 and all(value < 0.5 for name, value in values.items() if name != "treat3"), values)
    values = {name: float(row["mapped_pct"]) for name, row in rows.items()}
    check("the clean reads map", all(value > 90 for value in values.values()), values)
    check("both libraries of ctrl2 are used", (rows["ctrl2"]["libraries"], rows["ctrl2"]["raw_pairs"]) == ("2", rows["ctrl1"]["raw_pairs"]), rows["ctrl2"]["raw_pairs"])
    values = {name: float(row["duplicates_pct"]) for name, row in rows.items()}
    check("duplicates in treat2 (25%)", 18 < values["treat2"] < 35 and max(value for name, value in values.items() if name != "treat2") < 15, values)
    values = {name: float(row["bias"]) for name, row in rows.items()}
    check("broken RNA in ctrl4", values["ctrl4"] > 3 and all(value < 2 for name, value in values.items() if name != "ctrl4"), values)
    values = {name: float(row["exonic_pct"]) for name, row in rows.items()}
    check("DNA in ctrl4", min(values, key=values.get) == "ctrl4", values)
    reasons = {name: row["reasons"] for name, row in rows.items() if row["verdict"] != "PASS"}
    check("a note for ctrl4 and treat4", {"ctrl4", "treat4"} <= set(reasons), reasons)


def expression(project, truth):
    for name in ("gene_counts", "salmon_gene_counts"):
        rows = {row["gene_id"]: row for row in table(project / f"results/quantify/tables/{name}.tsv")}
        known = [row for row in truth if row["kind"] == "known"]
        missing = [row["gene_id"] for row in known if row["gene_id"] not in rows]
        similar = {s: round(correlation([float(rows[r["gene_id"]][s]) for r in known], [float(r[s]) for r in known]), 3) for s in SAMPLES} if not missing else {}
        check(f"{name}: the order of the genes", not missing and min(similar.values()) > 0.95, similar or missing[:5])
        # Without treat2, whose reads are there more than once, and which the truth counts only once
        found = {s: round(sum(float(rows[r["gene_id"]][s]) for r in known) / sum(float(r[s]) for r in known), 2) for s in SAMPLES if s != "treat2"}
        check(f"{name}: the share of the reads that count", all(0.75 < value < 1.1 for value in found.values()), found)


def assembly(project, truth):
    real, rows = transcripts_of(project / "truth/all.gtf"), table(project / "results/assemble/gffcompare/transcripts.tsv")
    found = transcripts_of(project / "results/assemble/merged/transcripts.gtf")
    kinds = {row["transcript_id"]: row["kind"] for row in rows}
    chains = {}
    for name, (chromosome, strand, introns, *_) in found.items():
        if introns:
            chains[chromosome, strand, introns] = name
    isoforms = (project / "truth/new_isoforms.txt").read_text().split()
    right = [name for name in isoforms if kinds.get(chains.get(real[name][:3])) == "new isoform"]
    check("new isoforms with the right introns", len(right) >= 0.7 * len(isoforms), f"{len(right)} of {len(isoforms)}")
    new = [row["gene_id"] for row in truth if row["kind"] == "new"]
    right = [gene for gene in new if any(kinds.get(chains.get(value[:3])) == "new gene" for name, value in real.items() if name.startswith(gene + "."))]
    check("new genes with the right introns", len(right) >= len(new) - 1, f"{len(right)} of {len(new)}")
    invented = [row["transcript_id"] for row in rows if row["kind"] == "new gene" and row["exons"] != "1"
                and not any(value[0] == row["chromosome"] and value[3] < int(row["end"]) and value[4] > int(row["start"]) for value in real.values())]
    check("no new genes with introns where there is nothing", not invented, invented[:5] or "none")


def differences(project, truth):
    rows = {row["gene_id"]: row for row in table(project / "results/differential/edger/genes/treatment.tsv")}
    real = {row["gene_id"]: "up" if float(row["change"]) > 1 else "down" for row in truth if float(row["change"]) != 1}
    called = {gene: row["direction"] for gene, row in rows.items() if row["direction"] != "no"}
    right = [gene for gene, direction in real.items() if called.get(gene) == direction]
    check("genes that differ", len(right) >= len(real) - 2, f"{len(right)} of {len(real)}")
    wrong = {gene: direction for gene, direction in called.items() if real.get(gene) != direction}
    check("few others are called", len(wrong) <= 3, wrong or "none")


def main():
    project = pathlib.Path(sys.argv[1])
    truth = table(project / "truth/genes.tsv")
    reads_and_samples(project, {row["sample_id"]: row for row in table(project / "results/qc/samples/samples.tsv")})
    expression(project, truth)
    assembly(project, truth)
    if (project / "results/differential/edger/genes/treatment.tsv").exists():
        differences(project, truth)
    modules = ["reads", "reference", "preprocess", "align", "assemble", "quantify", "qc"]
    missing = [name for name in modules if not (project / f"Rreports/{name}.pdf").is_file()]
    check("a report for each module", not missing, missing or "all there")
    print(f"{len(failed)} checks failed" if failed else "Everything that was put into the data was found")
    sys.exit(1 if failed else 0)


main()
