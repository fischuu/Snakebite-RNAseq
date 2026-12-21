#!/usr/bin/env python3
"""Make a table of the assembled transcripts and one of their genes from the output of gffcompare.

gffcompare gives each transcript a class code that says how it relates to the closest annotated one. This script sorts the codes into
groups that a person can use, and adds the annotated gene, where the transcript belongs to one.
https://ccb.jhu.edu/software/stringtie/gffcompare.shtml has the picture of all codes.
"""
import argparse
import csv
import re

ATTRIBUTE = re.compile(r'(\w+) "([^"]*)"')
KINDS = {
    "=": "known",  # The same introns as an annotated transcript
    "c": "known",  # A part of an annotated transcript
    "k": "new isoform",  # Contains an annotated transcript, and is longer
    "m": "new isoform",  # All introns are kept or fit
    "n": "new isoform",  # Some introns are kept
    "j": "new isoform",  # At least one junction is the same
    "o": "new isoform",  # Overlaps on the same strand
    "e": "artefact",  # One exon that reaches into an intron, probably RNA that isn't spliced yet
    "p": "artefact",  # Behind the end of a gene, probably a polymerase that ran on
    "s": "artefact",  # An intron on the wrong strand, probably a mistake of the mapping
    "r": "artefact",  # In a repeat
    "u": "new gene",  # Between the genes
    "i": "new gene",  # Within an intron
    "x": "new gene",  # On the other strand of a gene
    "y": "new gene",  # Has an annotated transcript in one of its introns
}
IN_THE_GENE = set("=ckmnjoe")


def read_transcripts(lines):
    """The transcripts of a GTF file of gffcompare as dictionaries, with the number and the length of their exons"""
    transcripts = {}
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        chromosome, _, kind, start, end, _, strand, _, text = line.rstrip("\n").split("\t")
        values = dict(ATTRIBUTE.findall(text))
        if kind == "transcript":
            transcripts[values["transcript_id"]] = dict(
                transcript_id=values["transcript_id"], gene_id=values["gene_id"], class_code=values.get("class_code", "u"),
                reference_transcript=values.get("cmp_ref", ""), chromosome=chromosome, start=int(start), end=int(end), strand=strand, exons=0, length=0,
            )
        elif kind == "exon":
            transcript = transcripts[values["transcript_id"]]
            transcript["exons"] += 1
            transcript["length"] += int(end) - int(start) + 1
    return list(transcripts.values())


def add_reference(transcripts, reference):
    """Add the kind of each transcript, and the annotated gene if the transcript belongs to one"""
    for transcript in transcripts:
        code = transcript["class_code"]
        transcript["kind"] = KINDS.get(code, "artefact")
        known = reference.get(transcript["reference_transcript"], {}) if code in IN_THE_GENE else {}
        transcript["reference_gene"] = known.get("gene_id", "")
        transcript["gene_name"] = known.get("gene_name", "")
        transcript["gene_biotype"] = known.get("gene_biotype", "")
    return transcripts


def genes_of(transcripts):
    """One row for each assembled gene. It is new if none of its transcripts belongs to an annotated gene"""
    genes = {}
    for t in transcripts:
        gene = genes.setdefault(t["gene_id"], dict(gene_id=t["gene_id"], names=[], references=[], biotypes=[], kinds=set(), chromosome=t["chromosome"],
                                                   start=t["start"], end=t["end"], strand=t["strand"], transcripts=0))
        for key, value in (("names", t["gene_name"]), ("references", t["reference_gene"]), ("biotypes", t["gene_biotype"])):
            if value and value not in gene[key]:
                gene[key].append(value)
        gene["kinds"].add(t["kind"])
        gene["start"], gene["end"] = min(gene["start"], t["start"]), max(gene["end"], t["end"])
        gene["transcripts"] += 1
    rows = []
    for gene in genes.values():
        kind = "known" if gene["references"] else "new gene" if "new gene" in gene["kinds"] else "artefact"
        rows.append(dict(
            gene_id=gene["gene_id"], gene_name=",".join(gene["names"]) or gene["gene_id"], gene_biotype=",".join(gene["biotypes"]) or "unknown",
            kind=kind, reference_gene=",".join(gene["references"]), chromosome=gene["chromosome"], start=gene["start"], end=gene["end"],
            strand=gene["strand"], transcripts=gene["transcripts"],
        ))
    return rows


def write_table(path, columns, rows):
    """Write dictionaries as a table with tabs"""
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(out, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gtf", required=True, help=".annotated.gtf of gffcompare")
    parser.add_argument("--reference", required=True, help="table of the annotated transcripts")
    parser.add_argument("--transcripts", required=True)
    parser.add_argument("--genes", required=True)
    args = parser.parse_args()

    with open(args.reference, newline="") as handle:
        reference = {row["transcript_id"]: row for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)}
    with open(args.gtf) as handle:
        transcripts = add_reference(read_transcripts(handle), reference)
    genes = genes_of(transcripts)
    write_table(args.transcripts, ["transcript_id", "gene_id", "gene_name", "gene_biotype", "kind", "class_code", "reference_transcript", "reference_gene",
                                   "chromosome", "start", "end", "strand", "exons", "length"], transcripts)
    write_table(args.genes, ["gene_id", "gene_name", "gene_biotype", "kind", "reference_gene", "chromosome", "start", "end", "strand", "transcripts"], genes)
    for name, rows in (("transcripts", transcripts), ("genes", genes)):
        counts = {kind: sum(row["kind"] == kind for row in rows) for kind in dict.fromkeys(KINDS.values())}
        print(f"{len(rows)} {name}: " + ", ".join(f"{number} {kind}" for kind, number in counts.items() if number))


if __name__ == "__main__":
    main()
