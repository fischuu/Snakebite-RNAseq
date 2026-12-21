#!/usr/bin/env python3
"""Check the genes of an annotation against the genome, and write what the later steps need from them.

The annotation is a GTF file of Ensembl, NCBI, GENCODE or a similar source. They agree on most of the format, and this script takes
care of the rest, so that no later rule has to:
- GENCODE writes gene_type for what the others call gene_biotype, and NCBI writes gene for gene_name
- NCBI has exons without a transcript_id
- The genes of bacteria from NCBI have a CDS, but no exon. They get one, as all tools here count reads in exons
- Lines on sequences that the genome doesn't have are left out, as gffread stops at them

Only the standard library is used.
"""
import argparse
import collections
import gzip
import re
import sys

ATTRIBUTE = re.compile(r'(\w+) "([^"]*)"')
RIBOSOMAL = {"rRNA", "Mt_rRNA"}


def open_text(path):
    """Open a plain or gzipped text file for reading, by its content and not by its name"""
    with open(path, "rb") as handle:
        packed = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if packed else open(path)


def read_fai(path):
    """The sequences of the genome in their order, as {name: length}"""
    with open(path) as handle:
        return {line.split("\t")[0]: int(line.split("\t")[1]) for line in handle if line.strip()}


def features(path, wanted=None):
    """The lines of a GTF file as (fields, attributes), without comments"""
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                sys.exit(f"Line {number} of {path} has {len(fields)} columns, and a GTF file has 9: {line[:200]}")
            if wanted is None or fields[2] in wanted:
                yield fields, dict(ATTRIBUTE.findall(fields[8]))


def merged_length(intervals):
    """Number of bases in intervals that can overlap. Start and end are both part of an interval"""
    total, last = 0, 0
    for start, end in sorted(intervals):
        total += max(0, end - max(start - 1, last))
        last = max(last, end)
    return total


def read_genes(path, genome):
    """Genes and transcripts of the annotation, and what was found on the way

    Returns {gene_id: {...}}, {transcript_id: {...}} and a Counter. Exons and coding parts are lists of (start, end).
    """
    genes, transcripts, seen = {}, {}, collections.Counter()
    missing, contigs = set(), set()
    for fields, values in features(path):
        chromosome, _, kind, start, end, _, strand, _, _ = fields
        contigs.add(chromosome)
        if chromosome not in genome:
            missing.add(chromosome)
            seen["lines_left_out"] += 1
            continue
        gene_id = values.get("gene_id")
        if not gene_id:
            seen["lines_without_gene_id"] += 1
            continue
        start, end = int(start), int(end)
        if end > genome[chromosome]:
            sys.exit(
                f"{gene_id} ends at {chromosome}:{end}, and this sequence of the genome has only {genome[chromosome]} bases. The"
                " annotation belongs to another version of the genome."
            )
        gene = genes.setdefault(gene_id, dict(name="", biotype="", chromosome=chromosome, strand=strand, start=start, end=end, transcripts=set()))
        gene["name"] = gene["name"] or values.get("gene_name") or values.get("gene") or ""
        gene["biotype"] = gene["biotype"] or values.get("gene_biotype") or values.get("gene_type") or ""
        if gene["chromosome"] == chromosome:
            gene["start"], gene["end"] = min(gene["start"], start), max(gene["end"], end)
        if kind not in ("exon", "CDS"):
            continue
        if kind == "exon" and not values.get("transcript_id"):
            seen["exons_without_transcript"] += 1
        transcript_id = values.get("transcript_id") or gene_id
        transcript = transcripts.setdefault(transcript_id, dict(gene_id=gene_id, chromosome=chromosome, strand=strand, exon=[], CDS=[]))
        if (transcript["chromosome"], transcript["strand"]) != (chromosome, strand):
            seen["transcripts_in_two_places"] += 1
            continue
        transcript[kind].append((start, end))
        gene["transcripts"].add(transcript_id)

    if not contigs:
        sys.exit(f"{path} has no genes")
    if contigs == missing:
        sys.exit(
            "The genome and the annotation have no sequence name in common. The genome has "
            f"{', '.join(list(genome)[:5])}, ..., and the annotation {', '.join(sorted(contigs)[:5])}, ... Take both from the same source."
        )
    if missing:
        print(f"WARNING: {len(missing)} of {len(contigs)} sequences of the annotation are not in the genome, and their {seen['lines_left_out']} lines"
              f" are left out: {', '.join(sorted(missing)[:10])}{', ...' if len(missing) > 10 else ''}")
    for transcript in transcripts.values():
        if not transcript["exon"]:
            transcript["exon"] = list(transcript["CDS"])
            transcript["made"] = True
            seen["exons_made_from_cds"] += 1
    if not transcripts:
        sys.exit(f"{path} has neither exons nor coding sequences, so there is nothing to count reads in")
    return genes, transcripts, seen


def write_gtf(path, output, genome, transcripts):
    """The annotation for all tools: without what the genome doesn't have, and with an exon for every transcript"""
    with open(output, "w") as out:
        for fields, values in features(path):
            if fields[0] not in genome or not values.get("gene_id"):
                continue
            if fields[2] in ("exon", "CDS") and not values.get("transcript_id"):
                kept = re.sub(r'\s*transcript_id "";?', "", fields[8]).strip()
                fields[8] = f'transcript_id "{values["gene_id"]}"; {kept}'
            print(*fields, sep="\t", file=out)
            transcript_id = values.get("transcript_id") or values["gene_id"]
            if fields[2] == "CDS" and transcripts[transcript_id].get("made"):
                print(*fields[:2], "exon", *fields[3:7], ".", fields[8], sep="\t", file=out)


def refflat_line(transcript_id, transcript):
    """A transcript in the format refFlat of UCSC, which counts from 0 and which Picard reads"""
    exons = sorted(transcript["exon"])
    start, end = exons[0][0] - 1, exons[-1][1]
    coding = sorted(transcript["CDS"])
    coding_start, coding_end = (coding[0][0] - 1, coding[-1][1]) if coding else (end, end)
    return "\t".join(map(str, (
        transcript["gene_id"], transcript_id, transcript["chromosome"], transcript["strand"], start, end, coding_start, coding_end, len(exons),
        "".join(f"{first - 1}," for first, _ in exons), "".join(f"{last}," for _, last in exons),
    )))


def interval_list(genome, genes, transcripts):
    """The exons of the genes for ribosomal RNA in the format of Picard, whose header lists all sequences of the genome"""
    yield "@HD\tVN:1.6\tSO:coordinate"
    for name, length in genome.items():
        yield f"@SQ\tSN:{name}\tLN:{length}"
    order = {name: number for number, name in enumerate(genome)}
    rows = {
        (order[transcripts[t]["chromosome"]], start, end, transcripts[t]["chromosome"], transcripts[t]["strand"], gene_id)
        for gene_id, gene in genes.items() if gene["biotype"] in RIBOSOMAL
        for t in gene["transcripts"] for start, end in transcripts[t]["exon"]
    }
    for _, start, end, chromosome, strand, gene_id in sorted(rows):
        yield f"{chromosome}\t{start}\t{end}\t{strand if strand in '+-' else '+'}\t{gene_id}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("annotation", "fai", "gtf", "genes", "transcripts", "refflat", "rrna", "summary"):
        parser.add_argument(f"--{name}", required=True)
    args = parser.parse_args()

    genome = read_fai(args.fai)
    genes, transcripts, seen = read_genes(args.annotation, genome)
    write_gtf(args.annotation, args.gtf, genome, transcripts)

    counted = {gene_id: gene for gene_id, gene in genes.items() if gene["transcripts"]}
    with open(args.genes, "w") as out:
        print("gene_id", "gene_name", "gene_biotype", "chromosome", "start", "end", "strand", "length", "transcripts", sep="\t", file=out)
        for gene_id, gene in counted.items():
            exons = [exon for t in gene["transcripts"] for exon in transcripts[t]["exon"]]
            print(gene_id, gene["name"] or gene_id, gene["biotype"] or "unknown", gene["chromosome"], gene["start"], gene["end"], gene["strand"],
                  merged_length(exons), len(gene["transcripts"]), sep="\t", file=out)
    with open(args.transcripts, "w") as out:
        print("transcript_id", "gene_id", "gene_name", "gene_biotype", "length", "exons", sep="\t", file=out)
        for transcript_id, transcript in transcripts.items():
            gene = genes[transcript["gene_id"]]
            print(transcript_id, transcript["gene_id"], gene["name"] or transcript["gene_id"], gene["biotype"] or "unknown",
                  merged_length(transcript["exon"]), len(transcript["exon"]), sep="\t", file=out)
    with open(args.refflat, "w") as out:
        for transcript_id, transcript in transcripts.items():
            print(refflat_line(transcript_id, transcript), file=out)
    with open(args.rrna, "w") as out:
        for line in interval_list(genome, counted, transcripts):
            print(line, file=out)

    numbers = {
        "sequences": len(genome),
        "bases": sum(genome.values()),
        "genes": len(counted),
        "transcripts": len(transcripts),
        "transcripts_with_introns": sum(len(t["exon"]) > 1 for t in transcripts.values()),
        "rrna_genes": sum(gene["biotype"] in RIBOSOMAL for gene in counted.values()),
        "genes_without_biotype": sum(not gene["biotype"] for gene in counted.values()),
        **{key: seen[key] for key in ("lines_left_out", "lines_without_gene_id", "exons_without_transcript", "exons_made_from_cds", "transcripts_in_two_places")},
    }
    with open(args.summary, "w") as out:
        for key, value in numbers.items():
            print(key, value, sep="\t", file=out)
            print(f"{key}: {value}")
    if not numbers["rrna_genes"]:
        print("WARNING: no gene has the biotype rRNA, so the share of ribosomal RNA can't be measured with the annotation")
    if seen["transcripts_in_two_places"]:
        print(f"WARNING: {seen['transcripts_in_two_places']} exons belong to a transcript that has others on another sequence or strand. They are left out of the tables")


if __name__ == "__main__":
    main()
