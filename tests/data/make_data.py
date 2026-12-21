#!/usr/bin/env python3
"""Make a project with simulated RNA reads, whose answers are all known. Usage: make_data.py <new folder> [read pairs per sample]

A genome of about a million bases has 160 annotated genes, with introns, and some of them with two isoforms. Put into the data, for
tests/real_tools/check_results.py to find again:

- 20 genes whose expression differs 4 times between control and treated
- 6 genes and 12 isoforms that the annotation doesn't have
- ribosomal RNA, 15% of all reads. Its reference has 40 almost equal copies, written with U, as in the database SILVA
- reads of a bacterium in one sample
- all libraries are stranded in reverse, only treat4 is forward, as if made with another kit
- ctrl4 has broken RNA, with reads only from the 3' ends, and a fifth of its reads are from DNA
- ctrl2 has two libraries, and treat2 has every third read pair twice
- short fragments, so that the reads run into the adapters

The name of each read pair says where it comes from: number:kind:transcript or sequence:start:length:strand. Only the standard library
is used, and the same numbers come out every time.
"""
import gzip
import random
import sys
from pathlib import Path

LENGTH = 100
ADAPTERS = ("AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT")
SAMPLES = [f"ctrl{n}" for n in range(1, 5)] + [f"treat{n}" for n in range(1, 5)]
COMPLEMENT = str.maketrans("ACGTU", "TGCAA")
random.seed(20261220)


def sequence(length, gc=0.45):
    return "".join(random.choices("ACGT", weights=((1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2), k=length))


def reverse(text):
    return text.translate(COMPLEMENT)[::-1]


def mutate(text, rate):
    return "".join(random.choice("ACGT") if random.random() < rate else base for base in text)


def make_genes():
    """The genome as {name: sequence}, and the genes as dictionaries with their exons in the order of the genome"""
    genome, genes, number = {}, [], 0
    ribosomal = sequence(1800, 0.55)
    for chromosome, count in (("1", 80), ("2", 60), ("X", 26)):
        parts, position = [], 0

        def add(text):
            nonlocal position
            parts.append(text)
            position += len(text)

        for _ in range(count):
            number += 1
            add(sequence(random.randint(600, 2500)))
            strand = random.choice("+-")
            ends = ("GT", "AG") if strand == "+" else ("CT", "AC")  # Where the intron starts and ends, seen on the forward strand
            exons, blocks = [], random.randint(2, 7)
            for block in range(blocks):
                start = position + 1
                add(sequence(random.randint(400, 900) if block in (0, blocks - 1) else random.randint(90, 250), 0.5))
                exons.append((start, position))
                if block < blocks - 1:
                    add(ends[0] + sequence(random.randint(100, 1500), 0.4) + ends[1])
            isoforms = [exons]
            if blocks > 3 and number % 3 == 0:
                skipped = random.randint(1, blocks - 2)
                isoforms.append(exons[:skipped] + exons[skipped + 1:])
            genes.append(dict(id=f"GENE{number:04d}", chromosome=chromosome, strand=strand, isoforms=isoforms, biotype="protein_coding" if number % 8 else "lncRNA"))
        if chromosome == "2":
            # One gene for ribosomal RNA in the genome, as a few reads stay after the decontamination
            add(sequence(1000))
            start = position + 1
            add(mutate(ribosomal, 0.01))
            genes.append(dict(id="RRNA0001", chromosome=chromosome, strand="+", isoforms=[[(start, position)]], biotype="rRNA"))
        add(sequence(3000))
        genome[chromosome] = "".join(parts)
    return genome, genes, ribosomal


def gtf_lines(gene, isoforms):
    span = (min(e[0] for i in isoforms for e in i), max(e[1] for i in isoforms for e in i))
    about = f'gene_id "{gene["id"]}"; gene_name "{gene["id"].title()}"; gene_biotype "{gene["biotype"]}";'
    yield (gene["chromosome"], "simulated", "gene", *span, ".", gene["strand"], ".", about)
    for number, exons in enumerate(gene["isoforms"], 1):
        if exons not in isoforms:
            continue
        more = f'{about} transcript_id "{gene["id"]}.{number}";'
        yield (gene["chromosome"], "simulated", "transcript", exons[0][0], exons[-1][1], ".", gene["strand"], ".", more)
        for start, end in exons:
            yield (gene["chromosome"], "simulated", "exon", start, end, ".", gene["strand"], ".", more)
        if gene["biotype"] == "protein_coding":
            for start, end in exons[1:-1]:
                yield (gene["chromosome"], "simulated", "CDS", start, end, ".", gene["strand"], "0", more)


def fragment_of(template, broken=False):
    """Start and length of a fragment of an RNA"""
    size = min(len(template), max(60, int(random.gauss(230, 60))))
    last = len(template) - size
    if broken:
        return max(0, last - int(random.expovariate(1 / 150))), size
    return random.randint(0, last), size


def main():
    folder = Path(sys.argv[1])
    pairs = int(sys.argv[2]) if len(sys.argv) > 2 else 40000
    for name in ("reads", "resources/reference", "truth", "config"):
        (folder / name).mkdir(parents=True, exist_ok=name != "truth")

    genome, genes, ribosomal = make_genes()
    with gzip.open(folder / "resources/reference/genome.fa.gz", "wt") as out:
        for name, text in genome.items():
            print(f">{name} simulated", *(text[i:i + 60] for i in range(0, len(text), 60)), sep="\n", file=out)

    normal = [gene for gene in genes if gene["biotype"] != "rRNA"]
    new_genes = {gene["id"] for gene in normal[10::27][:6]}
    two = [gene for gene in normal if len(gene["isoforms"]) == 2 and gene["id"] not in new_genes]
    new_isoforms = {f"{gene['id']}.2" for gene in two[::3][:12]}
    known = {}
    for gene in genes:
        if gene["id"] not in new_genes:
            known[gene["id"]] = [exons for n, exons in enumerate(gene["isoforms"], 1) if f"{gene['id']}.{n}" not in new_isoforms]
    with gzip.open(folder / "resources/reference/annotation.gtf.gz", "wt") as out, open(folder / "truth/all.gtf", "w") as everything:
        print("#!genome-build simulated", file=out)
        for gene in genes:
            for line in gtf_lines(gene, gene["isoforms"]):
                print(*line, sep="\t", file=everything)
            if gene["id"] in known:
                for line in gtf_lines(gene, known[gene["id"]]):
                    print(*line, sep="\t", file=out)

    with open(folder / "resources/reference/rrna.fa", "w") as out:
        for number in range(40):
            print(f">SSU.{number} Bacteria;simulated", mutate(ribosomal, 0.002).replace("T", "U"), sep="\n", file=out)
    bacterium = sequence(50000, 0.52)
    with gzip.open(folder / "resources/reference/bacterium.fa.gz", "wt") as out:
        print(">bacterium", bacterium, sep="\n", file=out)

    # Expression: fragments of a gene in proportion to the length of its transcript
    changed = [gene["id"] for gene in normal if gene["id"] in known][5::7][:20]
    factor = {gene: 4 if number % 2 else 0.25 for number, gene in enumerate(changed)}
    templates, level = {}, {}
    for gene in genes:
        for number, exons in enumerate(gene["isoforms"], 1):
            text = "".join(genome[gene["chromosome"]][start - 1:end] for start, end in exons)
            templates[f"{gene['id']}.{number}"] = text if gene["strand"] == "+" else reverse(text)
    for gene in normal:
        # The new ones are strongly expressed, as nobody can assemble what has no reads
        level[gene["id"]] = 60 if gene["id"] in new_genes or f"{gene['id']}.2" in new_isoforms else random.lognormvariate(3, 1.1)
    for gene in changed:
        level[gene] = max(level[gene], 25)

    truth = {gene["id"]: {} for gene in genes}
    sheet = ["sample_id\tlibrary_id\tforward_filename\treverse_filename\tforward_adapter\treverse_adapter"]
    for sample in SAMPLES:
        treated = sample.startswith("treat")
        weights = {}
        for gene in normal:
            mean = level[gene["id"]] * (factor.get(gene["id"], 1) if treated else 1)
            mean *= random.gammavariate(20, 1 / 20)  # Differences between animals, with a dispersion of 0.05
            for number, share in enumerate((0.6, 0.4) if len(gene["isoforms"]) == 2 else (1,), 1):
                name = f"{gene['id']}.{number}"
                weights[name] = mean * share * len(templates[name])
        names = list(weights)
        ribosome, dna = 0.15, 0.2 if sample == "ctrl4" else 0.01
        foreign = 0.1 if sample == "treat3" else 0
        kinds = random.choices(["rna", "rrna", "dna", "foreign"], weights=[1 - ribosome - dna - foreign, ribosome, dna, foreign], k=pairs)
        chosen = iter(random.choices(names, weights=[weights[name] for name in names], k=pairs))
        records = []
        for kind in kinds:
            strand = "+"
            if kind == "rna":
                source = next(chosen)
                template = templates[source]
                start, size = fragment_of(template, broken=sample == "ctrl4")
                truth[source.split(".")[0]][sample] = truth[source.split(".")[0]].get(sample, 0) + 1
            elif kind == "rrna":
                source, template = "ribosome", ribosomal
                start, size = fragment_of(template)
            else:
                source, template = (random.choice(list(genome)), None) if kind == "dna" else ("bacterium", bacterium)
                template = template or genome[source]
                start, size = fragment_of(template)
                strand = random.choice("+-")
            fragment = template[start:start + size]
            fragment = fragment if strand == "+" else reverse(fragment)
            records.append((f"{kind}:{source}:{start}:{size}:{strand}", fragment))
        if sample == "treat2":
            records += records[::3]
        random.shuffle(records)

        libraries = ["L001", "L002"] if sample == "ctrl2" else ["L001"]
        for index, library in enumerate(libraries):
            files = [f"reads/{sample}_{library}_R{end}.fastq.gz" for end in (1, 2)]
            sheet.append("\t".join([sample, library, *files, *ADAPTERS]))
            with gzip.open(folder / files[0], "wt", 1) as first, gzip.open(folder / files[1], "wt", 1) as second:
                for number, (name, fragment) in enumerate(records[index::len(libraries)]):
                    # In a reverse library, the first read is the other strand of the RNA
                    ends = [fragment, reverse(fragment)] if sample == "treat4" else [reverse(fragment), fragment]
                    for out, text, adapter in zip((first, second), ends, ADAPTERS):
                        read = mutate((text + adapter + "A" * LENGTH)[:LENGTH], 0.003)
                        print(f"@{number}{library}:{name}", read, "+", "F" * (LENGTH - 10) + "FFFF:FF,F#", sep="\n", file=out)

    (folder / "config/samples.tsv").write_text("\n".join(sheet) + "\n")
    with open(folder / "config/design.tsv", "w") as out:
        print("sample_id", "group", "batch", sep="\t", file=out)
        for number, sample in enumerate(SAMPLES):
            print(sample, "treated" if sample.startswith("treat") else "control", number % 2 + 1, sep="\t", file=out)
    with open(folder / "truth/genes.tsv", "w") as out:
        print("gene_id", "kind", "change", *SAMPLES, sep="\t", file=out)
        for gene in genes:
            kind = "new" if gene["id"] in new_genes else "rrna" if gene["biotype"] == "rRNA" else "known"
            print(gene["id"], kind, factor.get(gene["id"], 1), *(truth[gene["id"]].get(sample, 0) for sample in SAMPLES), sep="\t", file=out)
    (folder / "truth/new_isoforms.txt").write_text("\n".join(sorted(new_isoforms)) + "\n")
    print(f"{sum(map(len, genome.values()))} bases, {len(known)} annotated genes, {len(new_genes)} new genes, {len(new_isoforms)} new isoforms, {len(SAMPLES)} samples")


if __name__ == "__main__":
    main()
