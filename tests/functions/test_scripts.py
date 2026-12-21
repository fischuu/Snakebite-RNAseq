"""The Python scripts of this pipeline"""
import gzip
import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from pipeline import call, script


class Scripts(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)

    def file(self, name, text):
        path = self.folder / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if name.endswith(".gz"):
            with gzip.open(path, "wt") as handle:
                handle.write(text)
        else:
            path.write_text(text)
        return path

    def rows(self, name):
        lines = [line.split("\t") for line in (self.folder / name).read_text().splitlines()]
        return [dict(zip(lines[0], line)) for line in lines[1:]]


def gtf(*lines):
    """Lines of a GTF file from (chromosome, kind, start, end, strand, attributes)"""
    return "".join(f"{c}\tx\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{about}\n" for c, kind, start, end, strand, about in lines)


class PrepareAnnotation(Scripts):
    FAI = "1\t10000\t3\t60\t61\n2\t5000\t9\t60\t61\n"
    G1 = 'gene_id "G1"; gene_name "ABC"; gene_biotype "protein_coding";'
    TEXT = "#!build x\n" + gtf(
        ("1", "gene", 101, 900, "-", G1), ("1", "exon", 101, 200, "-", G1 + ' transcript_id "T1";'), ("1", "exon", 801, 900, "-", G1 + ' transcript_id "T1";'),
        ("1", "CDS", 151, 200, "-", G1 + ' transcript_id "T1";'), ("1", "CDS", 801, 850, "-", G1 + ' transcript_id "T1";'),
        ("1", "exon", 151, 300, "-", G1 + ' transcript_id "T2";'),
        ("2", "exon", 11, 60, "+", 'gene_id "R1"; transcript_id "R1.1"; gene_type "rRNA";'),
        ("2", "CDS", 1001, 1300, "+", 'gene_id "B1"; transcript_id ""; gene "dnaA";'),
        ("7", "exon", 1, 50, "+", 'gene_id "Z"; transcript_id "Z1";'))

    def setUp(self):
        super().setUp()
        self.s = script("prepare_annotation.py")

    def run_it(self, text, fai=FAI):
        names = ("gtf", "genes", "transcripts", "refflat", "rrna", "summary")
        return call("prepare_annotation.py", "--annotation", self.file("a.gtf.gz", text), "--fai", self.file("g.fai", fai), *(x for n in names for x in (f"--{n}", self.folder / n)))

    def test_readers(self):
        for name in ("a.gtf", "a.gtf.gz", "packed_without_the_ending"):
            path = self.file("x.gz", "#c\n").rename(self.folder / name) if name.startswith("packed") else self.file(name, "#c\n")
            with self.s.open_text(path) as handle:
                self.assertEqual(handle.read(), "#c\n")
        self.assertEqual(self.s.read_fai(self.file("f", self.FAI)), {"1": 10000, "2": 5000})
        found = list(self.s.features(self.file("a", self.TEXT), {"gene"}))
        self.assertEqual([(fields[3], values["gene_name"]) for fields, values in found], [("101", "ABC")])

    def test_exons_that_overlap_count_once(self):
        self.assertEqual(self.s.merged_length([(101, 200), (151, 300), (401, 410), (301, 301)]), 211)

    def test_the_tables(self):
        code, out, _ = self.run_it(self.TEXT)
        self.assertEqual(code, 0)
        genes = {row["gene_id"]: row for row in self.rows("genes")}
        self.assertEqual({k: genes["G1"][k] for k in ("gene_name", "gene_biotype", "start", "end", "strand", "length", "transcripts")},
                         dict(gene_name="ABC", gene_biotype="protein_coding", start="101", end="900", strand="-", length="300", transcripts="2"))
        self.assertEqual((genes["R1"]["gene_biotype"], genes["B1"]["gene_name"], list(genes)), ("rRNA", "dnaA", ["G1", "R1", "B1"]))
        self.assertEqual([(r["transcript_id"], r["length"], r["exons"]) for r in self.rows("transcripts")],
                         [("T1", "200", "2"), ("T2", "150", "1"), ("R1.1", "50", "1"), ("B1", "300", "1")])
        self.assertIn("WARNING: 1 of 3 sequences of the annotation are not in the genome, and their 1 lines are left out: 7", out)
        self.assertEqual({r.split("\t")[0]: r.split("\t")[1] for r in (self.folder / "summary").read_text().splitlines()}["exons_made_from_cds"], "1")

    def test_the_gene_of_a_bacterium_gets_an_exon_and_a_transcript(self):
        self.run_it(self.TEXT)
        lines = [line.split("\t") for line in (self.folder / "gtf").read_text().splitlines()]
        own = [line for line in lines if "B1" in line[8]]
        self.assertEqual([(line[2], line[3], line[4]) for line in own], [("CDS", "1001", "1300"), ("exon", "1001", "1300")])
        self.assertTrue(all('transcript_id "B1"' in line[8] and 'transcript_id ""' not in line[8] for line in own))
        self.assertNotIn("7", {line[0] for line in lines})

    def test_formats_for_picard(self):
        self.run_it(self.TEXT)
        refflat = [line.split("\t") for line in (self.folder / "refflat").read_text().splitlines()]
        self.assertEqual(refflat[0], ["G1", "T1", "1", "-", "100", "900", "150", "850", "2", "100,800,", "200,900,"])
        self.assertEqual(refflat[1][6:8], ["300", "300"])  # without a coding part, both are the end
        self.assertEqual((self.folder / "rrna").read_text().splitlines(),
                         ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:1\tLN:10000", "@SQ\tSN:2\tLN:5000", "2\t11\t60\t+\tR1"])

    def test_annotations_that_do_not_fit(self):
        for text, message in [(self.TEXT.replace("1\tx\texon\t801\t900", "1\tx\texon\t801\t90000"), "another version of the genome"),
                              (gtf(("chr1", "exon", 1, 5, "+", 'gene_id "A"; transcript_id "A";')), "no sequence name in common. The genome has 1, 2, ..., and the annotation chr1"),
                              ("1\tx\texon\t1\n", "has 4 columns"), ("# nothing\n", "has no genes"),
                              (gtf(("1", "gene", 1, 5, "+", 'gene_id "A";')), "neither exons nor coding")]:
            code, _, err = self.run_it(text)
            self.assertNotEqual(code, 0)
            self.assertIn(message, err)

    def test_parts_by_themselves(self):
        genome = {"1": 10000, "2": 5000, "7": 100}
        genes, transcripts, seen = self.s.read_genes(self.file("a", self.TEXT), genome)
        self.assertEqual((set(genes), transcripts["T1"]["exon"], seen["exons_made_from_cds"]), ({"G1", "R1", "B1", "Z"}, [(101, 200), (801, 900)], 1))
        self.assertEqual(self.s.refflat_line("T2", transcripts["T2"]).split("\t")[9:], ["150,", "300,"])
        self.assertEqual(len(list(self.s.interval_list(genome, genes, transcripts))), 5)
        self.s.write_gtf(self.file("a", self.TEXT), self.folder / "o", {"2": 5000}, transcripts)
        self.assertEqual(len((self.folder / "o").read_text().splitlines()), 3)


class Strandedness(Scripts):
    def test_sums_without_the_reads_on_no_gene(self):
        self.assertEqual(script("strandedness.py").count_strands(["N_unmapped\t9\t9\t9\n", "G1\t10\t1\t9\n", "G2\t5\t0\t5\n"]), (1, 14))

    def test_decisions(self):
        decide = script("strandedness.py").decide
        for forward, reverse, expected in [(95, 5, "forward"), (5, 95, "reverse"), (50, 50, "unstranded"), (54, 46, "unstranded"), (70, 30, "unclear"), (20, 80, "reverse"), (3, 0, "unclear"), (0, 0, "unclear")]:
            self.assertEqual(decide(forward, reverse, 0.8, 0.55, 10), expected, (forward, reverse))

    def run_it(self, forward, reverse, setting="auto"):
        code, out, _ = call("strandedness.py", "--sample", "cow", "--counts", self.file("c", f"N_noFeature\t1\t1\t1\nG1\t9\t{forward}\t{reverse}\n"), "--output", self.folder / "o", "--setting", setting)
        self.assertEqual(code, 0)
        return dict(line.split("\t") for line in (self.folder / "o").read_text().splitlines()), out

    def test_what_the_tools_get(self):
        found, _ = self.run_it(100, 9900)
        self.assertEqual({k: found[k] for k in ("sample_id", "used", "featurecounts", "stringtie", "picard", "forward_pct")},
                         dict(sample_id="cow", used="reverse", featurecounts="2", stringtie="--rf", picard="SECOND_READ_TRANSCRIPTION_STRAND", forward_pct="1.00"))
        self.assertEqual(self.run_it(9900, 100)[0]["stringtie"], "--fr")

    def test_an_unclear_library_is_used_as_unstranded_and_warns(self):
        found, out = self.run_it(7000, 3000)
        self.assertEqual((found["detected"], found["used"], found["featurecounts"], found["stringtie"]), ("unclear", "unstranded", "0", ""))
        self.assertIn("WARNING: it isn't clear", out)

    def test_the_setting_wins_and_warns(self):
        found, out = self.run_it(100, 9900, "forward")
        self.assertEqual((found["detected"], found["used"]), ("reverse", "forward"))
        self.assertIn("WARNING: params.yaml says forward, and the reads of cow say reverse", out)


class AssembledTranscripts(Scripts):
    GTF = "# gffcompare\n" + gtf(
        ("1", "transcript", 101, 900, "+", 'transcript_id "T1"; gene_id "M.1"; cmp_ref "T1"; class_code "=";'), ("1", "exon", 101, 200, "+", 'transcript_id "T1"; gene_id "M.1";'),
        ("1", "exon", 801, 900, "+", 'transcript_id "T1"; gene_id "M.1";'),
        ("1", "transcript", 51, 700, "+", 'transcript_id "M.1.2"; gene_id "M.1"; cmp_ref "T1"; class_code "j";'), ("1", "exon", 51, 700, "+", 'transcript_id "M.1.2"; gene_id "M.1";'),
        ("1", "transcript", 5001, 5100, "-", 'transcript_id "M.2.1"; gene_id "M.2"; class_code "u";'), ("1", "exon", 5001, 5100, "-", 'transcript_id "M.2.1"; gene_id "M.2";'),
        ("1", "transcript", 910, 950, "+", 'transcript_id "M.3.1"; gene_id "M.3"; cmp_ref "T1"; class_code "p";'), ("1", "exon", 910, 950, "+", 'transcript_id "M.3.1"; gene_id "M.3";'))
    REFERENCE = "transcript_id\tgene_id\tgene_name\tgene_biotype\nT1\tG1\tABC\tprotein_coding\n"

    def test_the_tables(self):
        code, out, _ = call("assembled_transcripts.py", "--gtf", self.file("a.gtf", self.GTF), "--reference", self.file("r", self.REFERENCE),
                            "--transcripts", self.folder / "t", "--genes", self.folder / "g")
        self.assertEqual(code, 0)
        self.assertEqual([(r["transcript_id"], r["kind"], r["reference_gene"], r["exons"], r["length"]) for r in self.rows("t")],
                         [("T1", "known", "G1", "2", "200"), ("M.1.2", "new isoform", "G1", "1", "650"), ("M.2.1", "new gene", "", "1", "100"), ("M.3.1", "artefact", "", "1", "41")])
        self.assertEqual([(r["gene_id"], r["gene_name"], r["gene_biotype"], r["kind"], r["start"], r["end"], r["transcripts"]) for r in self.rows("g")],
                         [("M.1", "ABC", "protein_coding", "known", "51", "900", "2"), ("M.2", "M.2", "unknown", "new gene", "5001", "5100", "1"), ("M.3", "M.3", "unknown", "artefact", "910", "950", "1")])
        self.assertIn("4 transcripts: 1 known, 1 new isoform, 1 artefact, 1 new gene", out)

    def test_parts_by_themselves(self):
        s = script("assembled_transcripts.py")
        found = s.add_reference(s.read_transcripts(self.GTF.splitlines(True)), {"T1": dict(gene_id="G1", gene_name="ABC", gene_biotype="x")})
        self.assertEqual([t["reference_gene"] for t in found], ["G1", "G1", "", ""])
        self.assertEqual([g["kind"] for g in s.genes_of(found)], ["known", "new gene", "artefact"])
        s.write_table(self.folder / "w", ["a"], [dict(a=1, b=2)])
        self.assertEqual((self.folder / "w").read_text(), "a\n1\n")


class JoinCounts(Scripts):
    ANNOTATION = "gene_id\tgene_name\tgene_biotype\tlength\nG1\tABC\tx\t100\nG2\tG2\ty\t200\n"

    def counts(self, name, *rows):
        return self.file(name, "# Program\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tx.bam\n" + "".join(f"{g}\t1\t1\t2\t+\t9\t{n}\n" for g, n in rows))

    def test_counts_of_all_samples(self):
        files = [self.counts("cow.tsv", ("G1", 5), ("G2", 0)), self.counts("bull.tsv", ("G2", 7))]
        code, out, _ = call("join_counts.py", "--from", "featurecounts", "--annotation", self.file("a", self.ANNOTATION), "--output", self.folder / "o", *files)
        self.assertEqual((code, out.strip()), (0, "2 rows and 2 samples"))
        self.assertEqual((self.folder / "o").read_text(), "gene_id\tgene_name\tgene_biotype\tcow\tbull\nG1\tABC\tx\t5\t0\nG2\tG2\ty\t0\t7\n")

    def test_another_annotation_stops_it(self):
        code, _, err = call("join_counts.py", "--from", "featurecounts", "--annotation", self.file("a", self.ANNOTATION), "--output", self.folder / "o", self.counts("cow.tsv", ("G9", 5)))
        self.assertEqual(code, 1)
        self.assertIn("cow has 1 ids that", err)

    def test_parts_by_themselves(self):
        s = script("join_counts.py")
        self.assertEqual(s.read_featurecounts(["# x\n", "Geneid\ta\n", "G1\t1\t8\n"]), {"G1": "8"})
        lines = gtf(("1", "transcript", 1, 9, "+", 'gene_id "G"; transcript_id "T1"; TPM "3.5";'), ("1", "exon", 1, 9, "+", 'gene_id "G"; transcript_id "T1"; TPM "9";'),
                    ("1", "transcript", 1, 9, "+", 'gene_id "G"; transcript_id "T2";')).splitlines(True)
        self.assertEqual(s.read_stringtie(["# x\n", *lines]), {"T1": "3.5", "T2": "0"})
        self.assertEqual(list(s.join([dict(transcript_id="T1", gene_id="G", length="9")], {"cow": {"T1": "3"}, "bull": {}})), [["transcript_id", "gene_id", "cow", "bull"], ["T1", "G", "3", "0"]])


STAR_LOG = """                                 Started job on |	Dec 20 12:00:00
                          Number of input reads |	{pairs}
                   Uniquely mapped reads number |	{one}
        Number of reads mapped to multiple loci |	{several}
        Number of reads mapped to too many loci |	{many}
"""
PICARD = "## htsjdk\n# x\n\n## METRICS CLASS\tpicard\n{names}\n{values}\n\n## HISTOGRAM\tjava\nposition\tcoverage\n0\t1\n"


class SampleTable(Scripts):
    LIMITS = dict(min_pairs=100, min_mapped=70, min_exonic=50, max_intergenic=30, max_rrna=10, max_duplicates=60, max_bias=2, min_genes=1)

    def setUp(self):
        super().setUp()
        self.s = script("sample_table.py")

    def star(self, name, pairs, one, several=0, many=0):
        return self.file(name, STAR_LOG.format(pairs=pairs, one=one, several=several, many=many))

    def picard(self, name, **values):
        return self.file(name, PICARD.format(names="\t".join(values), values="\t".join(map(str, values.values()))))

    def test_readers(self):
        self.assertEqual(self.s.read_sheet(self.file("s", "# x\nsample_id\tlibrary_id\ncow\tL1\nbull\tL1\ncow\tL2\n")), {"cow": ["L1", "L2"], "bull": ["L1"]})
        self.assertEqual(self.s.read_star_log(self.star("l", 100, 80, 10, 4)), dict(pairs=100, one=80, several=10, too_many=4, none=6))
        self.assertEqual(self.s.read_picard(self.picard("p", A=1, B="?")), {"A": "1", "B": "?"})
        self.assertEqual(self.s.read_pairs(self.file("k", "a\tb\tc\nnothing\nd\t\n")), {"a": "b\tc", "d": ""})
        self.assertEqual(self.s.read_genes_detected(self.file("g", 'gene_id\tgene_name\tgene_biotype\tcow\tbull\nG1\t"a\tx\t10\t9\nG2\tb\tx\t11\t0\n')), {"cow": 2, "bull": 0})

    def test_numbers(self):
        self.assertEqual([self.s.number(x) for x in ("0.5", "?", "", None)], [0.5, None, None, None])
        self.assertEqual((self.s.percent(1, 4), self.s.percent(1, 0)), (25, None))
        self.assertEqual((self.s.share_of("0.25"), self.s.share_of("?")), (25, None))
        self.assertEqual([self.s.shown(x) for x in (None, 12.34567, 12.0, 7, "a")], ["", "12.346", "12", "7", "a"])

    def test_every_reason(self):
        good = dict(mapped_pairs=1000, mapped_pct=90, exonic_pct=80, intergenic_pct=5, rrna_pct=1, duplicates_pct=20, bias=1.1, genes=100, library_type="reverse", outlier="no")
        self.assertEqual(self.s.reasons_for(good, self.LIMITS, "reverse"), [])
        self.assertEqual(self.s.reasons_for({**good, "bias": None, "exonic_pct": None}, self.LIMITS, "reverse"), [])
        for change, text in [(dict(mapped_pairs=50), "million mapped pairs"), (dict(mapped_pct=60), "60% of the pairs map"), (dict(exonic_pct=40), "only 40% of the bases"), (dict(intergenic_pct=40), "there can be DNA"),
                             (dict(rrna_pct=20), "20% ribosomal"), (dict(duplicates_pct=70), "70% duplicates"), (dict(bias=3), "3.0 times the coverage"), (dict(genes=0), "only 0 genes"),
                             (dict(library_type="unclear"), "isn't clear how"), (dict(library_type="forward"), "is forward, and it was counted as reverse"), (dict(outlier="yes"), "unlike that of the other")]:
            found = self.s.reasons_for({**good, **change}, self.LIMITS, "reverse")
            self.assertEqual(len(found), 1, change)
            self.assertIn(text, found[0])

    def test_one_library_of_another_kit(self):
        def mixed(*types):
            rows = [dict(library_type=kind, reasons="", verdict="PASS") for kind in types]
            self.s.add_mixed_types(rows)
            return [row["verdict"] for row in rows]
        self.assertEqual(mixed("reverse", "reverse", "forward"), ["PASS", "PASS", "WARN"])
        self.assertEqual(mixed("reverse", "unclear", "reverse"), ["PASS"] * 3)
        self.assertEqual(mixed("reverse", "forward"), ["PASS"] * 2)  # nobody can say which one is wrong

    def project(self):
        r = "results/"
        for library, pairs in (("L1", 120), ("L2", 80)):
            self.file(r + f"preprocess/fastp/cow.{library}_fastp.json", json.dumps(dict(summary=dict(before_filtering=dict(total_reads=2 * pairs), after_filtering=dict(total_reads=2 * (pairs - 10))))))
            self.file(r + f"preprocess/bowtie2/rrna/cow.{library}.tsv", f"pairs\t{pairs - 10}\nremoved\t18\n")
        self.star(r + "align/star/cow.Log.final.out", 144, 108, 18, 0)
        self.file(r + "align/strandedness/cow.tsv", "sample_id\tcow\nforward_pct\t2.00\ndetected\treverse\nused\treverse\n")
        self.picard(r + "qc/rnaseq_metrics/cow.rnaseq_metrics.txt", PCT_CODING_BASES=0.5, PCT_UTR_BASES=0.25, PCT_INTRONIC_BASES=0.15, PCT_INTERGENIC_BASES=0.08, PCT_RIBOSOMAL_BASES=0.02, MEDIAN_5PRIME_TO_3PRIME_BIAS=0.4)
        self.picard(r + "qc/duplicates/cow.duplicates.txt", PERCENT_DUPLICATION=0.2, ESTIMATED_LIBRARY_SIZE=5000)
        self.file(r + "quantify/featurecounts/cow.tsv.summary", "Status\tx.bam\nAssigned\t54\nUnassigned_Unmapped\t3\n")
        self.file(r + "quantify/salmon/cow/aux_info/meta_info.json", json.dumps(dict(percent_mapped=66.5)))
        self.file(r + "quantify/tables/gene_counts.tsv", "gene_id\tgene_name\tgene_biotype\tcow\nG1\ta\tx\t54\n")
        self.file(r + "qc/expression/samples.tsv", "sample_id\tmedian_correlation\toutlier\ncow\t0.95\tno\n")

    def test_the_table(self):
        self.project()
        code, out, err = call("sample_table.py", "--sheet", self.file("s.tsv", "sample_id\tlibrary_id\ncow\tL1\ncow\tL2\n"), "--results", self.folder / "results", "--output", self.folder / "o",
                              "--limits", *(f"{k}={v}" for k, v in self.LIMITS.items()), "--contaminants", "rrna")
        self.assertEqual(code, 0, err)
        row, = self.rows("o")
        expected = dict(libraries="2", raw_pairs="200", trimmed_pct="10", removed_rrna_pct="20", clean_pairs="144", mapped_pairs="108", mapped_pct="75", several_places_pct="12.500", unmapped_pct="12.500",
                        library_type="reverse", exonic_pct="75", rrna_pct="2", bias="2.500", duplicates_pct="20", counted_pairs="54", counted_pct="50", salmon_mapped_pct="66.500", genes="1", verdict="WARN")
        self.assertEqual({k: row[k] for k in expected}, expected)
        self.assertEqual(row["reasons"], "the 3' ends have 2.5 times the coverage of the 5' ends, so the RNA can be broken")
        self.assertIn("WARN cow: the 3' ends", out)
        self.assertEqual(self.s.row_of("cow", ["L1"], self.folder / "results", [], {}, {})["raw_pairs"], 120)


if __name__ == "__main__":
    unittest.main()
