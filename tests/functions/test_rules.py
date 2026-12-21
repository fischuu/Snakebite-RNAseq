"""The functions of this pipeline's own rules, and of its Snakefile"""
import contextlib
import io
import tempfile
import types
import unittest
from pathlib import Path

import pandas as pd
import yaml
from pipeline import rules, wildcards

SAMPLE_LIBRARY = [["cow", "L1"], ["cow", "L2"], ["bull", "L1"]]


def sheet(*rows):
    columns = ["sample_id", "library_id", "forward_filename", "reverse_filename", "forward_adapter", "reverse_adapter"]
    return pd.DataFrame([list(row) + [None] * (6 - len(row)) for row in rows], columns=columns)


SAMPLES = sheet(("cow", "L1", "c1", "c2", "AAA", "CCC"), ("cow", "L2", "d1", "d2"), ("bull", "L1", "b1", "b2", "AAA", " "))


class Settings(unittest.TestCase):
    def setUp(self):
        self.f = rules("Snakefile", ("ALLOWED_NAME",), pd=pd)

    def wrong(self, message, *rows):
        with self.assertRaisesRegex(ValueError, message):
            self.f.validate_samples(sheet(*rows), "samples.tsv")

    def test_a_correct_sheet(self):
        self.f.validate_samples(SAMPLES, "samples.tsv")

    def test_wrong_sheets(self):
        self.wrong(r"(?s)Duplicate \(sample_id, library_id\).*cow", ("cow", "L1", "a", "b"), ("cow", "L1", "c", "d"))
        self.wrong("same forward/reverse file", ("cow", "L1", "a", "b"), ("bull", "L1", "c", "./a"))
        self.wrong("(?s)Names in sample_id with other characters.*'my cow'", ("my cow", "L1", "a", "b"))
        self.wrong("Names in library_id with other characters", ("cow", "L.1", "a", "b"))
        self.wrong("Rows without sample_id or library_id", ("cow", None, "a", "b"))

    def test_a_sheet_of_the_old_version(self):
        old = SAMPLES.rename(columns={"forward_filename": "read1", "reverse_filename": "read2"})
        with self.assertRaisesRegex(ValueError, "forward_filename, reverse_filename are missing.*forward_filename was read1"):
            self.f.validate_samples(old, "samples.tsv")

    def test_lists_with_commas(self):
        self.assertEqual(self.f.listed(" a, b,,c "), ["a", "b", "c"])
        self.assertEqual(self.f.listed(None), [])

    def test_stop(self):
        with self.assertRaisesRegex(ValueError, "change this"):
            self.f.stop("change this")


class ProjectSettings(unittest.TestCase):
    """A project's params.yaml is older than the pipeline's as soon as the pipeline is updated"""
    def setUp(self):
        self.f = rules("Snakefile", pd=pd, yaml=yaml)
        self.default = {"assemble": {"drep": {"comp": 50, "con": 10}, "megahit": {"kmin": 21}}, "hmmer": {"domt": {"fe": 54.4}}, "new": 1}

    def test_missing_settings_come_from_the_pipeline(self):
        own = {"assemble": {"drep": {"con": 5}}, "hmmer": {"domt": {"fe": 60}}}
        merged, taken, unknown = self.f.with_defaults(own, self.default)
        self.assertEqual(merged, {"assemble": {"drep": {"con": 5, "comp": 50}, "megahit": {"kmin": 21}}, "hmmer": {"domt": {"fe": 60}}, "new": 1})
        self.assertEqual(taken, ["assemble: drep: comp", "assemble: megahit", "new"])
        self.assertEqual(unknown, [])

    def test_the_own_settings_keep_their_order(self):
        """The settings of a tool are a parameter of its rule, and Snakemake runs a rule again if a parameter changes"""
        merged, _, _ = self.f.with_defaults({"assemble": {"megahit": {"kmin": 27}, "drep": {"con": 5, "comp": 60}}}, self.default)
        self.assertEqual(list(merged["assemble"]), ["megahit", "drep"])
        self.assertEqual(list(merged["assemble"]["drep"]), ["con", "comp"])

    def test_settings_that_the_pipeline_does_not_know(self):
        own = {"assemble": {"drep": {"comp": 50, "con": 10, "contamination": 5}, "megahit": {"kmin": 21}}, "hmmer": {"domt": {"fe": 1, "mine": 2}}, "new": 1}
        merged, taken, unknown = self.f.with_defaults(own, self.default, open_=["hmmer: domt"])
        self.assertEqual((taken, unknown), ([], ["assemble: drep: contamination"]))
        self.assertEqual(merged, own)
        self.assertEqual(self.f.with_defaults(own, self.default)[2], ["assemble: drep: contamination", "hmmer: domt: mine"])

    def test_an_empty_file(self):
        self.assertEqual(self.f.with_defaults(None, {"a": 1}), ({"a": 1}, ["a"], []))

    def test_reading_the_files_and_saying_what_was_taken(self):
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "workflow").mkdir()
            (Path(folder) / "config").mkdir()
            (Path(folder) / "config/params.yaml").write_text("drep:\n  comp: 50  # percent\n  con: 10\n")
            (Path(folder) / "own.yaml").write_text("drep:\n  comp: 70\n  cnt: 5\n")
            self.assertEqual(self.f.read_yaml(Path(folder) / "own.yaml"), {"drep": {"comp": 70, "cnt": 5}})
            for remote, lines in [(False, 2), (True, 0)]:
                self.f.workflow = types.SimpleNamespace(basedir=str(Path(folder) / "workflow"), remote_exec=remote)
                out = io.StringIO()
                with contextlib.redirect_stdout(out):
                    settings = self.f.read_settings(str(Path(folder) / "own.yaml"), "params.yaml")
                self.assertEqual(settings, {"drep": {"comp": 70, "cnt": 5, "con": 10}})
                self.assertEqual(len(out.getvalue().splitlines()), lines)
                if lines:
                    self.assertRegex(out.getvalue(), r"\[INFO\] .*own.yaml doesn't have these settings.*: drep: con\n")
                    self.assertRegex(out.getvalue(), r"\[WARN\] .*doesn't know.*: drep: cnt\n")


class Design(unittest.TestCase):
    GOOD = "# a comment\nsample_id\tgroup\tbatch\ncow\ttreated\t1\nbull\ttreated\t2\ncalf\tcontrol\t1\nheifer\tcontrol\t2\n"
    NAMES = ["cow", "bull", "calf", "heifer", "goat"]

    def setUp(self):
        self.f = rules("Snakefile", ("ALLOWED_NAME",), pd=pd)

    def design(self, text):
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "design.tsv").write_text(text)
            return self.f.read_design(f"{folder}/design.tsv", self.NAMES)

    def test_a_design(self):
        design = self.design(self.GOOD)
        self.assertEqual(list(design.columns), ["sample_id", "group", "batch"])
        self.assertEqual(list(design["batch"]), ["1", "2", "1", "2"])
        self.assertEqual(len(self.design("sample_id\tgroup\n")), 0)

    def test_wrong_designs(self):
        for text, message in [("sample\tgroup\ncow\ta\n", "first column .* has to be sample_id"), ("sample_id\tgroup\nsheep\ta\n", "not in the sample sheet: sheep"),
                              ("sample_id\tgroup\ncow\ta\ncow\tb\n", "more than once: cow"), ("sample_id\tgroup\ncow\t\n", "empty fields for: cow"),
                              ("sample_id\tthe group\ncow\ta\n", "need a name of letters.*the group")]:
            with self.assertRaisesRegex(ValueError, message):
                self.design(text)
        with self.assertRaisesRegex(ValueError, "none.tsv doesn't exist"):
            self.f.read_design("none.tsv", self.NAMES)

    def contrasts(self, text, formula="~ group", name="treatment"):
        return self.f.read_contrasts(dict(formula=formula, contrasts=text and {name: text}), self.design(self.GOOD))

    def test_contrasts(self):
        self.assertEqual(self.contrasts("group, treated,control", "~ group + batch"), {"treatment": ("group", "treated", "control")})
        self.assertEqual(self.contrasts(None, "~ something"), {})

    def test_wrong_contrasts(self):
        for text, more, message in [("treated,control", {}, 'has to be "column,group,reference"'), ("sex,m,f", {}, "has no column sex. It has: group, batch"),
                                    ("batch,1,2", {}, "doesn't have batch"), ("group,treated,nothing", {}, "0 of the samples in the design have group nothing"),
                                    ("group,treated,treated", {}, "a group with itself"), ("group,treated,control", {"name": "a b"}, "name of a file"),
                                    ("group,treated,control", {"formula": "~ group + sex"}, "the design has no sex")]:
            with self.assertRaisesRegex(ValueError, message):
                self.contrasts(text, **more)

    def test_the_module_says_what_is_missing(self):
        f = rules("differential/__functions__.smk", CONTRASTS={"a": 1, "b": 2}, EDGER=Path("e"), stop=self.f.stop)
        self.assertEqual(f.contrasts_or_stop(None), [Path("e/genes/a.tsv"), Path("e/genes/b.tsv")])
        f.CONTRASTS = {}
        with self.assertRaisesRegex(ValueError, "needs comparisons.*design.tsv"):
            f.contrasts_or_stop(None)


class Reads(unittest.TestCase):
    def test_files_of_a_library(self):
        f = rules("reads/__functions__.smk", samples=SAMPLES)
        library = wildcards(sample_id="cow", library_id="L2")
        self.assertEqual((f.get_forward(library), f.get_reverse(library)), ("d1", "d2"))
        self.assertEqual(f._reads_sample_row(library)["library_id"], "L2")
        with self.assertRaisesRegex(ValueError, "found 0"):
            f.get_forward(wildcards(sample_id="bull", library_id="L2"))

    def test_adapters_only_if_both_are_given(self):
        f = rules("preprocess/__functions__.smk", samples=SAMPLES, pd=pd)
        options = [f.adapter_options(wildcards(sample_id=s, library_id=l)) for s, l in SAMPLE_LIBRARY]
        self.assertEqual(options, ["--adapter_sequence AAA --adapter_sequence_r2 CCC", "", ""])
        self.assertEqual(f._sample_row(wildcards(sample_id="cow", library_id="L2"))["forward_filename"], "d1")
        with self.assertRaisesRegex(ValueError, "found 0"):
            f.adapter_options(wildcards(sample_id="bull", library_id="L2"))

    def test_the_chain_of_the_contaminants(self):
        f = rules("preprocess/__functions__.smk", CONTAMINANTS=["rrna", "phix"], FASTP=Path("fastp"), CONTAMINANT_MAPPING=Path("bowtie2"))
        of = lambda contaminant: wildcards(sample_id="cow", library_id="L1", contaminant=contaminant)
        self.assertEqual(f.reads_for_contaminant(1)(of("rrna")), Path("fastp/cow.L1_1.fq.gz"))
        self.assertEqual(f.reads_for_contaminant(2)(of("phix")), Path("bowtie2/nonrrna/cow.L1_2.fq.gz"))
        self.assertEqual(f._reads_left_by("phix"), Path("bowtie2/nonphix"))
        last = wildcards(sample_id="cow", library_id="L1", end="2")
        self.assertEqual(f.reads_after_last_contaminant(last), Path("bowtie2/nonphix/cow.L1_2.fq.gz"))
        f.CONTAMINANTS = []
        self.assertEqual(f.reads_after_last_contaminant(last), Path("fastp/cow.L1_2.fq.gz"))


class Alignments(unittest.TestCase):
    def setUp(self):
        self.f = rules("align/__functions__.smk", SAMPLE_LIBRARY=SAMPLE_LIBRARY, CLEAN_READS=Path("clean"), switch=rules("helpers/__functions__.smk").switch)

    def test_reads_and_read_groups_are_in_the_same_order(self):
        cow = wildcards(sample_id="cow")
        self.assertEqual(self.f.libraries_of_sample(cow), ["L1", "L2"])
        self.assertEqual(self.f.clean_reads_of_sample(2)(cow), [Path("clean/cow.L1_2.fq.gz"), Path("clean/cow.L2_2.fq.gz")])
        self.assertEqual(self.f.read_groups(cow), "ID:cow.L1 SM:cow LB:L1 PL:ILLUMINA , ID:cow.L2 SM:cow LB:L2 PL:ILLUMINA")

    def test_options_for_genomes_with_and_without_introns(self):
        settings = dict(introns="True", twopass="Basic", max_intron=5000)
        found = self.f.splicing_options(settings)
        for option in ("--twopassMode Basic", "--alignIntronMax 5000", "--alignMatesGapMax 5000", "--outSAMstrandField intronMotif"):
            self.assertIn(option, found)
        self.assertEqual(self.f.splicing_options({**settings, "introns": "False"}), "--twopassMode None --alignIntronMax 1")
        with self.assertRaisesRegex(ValueError, "align: star: introns"):
            self.f.splicing_options({**settings, "introns": "some"})

    def test_library_types_of_salmon(self):
        f = rules("quantify/__functions__.smk")
        self.assertEqual([f.salmon_library_type(name) for name in ("auto", "unstranded", "forward", "reverse")], ["A", "IU", "ISF", "ISR"])


if __name__ == "__main__":
    unittest.main()
