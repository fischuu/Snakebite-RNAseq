"""The functions of this pipeline's own rules"""
import unittest
from pathlib import Path

import pandas as pd
from pipeline import rules, wildcards

SAMPLES = pd.DataFrame([("cow", "L1", "cow_L1_1.fq", "cow_L1_2.fq"), ("cow", "L2", "cow_L2_1.fq", "cow_L2_2.fq"), ("bull", "L1", "bull_1.fq", "bull_2.fq")],
                       columns=["sample_id", "library_id", "read1", "read2"])
cow = wildcards(sample_id="cow", library_id="L2")


class Helpers(unittest.TestCase):
    def test_memory_doubles(self):
        memory = rules("helpers/__functions__.smk").double_ram(4)
        self.assertEqual([memory(None, attempt) for attempt in (1, 2, 3)], [4096, 8192, 16384])

    def test_attempt(self):
        self.assertEqual(rules("helpers/__functions__.smk").get_attempt(None, 2), 2)


class Reads(unittest.TestCase):
    def test_files_of_one_library(self):
        f = rules("reads/__functions__.smk", samples=SAMPLES)
        self.assertEqual(f._reads_sample_row(cow)["read1"], "cow_L2_1.fq")
        self.assertEqual((f.get_raw_read1(cow), f.get_raw_read2(cow)), ("cow_L2_1.fq", "cow_L2_2.fq"))

    def test_all_lanes_of_one_sample_in_the_same_order(self):
        f = rules("preprocess/__functions__.smk", samples=SAMPLES)
        self.assertEqual(f.get_concatenation_inputs_read1(cow), ["cow_L1_1.fq", "cow_L2_1.fq"])
        self.assertEqual(f.get_concatenation_inputs_read2(cow), ["cow_L1_2.fq", "cow_L2_2.fq"])


class Decontamination(unittest.TestCase):
    def functions(self, *contaminants):
        return rules("decontaminate/__functions__.smk", CONTAM_NAMES=list(contaminants), TRIMMED=Path("trimmed"), DECONTAM_STAR=Path("star"))

    def test_each_step_takes_what_the_one_before_left(self):
        f = self.functions("rrna", "phix")
        first, second = (wildcards(sample_id="cow", contam=c) for c in ("rrna", "phix"))
        self.assertEqual((f.get_decontam_chain_r1(first), f.get_decontam_chain_r2(first)), ("trimmed/cow_R1.trimmed.fastq.gz", "trimmed/cow_R2.trimmed.fastq.gz"))
        self.assertEqual((f.get_decontam_chain_r1(second), f.get_decontam_chain_r2(second)), ("star/rrna/cow_R1.fastq.gz", "star/rrna/cow_R2.fastq.gz"))
        with self.assertRaises(AssertionError):
            f._decontam_chain_input(first, 3)

    def test_the_last_step_gives_the_final_reads(self):
        f = self.functions("rrna", "phix")
        self.assertEqual((f.get_final_read1(cow), f.get_final_read2(cow)), ("star/phix/cow_R1.fastq.gz", "star/phix/cow_R2.fastq.gz"))
        with self.assertRaises(AssertionError):
            f._final_preprocessed_read(cow, 0)

    def test_without_contaminants_the_trimmed_reads_are_final(self):
        self.assertEqual(self.functions().get_final_read2(cow), "trimmed/cow_R2.trimmed.fastq.gz")


if __name__ == "__main__":
    unittest.main()
