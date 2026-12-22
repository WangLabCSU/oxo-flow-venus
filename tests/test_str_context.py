#!/usr/bin/env python3
"""Offline tests for str_context (issue #33 N9).

Covers best_repeat shortest-unit precedence, per-length run thresholds and
overlap with the indel interval (adjacent window repeats rejected), .fai
random-access FASTA fetch (line-wrapped FASTA, contig-edge clamping,
unknown contig), maf_indels filtering (SNP skipped, comment lines ignored),
annotate window clipping at contig start, and CLI end-to-end (summary
lines + per-sample TSV; header-only TSV for an indel-free MAF).

Run: python3 tests/test_str_context.py   (stdlib only)
"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPTS = os.path.join(REPO, "scripts")
sys.path.insert(0, SCRIPTS)

import str_context as sc  # noqa: E402

# 120-base fixture written as two 60-base lines:
# 61-66 TTTTTT homopolymer; 70-81 (CAG)x4; 86-93 (AT)x4.
LINE1 = "GATTACAGTCGATCGTTAGCCATGACCTGAATGCCTAGGTCAACGTTCGATAGCGTTACG"
LINE2 = "TTTTTTGACCAGCAGCAGCAGTCATATATATATGTAACGTTCCAAGGTCCTGAACATGCA"
SEQ = LINE1 + LINE2
assert len(LINE1) == 60 and len(LINE2) == 60


def write_fasta(td):
    fa = os.path.join(td, "ref.fa")
    with open(fa, "w") as fh:
        fh.write(">chr1\n" + LINE1 + "\n" + LINE2 + "\n")
    with open(fa + ".fai", "w") as fh:
        # name, length, offset, line_bases, line_width
        fh.write("chr1\t120\t6\t60\t61\n")
    return fa


MAF_HDR = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
           "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Type"]
MAF_ROWS = [
    ["G1", "chr1", 63, 64, "TT", "T", "DEL"],   # mono T run
    ["G2", "chr1", 73, 74, "AG", "A", "DEL"],   # window 58..89 has T run
    ["G3", "chr1", 88, 88, "A", "AT", "INS"],   # window has (AT)x4 -> di
    ["G4", "chr1", 100, 100, "C", "T", "SNP"],  # skipped
    ["G5", "chr1", 4, 4, "A", "AG", "INS"],     # no repeat in clipped window
]


def write_maf(td, rows=MAF_ROWS, name="Pt01.maf"):
    path = os.path.join(td, name)
    with open(path, "w") as fh:
        fh.write("#version 2.4\n")
        fh.write("\t".join(MAF_HDR) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return path


class BestRepeat(unittest.TestCase):
    def test_shortest_unit_and_thresholds(self):
        self.assertEqual(sc.best_repeat("TTTTTT"), (1, "T", 6))
        self.assertEqual(sc.best_repeat("ACACACAC"), (2, "AC", 8))
        self.assertEqual(sc.best_repeat("ACACACA"), (0, "", 0))
        self.assertEqual(sc.best_repeat("CAGCAGCAG"), (3, "CAG", 9))
        self.assertEqual(sc.best_repeat("CAGCAGCA"), (0, "", 0))
        self.assertEqual(sc.best_repeat("AAACAAACAAAC"), (4, "AAAC", 12))
        self.assertEqual(sc.best_repeat("ACGTAACGTAACGTA"), (5, "ACGTA", 15))
        self.assertEqual(sc.best_repeat("ACGTAACGTAA"), (0, "", 0))
        self.assertEqual(sc.best_repeat("ACGTTAC" * 4), (0, "", 0))

    def test_longest_run_across_offsets(self):
        self.assertEqual(sc.best_repeat("CATTTGATTTTTGA"), (1, "T", 5))
        self.assertEqual(sc.best_repeat("ACGTTGCAGT"[:4] + "GC"), (0, "", 0))

    def test_repeat_must_overlap_indel_interval(self):
        # Audit reproduction: homopolymers at both ends of the ±15 bp window
        # must not be attributed to an indel sitting on the lone T between them.
        w = "AAAAAAAACCCCCCCCCCCCCCTGGGGGGGG"
        self.assertEqual(sc.best_repeat(w, 22, 23), (0, "", 0))
        # The same window IS an STR when the indel interval overlaps a run.
        self.assertEqual(sc.best_repeat(w, 9, 11), (1, "C", 14))
        self.assertEqual(sc.best_repeat(w, 25, 27), (1, "G", 8))
        # Adjacent homopolymers: an indel inside the G run is not a T repeat.
        self.assertEqual(sc.best_repeat("TTTTTTGGGGGGGG", 8, 10), (1, "G", 8))
        self.assertEqual(sc.best_repeat("TTTTTTGGGGGGGG", 3, 5), (1, "T", 6))
        # Dinucleotide overlap.
        self.assertEqual(sc.best_repeat("CCCCATATATATGGGG", 6, 8), (2, "AT", 8))
        # Half-open boundary: the C run ends where the indel begins.
        self.assertEqual(sc.best_repeat("CCCCCCCCTGTG", 8, 10), (0, "", 0))


class FastaReader(unittest.TestCase):
    def test_fetch_wrapped_fasta_and_clamping(self):
        with tempfile.TemporaryDirectory() as td:
            f = sc.Fasta(write_fasta(td))
            self.assertEqual(f.fetch("chr1", 1, 10), SEQ[:10])
            self.assertEqual(f.fetch("chr1", 55, 70), SEQ[54:70])
            self.assertEqual(f.fetch("chr1", 1, 120), SEQ)
            self.assertEqual(f.fetch("chr1", -20, 5), SEQ[:5])
            self.assertEqual(f.fetch("chr1", 115, 200), SEQ[114:])
            self.assertEqual(f.fetch("chr1", 200, 300), "")
            self.assertEqual(f.fetch("chr2", 1, 10), "")


class IndelAnnotate(unittest.TestCase):
    def test_annotate_counts_and_windows(self):
        with tempfile.TemporaryDirectory() as td:
            fa = write_fasta(td)
            sample, counts, rows = sc.annotate(write_maf(td), sc.Fasta(fa))
            self.assertEqual(sample, "Pt01")
            self.assertEqual(sum(counts.values()), 4)
            self.assertEqual(len(rows), 4)
            # 63-64 DEL: mono T run (61-66)
            self.assertEqual(rows[0][:4], ["chr1", 63, 64, "DEL"])
            self.assertEqual(rows[0][4:], [1, "T", 6])
            # 73-74 DEL: lies inside (CAG)x4 (70-81); the T run at 61-66 is
            # elsewhere in the window and must not win as a shorter unit.
            self.assertEqual(rows[1][4:], [3, "CAG", 12])
            # 88 INS: window 73..103 has (AT)x5 (84-93) overlapping 88 -> di
            self.assertEqual(rows[2][4:], [2, "AT", 10])
            # 4 INS: clipped window has no qualifying repeat
            self.assertEqual(rows[3][4:], [0, "", 0])

    def test_adjacent_repeat_not_attributed(self):
        # Position 67 sits between the T run (61-66) and the CAG run (70-81);
        # both lie in the ±15 bp window but neither overlaps this indel.
        with tempfile.TemporaryDirectory() as td:
            fa = write_fasta(td)
            maf = write_maf(td, rows=[["G6", "chr1", 67, 67, "G", "GT", "INS"]],
                            name="Pt03.maf")
            sample, counts, rows = sc.annotate(maf, sc.Fasta(fa))
            self.assertEqual(sample, "Pt03")
            self.assertEqual(rows[0][4:], [0, "", 0])
            self.assertEqual(counts[0], 1)
            self.assertEqual(sum(counts.values()), 1)

    def test_indel_free_and_snp_only_maf(self):
        with tempfile.TemporaryDirectory() as td:
            fa = write_fasta(td)
            maf = write_maf(td, rows=[["G1", "chr1", 10, 10, "C", "T", "SNP"]],
                            name="Pt02.maf")
            sample, counts, rows = sc.annotate(maf, sc.Fasta(fa))
            self.assertEqual(sample, "Pt02")
            self.assertEqual(sum(counts.values()), 0)
            self.assertEqual(rows, [])


class StrContextCli(unittest.TestCase):
    def test_cli_summary_and_tsv(self):
        with tempfile.TemporaryDirectory() as td:
            fa = write_fasta(td)
            maf1 = write_maf(td)
            maf2 = write_maf(td, rows=[["G1", "chr1", 63, 64, "TT", "T", "DEL"]],
                             name="Pt02.maf")
            outdir = os.path.join(td, "str_out")
            proc = subprocess.run(
                [sys.executable, os.path.join(SCRIPTS, "str_context.py"),
                 "--fasta", fa, "--maf", maf1, "--maf", maf2,
                 "--out-dir", outdir],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out = proc.stdout
            self.assertIn("[Pt01] indels=4 STR_annotated=3 (75.0%) mono=1 di=1 "
                          "longer=1 nonSTR=1", out)
            self.assertIn("[Pt02] indels=1 STR_annotated=1 (100.0%)", out)
            self.assertIn("[Pt01] mono share of annotated: 33.3%", out)
            self.assertIn("[Pt02] mono share of annotated: 100.0%", out)

            with open(os.path.join(outdir, "Pt01.str.tsv")) as fh:
                lines = fh.read().splitlines()
            self.assertEqual(
                lines[0].split("\t"),
                ["Chromosome", "Start_Position", "End_Position",
                 "Variant_Type", "Unit_Length", "Unit_Seq", "Run_Bases"])
            self.assertEqual(len(lines), 5)
            self.assertEqual(lines[2].split("\t")[:7],
                             ["chr1", "73", "74", "DEL", "3", "CAG", "12"])
            self.assertEqual(lines[3].split("\t")[:5],
                             ["chr1", "88", "88", "INS", "2"])
            with open(os.path.join(outdir, "Pt02.str.tsv")) as fh:
                self.assertEqual(len(fh.read().splitlines()), 2)

    def test_cli_without_out_dir_writes_nothing(self):
        with tempfile.TemporaryDirectory() as td:
            fa = write_fasta(td)
            maf = write_maf(td)
            before = set(os.listdir(td))
            proc = subprocess.run(
                [sys.executable, os.path.join(SCRIPTS, "str_context.py"),
                 "--fasta", fa, "--maf", maf],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(set(os.listdir(td)), before)
            self.assertIn("[Pt01] indels=4", proc.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
