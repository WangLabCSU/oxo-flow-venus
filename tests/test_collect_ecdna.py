#!/usr/bin/env python3
"""Offline tests for collect_ecdna (issue #33 N9).

Covers counts-file '#' header stripping, input family routing by basename
(order-independent), unmatched-input / unrecognized-input warnings,
result_table Classification join via Feature ID = <sample>_<amp>_<feature>,
NA Feature ID skip, 0-amplicon pairs keeping their counts row with
header-only gene output, and deterministic pair ordering in the outputs.

Run: python3 tests/test_collect_ecdna.py   (stdlib only)
"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPT = os.path.join(REPO, "scripts", "collect_ecdna.py")

COUNTS_HDR = "#sample\tecDNA_count\tecdna_genes\n"
COUNTS_PT01 = ("#sample\tecDNA_count\tecdna_genes\n"
               "Pt01-TD\t2\tERBB2,MET\n")
COUNTS_PT02 = ("#sample\tecDNA_count\tecdna_genes\n"
               "Pt02-TD\t0\t\n")

RESULT_HDR = ("Feature ID\tClassification\tSample Name\tAmplicon Number\n")
RESULT_PT01 = (
    "Feature ID\tClassification\tSample Name\tAmplicon Number\n"
    "Pt01-TD_1_1\tecDNA\tPt01-TD\t1\n"
    "Pt01-TD_2_1\tBFB\tPt01-TD\t2\n"
    "Pt01-TD_NA\tNA\tPt01-TD\tNA\n")
RESULT_PT02 = (
    "Feature ID\tClassification\tSample Name\tAmplicon Number\n"
    "Pt02-TD_NA\tNA\tPt02-TD\tNA\n")

GENE_HDR = ("sample_name\tamplicon_number\tfeature\tgene\tgene_cn\t"
            "truncated\tis_canonical_oncogene\n")
GENE_PT01 = (
    "sample_name\tamplicon_number\tfeature\tgene\tgene_cn\ttruncated\t"
    "is_canonical_oncogene\n"
    "Pt01-TD\t1\t1\tERBB2\t12.5\tFalse\tTrue\n"
    "Pt01-TD\t1\t1\tMET\t4.0\tTrue\tTrue\n"
    "Pt01-TD\t2\t1\tMYC\t3.0\tFalse\tTrue\n")

EXPECTED_COUNTS_HDR = "sample\tecDNA_count"
EXPECTED_GENES_HDR = ("sample\tamplicon\tclassification\tgene\tgene_cn\t"
                      "truncated\tis_canonical_oncogene")


def write(d, name, text):
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write(text)
    return p


def make_pair_dir(td, pair, counts, result=None, genes=None):
    d = os.path.join(td, "ecdna", pair)
    os.makedirs(d, exist_ok=True)
    c = write(d, f"{pair}_ecDNA_counts.tsv", counts)
    r = write(d, f"{pair}_result_table.tsv", result) if result else None
    g = write(d, f"{pair}_gene_list.tsv", genes) if genes else None
    return c, r, g


def run(inputs, td):
    counts_out = os.path.join(td, "cohort_ecdna.tsv")
    genes_out = os.path.join(td, "ecdna_genes.tsv")
    proc = subprocess.run(
        [sys.executable, SCRIPT, "--inputs", *inputs,
         "--counts-output", counts_out, "--genes-output", genes_out],
        capture_output=True, text=True)
    return proc, counts_out, genes_out


def read_rows(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    return lines[0].split("\t"), [ln.split("\t") for ln in lines[1:]]


class CollectEcdna(unittest.TestCase):
    def test_full_collection_with_join_and_zero_amplicon_pair(self):
        with tempfile.TemporaryDirectory() as td:
            c1, r1, g1 = make_pair_dir(td, "Pt01", COUNTS_PT01, RESULT_PT01,
                                       GENE_PT01)
            c2, r2, g2 = make_pair_dir(td, "Pt02", COUNTS_PT02, RESULT_PT02,
                                       genes=GENE_HDR)
            # order-independent: mix counts/result/gene files arbitrarily
            inputs = [g1, r2, c2, c1, g2, r1]
            proc, cout, gout = run(inputs, td)
            self.assertEqual(proc.returncode, 0, proc.stderr)

            hdr, rows = read_rows(cout)
            self.assertEqual("\t".join(hdr), EXPECTED_COUNTS_HDR)
            # pair-sorted: Pt01 then Pt02; '#' stripped from header earlier
            self.assertEqual(rows, [["Pt01-TD", "2"], ["Pt02-TD", "0"]])

            hdr, rows = read_rows(gout)
            self.assertEqual("\t".join(hdr), EXPECTED_GENES_HDR)
            self.assertEqual(rows, [
                ["Pt01-TD", "1", "ecDNA", "ERBB2", "12.5", "False", "True"],
                ["Pt01-TD", "1", "ecDNA", "MET", "4.0", "True", "True"],
                ["Pt01-TD", "2", "BFB", "MYC", "3.0", "False", "True"],
            ])
            self.assertIn("2 pairs, 3 gene hits", proc.stderr)

    def test_unmatched_and_unrecognized_inputs_warn_but_succeed(self):
        with tempfile.TemporaryDirectory() as td:
            c1, r1, g1 = make_pair_dir(td, "Pt01", COUNTS_PT01, RESULT_PT01,
                                       GENE_PT01)
            d = os.path.join(td, "ecdna", "Pt09")
            os.makedirs(d)
            c9 = write(d, "Pt09_ecDNA_counts.tsv",
                       "#sample\tecDNA_count\nPt09-TD\t1\n")
            junk = write(td, "notes.txt", "hello\n")
            proc, cout, gout = run([c1, r1, g1, c9, junk], td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("unrecognized input", proc.stderr)
            self.assertIn("unmatched input for pair Pt09", proc.stderr)
            # unmatched pair still contributes its counts row, no genes
            _, rows = read_rows(cout)
            self.assertEqual(rows, [["Pt01-TD", "2"], ["Pt09-TD", "1"]])
            _, grows = read_rows(gout)
            self.assertEqual(len(grows), 3)

    def test_no_amplicons_anywhere_gives_header_only_genes(self):
        with tempfile.TemporaryDirectory() as td:
            c, r, _ = make_pair_dir(td, "Pt02", COUNTS_PT02, RESULT_PT02)
            proc, cout, gout = run([c, r], td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(cout) as fh:
                self.assertEqual(fh.read(),
                                 EXPECTED_COUNTS_HDR + "\nPt02-TD\t0\n")
            with open(gout) as fh:
                self.assertEqual(fh.read(), EXPECTED_GENES_HDR + "\n")
            self.assertIn("1 pairs, 0 gene hits", proc.stderr)

    def test_missing_result_table_leaves_classification_blank(self):
        with tempfile.TemporaryDirectory() as td:
            c, _, g = make_pair_dir(td, "Pt01", COUNTS_PT01, genes=GENE_PT01)
            proc, cout, gout = run([c, g], td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("unmatched input for pair Pt01", proc.stderr)
            _, rows = read_rows(gout)
            self.assertEqual(len(rows), 3)
            for row in rows:
                self.assertEqual(row[2], "")  # classification unknown


if __name__ == "__main__":
    unittest.main(verbosity=2)
