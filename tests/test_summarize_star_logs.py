#!/usr/bin/env python3
"""Offline tests for summarize_star_logs (issue #33 N9).

Covers STAR Log.final.out metric extraction (all 10 metrics, '%' stripped,
whitespace trimmed), sample-name derivation from the log filename, missing
metrics left blank, CLI output column order, one row per input in order,
and the stderr summary line.

Run: python3 tests/test_summarize_star_logs.py   (stdlib only)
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

import summarize_star_logs as ssl  # noqa: E402

LOG_LINES = [
    "                                 Started job on |       Dec 01 10:00:00",
    "                          Number of input reads |       12345678",
    "                      Average input read length |       150",
    "                   Uniquely mapped reads number |       10000000",
    "                        Uniquely mapped reads % |       81.01%",
    "                         Average mapped length |       149.32",
    "                    Number of splices: Total |       2345678",
    "            Mismatch rate per base, % |       0.45%",
    "               Insertion rate per base |       0.02%",
    "                  Deletion rate per base |       0.03%",
    "% of reads mapped to multiple loci |       10.50%",
    "% of reads unmapped: too short |       8.49%",
]

EXPECTED_COLUMNS = [
    "sample", "total_reads", "uniquely_mapped_pct", "uniquely_mapped",
    "multi_mapped_pct", "unmapped_too_short_pct", "avg_mapped_length",
    "splices_total", "mismatch_rate_pct", "insertion_rate", "deletion_rate",
]


def write_log(d, name, lines):
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return p


class ParseLog(unittest.TestCase):
    def test_all_metrics_extracted_with_percent_stripped(self):
        with tempfile.TemporaryDirectory() as td:
            p = write_log(td, "Pt01-TR.Log.final.out", LOG_LINES)
            row = ssl.parse_log(p)
            self.assertEqual(row, {
                "sample": "Pt01-TR",
                "total_reads": "12345678",
                "uniquely_mapped_pct": "81.01",
                "uniquely_mapped": "10000000",
                "multi_mapped_pct": "10.50",
                "unmapped_too_short_pct": "8.49",
                "avg_mapped_length": "149.32",
                "splices_total": "2345678",
                "mismatch_rate_pct": "0.45",
                "insertion_rate": "0.02",
                "deletion_rate": "0.03",
            })

    def test_sample_name_variants(self):
        with tempfile.TemporaryDirectory() as td:
            cases = {
                "Pt01.Log.final.out": "Pt01",
                "Pt01-TR_Log.final.out": "Pt01-TR",
                "Pt01-Log.final.out": "Pt01",
                "Pt02-RNA.Log.final.out": "Pt02-RNA",
            }
            for fname, expected in cases.items():
                p = write_log(td, fname, LOG_LINES)
                self.assertEqual(ssl.parse_log(p)["sample"], expected, fname)

    def test_missing_metrics_absent_and_whitespace_trimmed(self):
        with tempfile.TemporaryDirectory() as td:
            p = write_log(td, "Pt03.Log.final.out", [
                "  Number of input reads | 500  ",
                "  Uniquely mapped reads % | 90.0% ",
            ])
            row = ssl.parse_log(p)
            self.assertEqual(row["total_reads"], "500")
            self.assertEqual(row["uniquely_mapped_pct"], "90.0")
            for missing in ("uniquely_mapped", "multi_mapped_pct",
                            "avg_mapped_length", "splices_total",
                            "deletion_rate"):
                self.assertNotIn(missing, row)

    def test_key_regex_does_not_confuse_pct_with_number_line(self):
        # "Uniquely mapped reads %" and "Uniquely mapped reads number"
        # must map to distinct columns
        with tempfile.TemporaryDirectory() as td:
            p = write_log(td, "s.Log.final.out", [
                "Uniquely mapped reads number | 11",
                "Uniquely mapped reads % | 22.5%",
                "Mismatch rate per base, % | 0.1%",
            ])
            row = ssl.parse_log(p)
            self.assertEqual(row["uniquely_mapped"], "11")
            self.assertEqual(row["uniquely_mapped_pct"], "22.5")
            self.assertEqual(row["mismatch_rate_pct"], "0.1")


class SummarizeCli(unittest.TestCase):
    def test_cli_header_row_order_and_blank_cells(self):
        with tempfile.TemporaryDirectory() as td:
            p1 = write_log(td, "Pt01-TR.Log.final.out", LOG_LINES)
            p2 = write_log(td, "Pt02-TR.Log.final.out", [
                "Number of input reads | 42",
            ])
            out = os.path.join(td, "star_qc.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(SCRIPTS,
                                              "summarize_star_logs.py"),
                 "--logs", p2, p1, "--output", out],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as fh:
                lines = fh.read().splitlines()
            self.assertEqual(lines[0].split("\t"), EXPECTED_COLUMNS)
            self.assertEqual(len(lines), 3)
            r2 = lines[1].split("\t")
            self.assertEqual(r2[0], "Pt02-TR")
            self.assertEqual(r2[1], "42")
            self.assertTrue(all(x == "" for x in r2[2:]))
            r1 = lines[2].split("\t")
            self.assertEqual(len(r1), len(EXPECTED_COLUMNS))
            self.assertEqual(r1[0], "Pt01-TR")
            self.assertEqual(r1[2], "81.01")
            self.assertIn("[summarize_star_logs] 2 samples -> " + out,
                          proc.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
