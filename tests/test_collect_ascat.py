#!/usr/bin/env python3
"""Offline tests for collect_ascat (issue #33 N9).

Covers header-once concatenation across per-pair purity/ploidy tables,
input-order preservation, empty-input warning/skip, column-order realignment
and hard failure on a differing column set, trailing newline, all-empty
inputs returning exit 1, and the stderr summary line.

Run: python3 tests/test_collect_ascat.py   (stdlib only)
"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPT = os.path.join(REPO, "scripts", "collect_ascat.py")

HDR = "pair\tsample\tpurity\tploidy\taberr\n"
PT01 = HDR + "Pt01\tPt01-TD\t0.62\t2.1\t0.04\n"
PT02 = HDR + "Pt02\tPt02-TD\t0.48\t3.0\t0.07\n"


def write(d, name, text):
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write(text)
    return p


def run(inputs, td):
    out = os.path.join(td, "cohort_ascat.tsv")
    proc = subprocess.run(
        [sys.executable, SCRIPT, "--inputs", *inputs, "--output", out],
        capture_output=True, text=True)
    return proc, out


class CollectAscat(unittest.TestCase):
    def test_concatenates_shared_header_once_in_input_order(self):
        with tempfile.TemporaryDirectory() as td:
            p2 = write(td, "Pt02.tsv", PT02)
            p1 = write(td, "Pt01.tsv", PT01)
            # input order (Pt02 first) is preserved, not sorted by filename
            proc, out = run([p2, p1], td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as fh:
                text = fh.read()
            self.assertEqual(text, HDR +
                             "Pt02\tPt02-TD\t0.48\t3.0\t0.07\n"
                             "Pt01\tPt01-TD\t0.62\t2.1\t0.04\n")
            self.assertTrue(text.endswith("\n"))
            self.assertIn("[collect_ascat] 2 pairs -> " + out, proc.stderr)

    def test_empty_input_warns_and_is_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            p1 = write(td, "Pt01.tsv", PT01)
            empty = write(td, "empty.tsv", "")
            proc, out = run([empty, p1], td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("WARNING empty input " + empty, proc.stderr)
            with open(out) as fh:
                self.assertEqual(fh.read(), HDR +
                                 "Pt01\tPt01-TD\t0.62\t2.1\t0.04\n")
            self.assertIn("1 pairs -> ", proc.stderr)

    def test_header_column_order_is_realigned(self):
        with tempfile.TemporaryDirectory() as td:
            other = ("pair\tsample\tploidy\tpurity\taberr\n"
                     "Pt02\tPt02-TD\t3.0\t0.48\t0.07\n")
            p1 = write(td, "Pt01.tsv", PT01)
            p2 = write(td, "Pt02.tsv", other)
            proc, out = run([p1, p2], td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("realigning column order in " + p2, proc.stderr)
            with open(out) as fh:
                lines = fh.read().splitlines()
            self.assertEqual(lines[0], HDR.rstrip("\n"))
            # values follow the first header's column order, never raw position
            self.assertEqual(lines[2],
                             "Pt02\tPt02-TD\t0.48\t3.0\t0.07")
            self.assertIn("2 pairs -> ", proc.stderr)

    def test_header_column_set_mismatch_fails_loud(self):
        with tempfile.TemporaryDirectory() as td:
            other = ("pair\tsample\tpurity\tploidy\n"
                     "Pt02\tPt02-TD\t0.48\t3.0\n")
            p1 = write(td, "Pt01.tsv", PT01)
            p2 = write(td, "Pt02.tsv", other)
            proc, out = run([p1, p2], td)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("ERROR header mismatch in " + p2, proc.stderr)
            self.assertFalse(os.path.exists(out))

    def test_header_only_input_produces_header_only_output(self):
        with tempfile.TemporaryDirectory() as td:
            h = write(td, "only_header.tsv", HDR)
            proc, out = run([h], td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as fh:
                self.assertEqual(fh.read(), HDR)
            self.assertIn("0 pairs -> ", proc.stderr)

    def test_all_inputs_empty_returns_nonzero_and_writes_nothing(self):
        with tempfile.TemporaryDirectory() as td:
            e1 = write(td, "e1.tsv", "")
            e2 = write(td, "e2.tsv", "")
            proc, out = run([e1, e2], td)
            self.assertEqual(proc.returncode, 1)
            self.assertIn("no input rows", proc.stderr)
            self.assertFalse(os.path.exists(out))


if __name__ == "__main__":
    unittest.main(verbosity=2)
