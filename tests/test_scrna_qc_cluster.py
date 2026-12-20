#!/usr/bin/env python3
"""Tests for scrna_qc_cluster.py cluster-column and duplicate-barcode guards."""
import csv
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPT = os.path.join(REPO, "scripts", "scrna_qc_cluster.py")


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def run(tmp):
    out = os.path.join(tmp, "clusters.tsv")
    proc = subprocess.run(
        [sys.executable, SCRIPT,
         "--cluster", os.path.join(tmp, "cluster.csv"),
         "--markers", os.path.join(tmp, "marker.csv"),
         "--sample", "S1", "--output", out],
        capture_output=True, text=True)
    return proc, out


MARKERS = ("cluster\tgene\tscore\nc0\tEGFR\t2.0\n")


class ScrnaQcCluster(unittest.TestCase):
    def test_valid_cluster_table(self):
        with tempfile.TemporaryDirectory() as td:
            write(os.path.join(td, "cluster.csv"),
                  "barcode,cluster\nA,c0\nB,c0\nC,c1\n")
            write(os.path.join(td, "marker.csv"), MARKERS)
            proc, out = run(td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual({r["cluster"]: r["n_cells"] for r in rows},
                             {"c0": "2", "c1": "1"})

    def test_missing_cluster_column_fails_not_last_column(self):
        with tempfile.TemporaryDirectory() as td:
            # dnbc4tools' last column is often "Predicted cell type";
            # treating it as cluster labels was the audit false-positive.
            write(os.path.join(td, "cluster.csv"),
                  "barcode,Predicted cell type\nA,T cell\nB,B cell\n")
            write(os.path.join(td, "marker.csv"), MARKERS)
            proc, out = run(td)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("no recognized cluster column", proc.stderr)
            self.assertFalse(os.path.exists(out))

    def test_duplicate_barcodes_fail_loud(self):
        with tempfile.TemporaryDirectory() as td:
            write(os.path.join(td, "cluster.csv"),
                  "barcode,cluster\nA,c0\nA,c1\n")
            write(os.path.join(td, "marker.csv"), MARKERS)
            proc, out = run(td)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("duplicate barcode", proc.stderr)
            self.assertFalse(os.path.exists(out))


if __name__ == "__main__":
    unittest.main(verbosity=2)
