#!/usr/bin/env python3
"""Minimal executed R-script tests (stdlib + Rscript).

Uses tiny empty stub packages in a temporary R library so the real R scripts
load their declared dependencies, parse arguments, read fixtures, and reach
the branch under test without needing the full Bioconductor stack.  The
cluster-column and duplicate-barcode guards in scrna_qc_doublet.R are executed
on real gzip MEX fixtures; run_ascat.R argument/BAM validation is executed on
missing/present stubs.
"""
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
RSCRIPT = shutil.which("Rscript")
R = shutil.which("R")


def make_stub_package(lib, name):
    pkg = Path(lib).parent / ("pkg_" + name)
    (pkg / "R").mkdir(parents=True, exist_ok=True)
    (pkg / "DESCRIPTION").write_text(
        f"Package: {name}\nVersion: 0.1\nTitle: stub\n"
        f"Description: test stub for venus R branches.\nLicense: MIT\n")
    (pkg / "NAMESPACE").write_text("")
    proc = subprocess.run([R, "CMD", "INSTALL", "-l", str(lib), str(pkg)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise AssertionError(proc.stderr)


def r_env(lib, td):
    env = os.environ.copy()
    env["R_LIBS_USER"] = str(lib)
    return env


@unittest.skipUnless(RSCRIPT and R, "Rscript/R not available")
class RScriptBranches(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls._tmp.name)
        cls.lib = cls.root / "rlib"
        cls.lib.mkdir()
        for pkg in ("ASCAT", "SingleCellExperiment", "scDblFinder", "celda"):
            make_stub_package(cls.lib, pkg)
        # Matrix is a recommended R package; ensure it is visible.
        probe = subprocess.run(
            [RSCRIPT, "-e", 'library(Matrix); cat("ok\\n")'],
            capture_output=True, text=True, env=r_env(cls.lib, cls.root))
        cls.have_matrix = probe.returncode == 0

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def _run(self, script, args, cwd):
        return subprocess.run(
            [RSCRIPT, str(REPO / "scripts" / script), *args],
            cwd=cwd, env=r_env(self.lib, cwd), capture_output=True, text=True)

    def test_run_ascat_argument_and_bam_validation(self):
        td = self.root / "ascat"
        td.mkdir(exist_ok=True)
        proc = self._run("run_ascat.R", [], td)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("missing required argument --tumor", proc.stderr)

        bam = td / "tumor.bam"
        bam.write_text("not-a-bam")
        gc = td / "gc.txt"; gc.write_text("x\n")
        rt = td / "rt.txt"; rt.write_text("x\n")
        args = ["--tumor", str(bam), "--normal", str(td / "normal.bam"),
                "--tumor-name", "T", "--normal-name", "N",
                "--outdir", str(td / "out"), "--refdir", str(td),
                "--gc", str(gc), "--rt", str(rt)]
        proc2 = self._run("run_ascat.R", args, td)
        self.assertNotEqual(proc2.returncode, 0)
        self.assertIn("BAM index not found", proc2.stderr)

        (td / "tumor.bam.bai").write_text("bai")
        proc3 = self._run("run_ascat.R", args, td)
        self.assertNotEqual(proc3.returncode, 0)
        self.assertIn("BAM not found", proc3.stderr)

    def _write_mex(self, td, prefix, genes, barcodes, counts):
        import gzip
        mat = td / f"{prefix}_matrix.mtx.gz"
        feat = td / f"{prefix}_features.tsv.gz"
        bc = td / f"{prefix}_barcodes.tsv.gz"
        nrow, ncol = len(genes), len(barcodes)
        entries = []
        for (i, j), v in counts.items():
            entries.append((i + 1, j + 1, v))
        with gzip.open(mat, "wt") as fh:
            fh.write("%%MatrixMarket matrix coordinate real general\n")
            fh.write(f"{nrow} {ncol} {len(entries)}\n")
            for i, j, v in entries:
                fh.write(f"{i} {j} {v}\n")
        with gzip.open(feat, "wt") as fh:
            for g in genes:
                fh.write(f"{g}\t{g}\n")
        with gzip.open(bc, "wt") as fh:
            for b in barcodes:
                fh.write(b + "\n")
        return str(mat), str(feat), str(bc)

    def test_scrna_qc_doublet_cluster_column_guard(self):
        if not self.have_matrix:
            self.skipTest("R Matrix package unavailable")
        td = self.root / "scrna"; td.mkdir(exist_ok=True)
        genes = ["G1", "G2"]
        fmat = self._write_mex(td, "f", genes, ["AAAC-1", "AAAG-1"],
                               {(0, 0): 5, (1, 0): 1, (0, 1): 2})
        # raw adds one non-zero empty-droplet barcode
        rmat = self._write_mex(td, "r", genes,
                               ["AAAC-1", "AAAG-1", "EMPTY-1"],
                               {(0, 0): 5, (1, 0): 1, (0, 1): 2, (1, 2): 3})
        cl = td / "cluster.csv"
        cl.write_text("barcode,Predicted cell type\nAAAC-1,T cell\n")
        args = [*fmat, *rmat, str(cl), str(td / "cells.tsv"),
                str(td / "summary.tsv"), str(td / "decontx.log"), "S1"]
        proc = self._run("scrna_qc_doublet.R", args, td)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("no recognized cluster column", proc.stderr)
        self.assertFalse((td / "summary.tsv").exists())

        # duplicate barcodes in cluster.csv also fail before doublet calling
        cl.write_text("barcode,cluster\nAAAC-1,c0\nAAAC-1,c1\n")
        proc2 = self._run("scrna_qc_doublet.R", args, td)
        self.assertNotEqual(proc2.returncode, 0)
        self.assertIn("duplicated barcode ids", proc2.stderr)
        self.assertFalse((td / "summary.tsv").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
