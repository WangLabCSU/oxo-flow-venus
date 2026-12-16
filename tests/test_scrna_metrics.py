#!/usr/bin/env python3
"""Tests for scrna_metrics N13 disclosure + doublet/ambient QC ingestion.

dnbc4tools 3.0 metrics_summary.xls carries no ambient-RNA / doublet fields:
the collector must emit explicit not_assessed markers (never blank, never
zero), promote REAL values from a future tool version (KEY_ALIASES), and
ingest N13 scDblFinder/DecontX summaries (doublet_pct, ambient_pct,
ambient_identifiable, cosine covariates) when present.

Run: python3 tests/test_scrna_metrics.py   (stdlib only)
"""
import csv
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import scrna_metrics as sm  # noqa: E402

# dnbc4tools 3.0-style headered metrics (no doublet/ambient anywhere)
DNBC3_XLS = (
    "Sample\tEstimated number of cell\tMean reads per cell\t"
    "Median UMI counts per cell\tSequencing saturation\tFraction reads in cell\n"
    "Pt01\t7,390\t45,000\t28,000\t83.76%\t97.25%\n")

# hypothetical future version that reports doublets/ambient
DNBC4_XLS = (
    "Sample\tEstimated number of cell\tDoublet rate\tAmbient rate\n"
    "Pt01\t7390\t1.2%\t0.8%\n")

# Synthetic N13 QC summary rows shaped like scrna_qc_doublet.R output.
# Fixtures, NOT measurements. Real cohort values live in the run dirs'
# scrna/qc/*.doublet_ambient.tsv.
QC_HIGH = (
    "sample\tn_cells\tn_singlet\tn_doublet\tdoublet_pct\t"
    "decontx_contamination_median\tdecontx_contamination_mean\t"
    "decontx_contamination_q25\tdecontx_contamination_q75\t"
    "n_empty_barcodes\tn_empty_nonzero\tn_clusters\t"
    "n_cluster_matched\tn_cluster_unmatched\t"
    "ambient_cell_cosine\tambient_cluster_cosine_median\t"
    "ambient_cluster_cosine_min\tseed\n"
    "GC01\t8837\t8037\t800\t9.0528\t0.7367\t0.6800\t0.4963\t0.9200\t"
    "2316064\t2284594\t9\t7980\t857\t0.9546\t0.9400\t0.5291\t20261216\n")

QC_IDENT = (
    "sample\tn_cells\tn_singlet\tn_doublet\tdoublet_pct\t"
    "decontx_contamination_median\tdecontx_contamination_mean\t"
    "decontx_contamination_q25\tdecontx_contamination_q75\t"
    "n_empty_barcodes\tn_empty_nonzero\tn_clusters\t"
    "n_cluster_matched\tn_cluster_unmatched\t"
    "ambient_cell_cosine\tambient_cluster_cosine_median\t"
    "ambient_cluster_cosine_min\tseed\n"
    "Pt01\t7390\t6845\t545\t7.3748\t0.195\t0.293\t0.131\t0.358\t"
    "2285876\t2285876\t14\t6667\t723\t0.6514\t0.7588\t0.6514\t20261216\n")

# Edge case: cosine not finite (NaN) in the QC summary
QC_NAN_COS = QC_HIGH.replace("0.9546", "NaN")


def run_cli(metrics_payload, out):
    with tempfile.TemporaryDirectory() as d:
        m = os.path.join(d, "metrics_summary.xls")
        with open(m, "w") as fh:
            fh.write(metrics_payload)
        proc = subprocess.run(
            [sys.executable, os.path.join(REPO, "scripts", "scrna_metrics.py"),
             "--metrics", m, "--samples", "Pt01", "--output", out],
            capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        with open(out) as fh:
            return list(csv.DictReader(fh, delimiter="\t")), proc.stderr


def run_inputs(payloads, out):
    """payloads: dict of relative path -> content. Runs --inputs routing."""
    with tempfile.TemporaryDirectory() as d:
        paths = []
        for rel, content in payloads.items():
            p = os.path.join(d, rel)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w") as fh:
                fh.write(content)
            paths.append(p)
        proc = subprocess.run(
            [sys.executable, os.path.join(REPO, "scripts", "scrna_metrics.py"),
             "--inputs", *paths, "--output", out],
            capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        with open(out) as fh:
            return {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}, proc.stderr


class Disclosure(unittest.TestCase):
    def test_dnbc3_emits_not_assessed_markers(self):
        with tempfile.TemporaryDirectory() as d:
            rows, stderr = run_cli(DNBC3_XLS, os.path.join(d, "out.tsv"))
        self.assertEqual(len(rows), 1)
        r = rows[0]
        self.assertEqual(r["doublet_pct"], "not_assessed(tool_lacks)")
        self.assertEqual(r["ambient_pct"], "not_assessed(tool_lacks)")
        self.assertEqual(r["estimated_cells"], "7390")
        self.assertEqual(r["sequencing_saturation"], "83.76%")
        self.assertIn("not_assessed", stderr)

    def test_future_tool_values_promoted(self):
        with tempfile.TemporaryDirectory() as d:
            rows, _ = run_cli(DNBC4_XLS, os.path.join(d, "out.tsv"))
        r = rows[0]
        self.assertEqual(r["doublet_pct"], "1.2%")
        self.assertEqual(r["ambient_pct"], "0.8%")
        self.assertNotIn("not_assessed", r.values())

    def test_marker_module_constant(self):
        self.assertEqual(sm.NOT_ASSESSED_DEFAULTS["doublet_pct"],
                         "not_assessed(tool_lacks)")
        self.assertEqual(sm.NOT_ASSESSED_DEFAULTS["ambient_pct"],
                         "not_assessed(tool_lacks)")
        self.assertEqual(sm.KEY_ALIASES["doublet_rate"], "doublet_pct")
        self.assertEqual(sm.KEY_ALIASES["ambient_fraction"], "ambient_pct")


class QCIngestion(unittest.TestCase):
    def test_inputs_routing_and_qc_promotion(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            rows, stderr = run_inputs({
                "count/GC01/outs/metrics_summary.xls": DNBC3_XLS.replace("Pt01", "GC01"),
                "qc/GC01.doublet_ambient.tsv": QC_HIGH,
            }, out)
        r = rows["GC01"]
        self.assertEqual(r["doublet_pct"], "9.0528")
        self.assertAlmostEqual(float(r["ambient_pct"]), 73.67, places=1)
        self.assertEqual(r["ambient_pct_method"], "decontx_median_contamination")
        # cosine 0.9546 >= 0.90 -> ambient not identifiable
        self.assertEqual(r["ambient_identifiable"], "false")
        self.assertEqual(r["ambient_cell_cosine"], "0.9546")
        self.assertEqual(r["n_cells"], "8837")
        self.assertEqual(r["seed"], "20261216")
        self.assertIn("1/1 samples", stderr)

    def test_identifiable_low_cosine(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            rows, _ = run_inputs({
                "count/Pt01/outs/metrics_summary.xls": DNBC3_XLS,
                "qc/Pt01.doublet_ambient.tsv": QC_IDENT,
            }, out)
        r = rows["Pt01"]
        self.assertEqual(r["doublet_pct"], "7.3748")
        self.assertAlmostEqual(float(r["ambient_pct"]), 19.5, places=1)
        self.assertEqual(r["ambient_identifiable"], "true")

    def test_mixed_qc_and_missing_keeps_marker(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            rows, stderr = run_inputs({
                "count/GC01/outs/metrics_summary.xls": DNBC3_XLS.replace("Pt01", "GC01"),
                "count/GC02/outs/metrics_summary.xls": DNBC3_XLS.replace("Pt01", "GC02"),
                "qc/GC01.doublet_ambient.tsv": QC_HIGH,
            }, out)
        self.assertEqual(rows["GC01"]["doublet_pct"], "9.0528")
        self.assertEqual(rows["GC02"]["doublet_pct"], "not_assessed(tool_lacks)")
        self.assertEqual(rows["GC02"]["ambient_pct"], "not_assessed(tool_lacks)")
        self.assertIn("1/2 samples", stderr)


class N13EdgeCases(unittest.TestCase):
    def test_nan_cosine_is_not_assessed(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            rows, _ = run_inputs({
                "count/GC01/outs/metrics_summary.xls": DNBC3_XLS.replace("Pt01", "GC01"),
                "qc/GC01.doublet_ambient.tsv": QC_NAN_COS,
            }, out)
        self.assertEqual(rows["GC01"]["ambient_identifiable"],
                         "not_assessed(no_cosine)")

    def test_missing_qc_defaults_cover_method_and_identifiable(self):
        with tempfile.TemporaryDirectory() as d:
            rows, _ = run_cli(DNBC3_XLS, os.path.join(d, "out.tsv"))
        r = rows[0]
        self.assertEqual(r["ambient_pct_method"], "not_assessed(tool_lacks)")
        self.assertEqual(r["ambient_identifiable"], "not_assessed(no_cosine)")

    def test_na_covariates_not_promoted(self):
        qc = QC_HIGH.replace("0.9400", "NA").replace("857", "NA")
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            rows, _ = run_inputs({
                "count/GC01/outs/metrics_summary.xls": DNBC3_XLS.replace("Pt01", "GC01"),
                "qc/GC01.doublet_ambient.tsv": qc,
            }, out)
        r = rows["GC01"]
        self.assertNotIn("NA", (r.get("ambient_cluster_cosine_median") or "").split())
        self.assertNotIn("NA", r.values())
        self.assertEqual(r.get("n_cluster_unmatched", ""), "")

    def test_cluster_coverage_columns_promoted(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            rows, _ = run_inputs({
                "count/GC01/outs/metrics_summary.xls": DNBC3_XLS.replace("Pt01", "GC01"),
                "qc/GC01.doublet_ambient.tsv": QC_HIGH,
            }, out)
        r = rows["GC01"]
        self.assertEqual(r["n_cluster_matched"], "7980")
        self.assertEqual(r["n_cluster_unmatched"], "857")

    def test_metrics_without_samples_fails_cleanly(self):
        with tempfile.TemporaryDirectory() as d:
            m = os.path.join(d, "metrics_summary.xls")
            with open(m, "w") as fh:
                fh.write(DNBC3_XLS)
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts", "scrna_metrics.py"),
                 "--metrics", m, "--output", os.path.join(d, "out.tsv")],
                capture_output=True, text=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("--samples", proc.stderr)

    def test_unknown_input_basename_skipped(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            files = {
                "count/GC01/outs/metrics_summary.xls": DNBC3_XLS.replace("Pt01", "GC01"),
                "qc/GC01.doublet_ambient.tsv": QC_HIGH,
                "qc/README.txt": "extra",
            }
            paths = []
            for rel, content in files.items():
                p = os.path.join(d, rel)
                os.makedirs(os.path.dirname(p), exist_ok=True)
                with open(p, "w") as fh:
                    fh.write(content)
                paths.append(p)
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts", "scrna_metrics.py"),
                 "--inputs", *paths, "--output", out],
                capture_output=True, text=True)
            with open(out) as fh:
                rows = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("skipping unrecognized", proc.stderr)
            self.assertEqual(rows["GC01"]["doublet_pct"], "9.0528")

    def test_missing_qc_file_listed_keeps_markers(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out.tsv")
            metrics = os.path.join(d, "count", "GC01", "outs", "metrics_summary.xls")
            os.makedirs(os.path.dirname(metrics), exist_ok=True)
            with open(metrics, "w") as fh:
                fh.write(DNBC3_XLS.replace("Pt01", "GC01"))
            missing = os.path.join(d, "qc", "GC01.doublet_ambient.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts", "scrna_metrics.py"),
                 "--inputs", metrics, missing, "--output", out],
                capture_output=True, text=True)
            with open(out) as fh:
                rows = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("QC summary missing", proc.stderr)
            self.assertEqual(rows["GC01"]["ambient_identifiable"],
                             "not_assessed(no_cosine)")


if __name__ == "__main__":
    unittest.main(verbosity=2)
