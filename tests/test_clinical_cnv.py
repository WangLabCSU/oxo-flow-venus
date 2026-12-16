#!/usr/bin/env python3
"""Offline tests for clinical_cnv (issue #33 N9).

Covers GTF gene-span extraction, CNVkit segment -> gene mapping with the
conservative amp/del thresholds, focal vs broad classification by segment
length, ecDNA flag joining, canonical-chromosome filtering, amplification
priority when a gene touches both amp and del segments, custom CLI
thresholds, and the output column contract.

Run: python3 tests/test_clinical_cnv.py   (needs pandas; self-skips otherwise)
"""
import csv
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPTS = os.path.join(REPO, "scripts")
sys.path.insert(0, SCRIPTS)

HAVE_PANDAS = importlib.util.find_spec("pandas") is not None
if HAVE_PANDAS:
    import clinical_cnv as cc  # noqa: E402
else:  # pragma: no cover - dependency guard
    cc = None

PANEL_HDR = ["gene", "call_type", "disease_context", "therapy_context",
             "ecdna_relevant", "amp_tier"]
PANEL = [
    ["ERBB2", "amp", "gastric/GEJ", "anti-HER2", "yes", "II"],
    ["MET", "amp", "gastric", "METi", "yes", "III"],
    ["EGFR", "amp", "gastric/PanCa", "none", "yes", "III"],
    ["FGFR2", "amp", "gastric", "FGFRi", "yes", "III"],
    ["CLDN18", "amp", "gastric", "none", "no", "IV"],
    ["MTG", "amp", "none", "none", "no", "IV"],
]
GTF_ROWS = [
    ("chr17", 39700000, 39720000, "ERBB2"),
    ("chr7", 116000000, 116420000, "MET"),
    ("chr7", 55000000, 55200000, "EGFR"),
    ("chr10", 121480000, 121520000, "FGFR2"),
    ("chr3", 138000000, 138100000, "CLDN18"),
    ("chrM", 1000, 2000, "MTG"),
]
CNS_HDR = ["chromosome", "start", "end", "log2", "cn"]
CNS_ROWS = [
    # ERBB2: focal amp segment AND a del segment -> amp must win
    ["chr17", 39700000, 39720000, 1.5, 8],
    ["chr17", 39700000, 39720000, -2.0, 1],
    # MET: log2 amp but cn below --amp-cn 4 -> no call
    ["chr7", 116000000, 116420000, 0.6, 2],
    # EGFR: 10 Mb broad amplification
    ["chr7", 54500000, 64500000, 1.0, 5],
    # FGFR2: focal deletion
    ["chr10", 121480000, 121540000, -1.2, 1],
    # MTG on chrM: non-canonical chromosome -> filtered before overlap
    ["chrM", 1000, 2000, 5.0, 20],
]
OUT_COLS = ["gene", "call", "segment_log2", "segment_cn", "segment",
            "ecDNA_evidence", "disease_context", "therapy_context",
            "amp_tier"]


def write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return path


def write_gtf(path, rows=GTF_ROWS):
    with open(path, "w") as fh:
        fh.write("#!genome-build test\n")
        for chrom, s, e, name in rows:
            fh.write("\t".join([
                chrom, "HAVANA", "gene", str(s), str(e), ".", "+", ".",
                f'gene_id "ENSG_{name}.1"; gene_type "protein_coding"; '
                f'gene_name "{name}"; level 2']) + "\n")
        # an exon row that must be ignored by the gene-only parser
        fh.write("\t".join([
            "chr17", "HAVANA", "exon", "39700000", "39720000", ".", "+", ".",
            'gene_id "ENSG_ERBB2.1"; gene_name "ERBB2"']) + "\n")
    return path


def read_out(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    header = lines[0].split("\t")
    return header, [dict(zip(header, ln.split("\t"))) for ln in lines[1:]]


@unittest.skipUnless(HAVE_PANDAS, "needs pandas")
class GeneSpanParser(unittest.TestCase):
    def test_gene_spans_case_insensitive_and_gene_rows_only(self):
        with tempfile.TemporaryDirectory() as td:
            gtf = write_gtf(os.path.join(td, "g.gtf"))
            spans = cc.gene_spans_from_gtf(gtf, {"erbb2", "EGFR", "NOSUCH"})
            self.assertEqual(spans["ERBB2"], ("chr17", 39700000, 39720000))
            self.assertEqual(spans["EGFR"], ("chr7", 55000000, 55200000))
            self.assertNotIn("NOSUCH", spans)
            self.assertEqual(len(spans), 2)


@unittest.skipUnless(HAVE_PANDAS, "needs pandas")
class ClinicalCnvCli(unittest.TestCase):
    def _run(self, td, cns_rows=CNS_ROWS, cns_hdr=CNS_HDR, extra=()):
        panel = write_tsv(os.path.join(td, "panel.tsv"), PANEL_HDR, PANEL)
        gtf = write_gtf(os.path.join(td, "g.gtf"))
        cns = write_tsv(os.path.join(td, "call.cns"), cns_hdr, cns_rows)
        ecdna = write_tsv(os.path.join(td, "ecdna_genes.tsv"),
                          ["sample", "gene", "gene_cn"],
                          [["Pt01", "ERBB2", "12"],
                           ["Pt01", "erbb2", "12"],
                           ["Pt01", "XXX1", "3"]])
        out = os.path.join(td, "out.tsv")
        proc = subprocess.run(
            [sys.executable, os.path.join(SCRIPTS, "clinical_cnv.py"),
             "--cns", cns, "--gtf", gtf, "--panel", panel,
             "--ecdna-genes", ecdna, "--out", out, *extra],
            capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        return proc, read_out(out)

    def test_default_thresholds_and_row_contract(self):
        with tempfile.TemporaryDirectory() as td:
            proc, (header, rows) = self._run(td)
            self.assertEqual(header, OUT_COLS)
            by_gene = {r["gene"]: r for r in rows}
            # MET (cn 2), CLDN18 (no overlap), MTG (chrM filtered) dropped
            self.assertEqual(sorted(by_gene), ["EGFR", "ERBB2", "FGFR2"])

            erbb2 = by_gene["ERBB2"]
            # amp wins over the overlapping deletion even though del < threshold
            self.assertEqual(erbb2["call"], "focal_amplification")
            self.assertEqual(float(erbb2["segment_log2"]), 1.5)
            self.assertEqual(erbb2["segment_cn"], "8")
            self.assertEqual(erbb2["segment"],
                             "chr17:39700000-39720000(0.02Mb)")
            self.assertEqual(erbb2["ecDNA_evidence"], "yes")
            self.assertEqual(erbb2["amp_tier"], "II")
            self.assertEqual(erbb2["disease_context"], "gastric/GEJ")
            self.assertEqual(erbb2["therapy_context"], "anti-HER2")

            egfr = by_gene["EGFR"]
            self.assertEqual(egfr["call"], "amplification")  # 10 Mb > 5 Mb
            self.assertEqual(egfr["segment_cn"], "5")
            self.assertEqual(egfr["segment"],
                             "chr7:54500000-64500000(10.00Mb)")
            self.assertEqual(egfr["ecDNA_evidence"], "")

            fgfr2 = by_gene["FGFR2"]
            self.assertEqual(fgfr2["call"], "focal_deletion")
            self.assertEqual(float(fgfr2["segment_log2"]), -1.2)
            self.assertEqual(fgfr2["segment_cn"], "1")
            self.assertEqual(fgfr2["segment"],
                             "chr10:121480000-121540000(0.06Mb)")
            self.assertEqual(fgfr2["ecDNA_evidence"], "")
            self.assertIn("panel genes with GTF spans: 6/6", proc.stderr)
            self.assertIn("wrote 3 calls", proc.stderr)

    def test_custom_focal_and_amp_thresholds(self):
        with tempfile.TemporaryDirectory() as td:
            # focal-mb 0.01 turns the 0.02 Mb ERBB2 amp into a broad one
            proc, (_, rows) = self._run(td, extra=("--focal-mb", "0.01",
                                                   "--amp-log2", "1.2"))
            by_gene = {r["gene"]: r for r in rows}
            self.assertEqual(by_gene["ERBB2"]["call"], "amplification")
            # EGFR log2 1.0 is now below --amp-log2 1.2 -> dropped
            self.assertNotIn("EGFR", by_gene)

    def test_missing_cn_column_is_tolerated(self):
        with tempfile.TemporaryDirectory() as td:
            hdr = ["chromosome", "start", "end", "log2"]
            rows = [[r[0], r[1], r[2], r[3]] for r in CNS_ROWS]
            proc, (_, out) = self._run(td, cns_rows=rows, cns_hdr=hdr)
            by_gene = {r["gene"]: r for r in out}
            self.assertEqual(by_gene["ERBB2"]["call"], "focal_amplification")
            self.assertEqual(by_gene["ERBB2"]["segment_cn"], "")

    def test_ecdna_gene_list_unreadable_does_not_fail(self):
        with tempfile.TemporaryDirectory() as td:
            panel = write_tsv(os.path.join(td, "panel.tsv"), PANEL_HDR, PANEL)
            gtf = write_gtf(os.path.join(td, "g.gtf"))
            cns = write_tsv(os.path.join(td, "call.cns"), CNS_HDR, CNS_ROWS)
            bad = os.path.join(td, "bad.tsv")
            with open(bad, "w") as fh:
                fh.write("only one column\n")
            # empty file -> pandas raises EmptyDataError, script tolerates it
            empty = os.path.join(td, "empty.tsv")
            open(empty, "w").close()
            out = os.path.join(td, "out.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(SCRIPTS, "clinical_cnv.py"),
                 "--cns", cns, "--gtf", gtf, "--panel", panel,
                 "--ecdna-genes", empty, "--out", out],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("ecdna gene list unreadable", proc.stderr)
            _, rows = read_out(out)
            for r in rows:
                self.assertEqual(r["ecDNA_evidence"], "")


if __name__ == "__main__":
    unittest.main(verbosity=2)
