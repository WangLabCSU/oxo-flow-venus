#!/usr/bin/env python3
"""Offline tests for merge_counts (issue #33 N9).

Covers sample_name suffix stripping, strip_version, GTF gene_name parsing
(gene rows only, comment lines, quoted attrs, gzip input), featureCounts
two-header TSV parsing (leading '#' line, repeated Geneid header row,
Counts column selection, non-integer rows skipped, gzip input), and the CLI
outer join across samples with missing genes filled with 0, sorted gene ids,
optional GTF symbol column, and the stderr summary.

Run: python3 tests/test_merge_counts.py   (stdlib only)
"""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPTS = os.path.join(REPO, "scripts")
sys.path.insert(0, SCRIPTS)

import merge_counts as mc  # noqa: E402

GTF_TEXT = (
    "#!genome-build test\n"
    "chr1\tHAVANA\tgene\t100\t200\t.\t+\t.\t"
    'gene_id "ENSG000001.5"; gene_name "AAA";\n'
    "chr1\tHAVANA\tgene\t300\t400\t.\t-\t.\t"
    'gene_id "ENSG000002.2"; gene_name "BBB";\n'
    # no gene_name attr -> empty string
    "chr2\tHAVANA\tgene\t10\t20\t.\t+\t.\t"
    'gene_id "ENSG000003.9"; gene_type "lncRNA";\n'
    # exon row must be ignored
    "chr1\tHAVANA\texon\t100\t150\t.\t+\t.\t"
    'gene_id "ENSG000004.1"; gene_name "IGNORED";\n'
)


def featurecounts_text(rows, counts_header="Counts", repeated=True):
    lines = [
        "# Program:featureCounts v2.0.6\tCommand:\"featureCounts\"",
        "Geneid\tChr\tStart\tEnd\tStrand\tLength\t" + counts_header,
    ]
    if repeated:
        lines.append("Geneid\tChr\tStart\tEnd\tStrand\tLength\t" + counts_header)
    for r in rows:
        lines.append("\t".join(str(x) for x in r))
    return "\n".join(lines) + "\n"


def write(d, name, text, gz=False):
    p = os.path.join(d, name)
    if gz:
        with gzip.open(p, "wt") as fh:
            fh.write(text)
    else:
        with open(p, "w") as fh:
            fh.write(text)
    return p


class Helpers(unittest.TestCase):
    def test_sample_name_strips_featurecounts_suffix(self):
        self.assertEqual(mc.sample_name("/x/Pt01-TR.featurecounts.txt"),
                         "Pt01-TR")
        self.assertEqual(mc.sample_name("Pt01-TR.txt"), "Pt01-TR")
        self.assertEqual(mc.sample_name("Pt01-TR"), "Pt01-TR")
        self.assertEqual(mc.sample_name("/a/b/Pt01.matrix.txt"), "Pt01.matrix")

    def test_strip_version(self):
        self.assertEqual(mc.strip_version("ENSG00000223972.5"),
                         "ENSG00000223972")
        self.assertEqual(mc.strip_version("ENSG00000223972.5_PAR_Y"),
                         "ENSG00000223972_PAR_Y")
        self.assertEqual(mc.strip_version("ENSG00000223972"),
                         "ENSG00000223972")

    def test_read_gene_names_gtf_and_gz(self):
        with tempfile.TemporaryDirectory() as td:
            gtf = write(td, "g.gtf", GTF_TEXT)
            names = mc.read_gene_names(gtf)
            self.assertEqual(names, {
                "ENSG000001": "AAA",
                "ENSG000002": "BBB",
                "ENSG000003": "",
            })
            gz = write(td, "g.gtf.gz", GTF_TEXT, gz=True)
            self.assertEqual(mc.read_gene_names(gz), names)

    def test_read_counts_featurecounts_and_gz(self):
        text = featurecounts_text([
            ["ENSG000001.5", "chr1", 100, 200, "+", 100, 42],
            ["ENSG000002.2", "chr1", 300, 400, "-", 100, 7],
            ["ENSG000003.9", "chr2", 10, 20, "+", 10, "NA"],
            [],
        ])
        with tempfile.TemporaryDirectory() as td:
            p = write(td, "s.featurecounts.txt", text)
            counts = mc.read_counts(p)
            self.assertEqual(counts, {"ENSG000001.5": 42,
                                      "ENSG000002.2": 7})
            gz = write(td, "s.featurecounts.txt.gz", text, gz=True)
            self.assertEqual(mc.read_counts(gz), counts)

    def test_read_counts_custom_header_and_no_hash_line(self):
        # no leading '#' line, Counts is not the last column
        text = ("Geneid\tCounts\tChr\n"
                "G1\t5\tchr1\n"
                "G2\t9\tchr2\n")
        with tempfile.TemporaryDirectory() as td:
            p = write(td, "custom.txt", text)
            self.assertEqual(mc.read_counts(p), {"G1": 5, "G2": 9})

    def test_read_counts_falls_back_to_last_column(self):
        text = ("Geneid\tChr\tLen\tcount\n"
                "G1\tchr1\t10\t3\n")
        with tempfile.TemporaryDirectory() as td:
            p = write(td, "fallback.txt", text)
            self.assertEqual(mc.read_counts(p), {"G1": 3})


class MergeCountsCli(unittest.TestCase):
    def test_outer_join_with_symbols_and_zero_fill(self):
        with tempfile.TemporaryDirectory() as td:
            s1 = write(td, "Pt01-TR.featurecounts.txt", featurecounts_text([
                ["ENSG000001.5", "chr1", 100, 200, "+", 100, 42],
                ["ENSG000002.2", "chr1", 300, 400, "-", 100, 7],
            ]))
            s2 = write(td, "Pt02-TR.featurecounts.txt", featurecounts_text([
                ["ENSG000002.2", "chr1", 300, 400, "-", 100, 11],
                ["ENSG000003.9", "chr2", 10, 20, "+", 10, 0],
            ]))
            gtf = write(td, "g.gtf", GTF_TEXT)
            out = os.path.join(td, "matrix.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(SCRIPTS, "merge_counts.py"),
                 "--inputs", s1, s2, "--output", out, "--gtf", gtf],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as fh:
                lines = fh.read().splitlines()
            self.assertEqual(lines[0].split("\t"),
                             ["gene_id", "gene_name", "Pt01-TR", "Pt02-TR"])
            self.assertEqual([ln.split("\t") for ln in lines[1:]], [
                ["ENSG000001.5", "AAA", "42", "0"],
                ["ENSG000002.2", "BBB", "7", "11"],
                ["ENSG000003.9", "", "0", "0"],
            ])
            self.assertIn(
                "[merge_counts] 2 samples, 3 genes (2 with gene_name) -> " + out,
                proc.stderr)

    def test_without_gtf_symbols_are_empty(self):
        with tempfile.TemporaryDirectory() as td:
            s1 = write(td, "s1.txt", featurecounts_text([
                ["G1", "chr1", 1, 2, "+", 2, 5]]))
            out = os.path.join(td, "out.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(SCRIPTS, "merge_counts.py"),
                 "--inputs", s1, "--output", out],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as fh:
                lines = fh.read().splitlines()
            self.assertEqual(lines, ["gene_id\tgene_name\ts1",
                                     "G1\t\t5"])
            self.assertIn("(0 with gene_name)", proc.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
