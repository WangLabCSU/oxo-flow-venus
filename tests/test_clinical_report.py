#!/usr/bin/env python3
"""Offline tests for clinical_report (clinical deliverable renderer).

Incidental coverage added alongside the methods_from_rule_runs suite (issue
#33 N9). clinical_report.py is stdlib-only, so it runs without pandas/numpy.

The pieces covered are the ones a silent regression would corrupt in the
cohort's clinical report:

  * read_tsv — missing path / absent file -> [] (never raises);
  * _median — even/odd/empty;
  * tmb_markdown — patient-level summary column subset, raw-table passthrough,
    max_rows truncation note;
  * interpretation_markdown — dual-convention TMB outliers, >=13 FDA label vs
    10-<13 legacy, indel fraction MSI hint, "no outliers" branch;
  * md_to_html — table rendering, separator row skipped, cell escaping
    (audit m8: raw < / & must not corrupt HTML);
  * msi_notes — saturation ceiling wording, MSI-H sample listing;
  * main() end-to-end — writes MD + HTML, embeds the methods fragment, and
    degrades gracefully when every optional section is absent.

Run: python3 tests/test_clinical_report.py   (stdlib only)
"""
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import clinical_report as cr  # noqa: E402


def _tsv(path, header, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(header)]
    for r in rows:
        lines.append("\t".join(str(x) for x in r))
    path.write_text("\n".join(lines) + "\n")
    return path


class ReadTsv(unittest.TestCase):
    def test_none_path_is_empty(self):
        self.assertEqual(cr.read_tsv(None), [])

    def test_missing_file_is_empty(self):
        self.assertEqual(cr.read_tsv("/no/such/file.tsv"), [])

    def test_reads_dict_rows(self):
        with tempfile.TemporaryDirectory() as td:
            p = _tsv(Path(td) / "x.tsv", ["a", "b"], [[1, 2], [3, 4]])
            rows = cr.read_tsv(str(p))
            self.assertEqual(rows, [{"a": "1", "b": "2"}, {"a": "3", "b": "4"}])


class Median(unittest.TestCase):
    def test_empty_is_zero(self):
        self.assertEqual(cr._median([]), 0.0)

    def test_odd(self):
        self.assertEqual(cr._median([3.0, 1.0, 2.0]), 2.0)

    def test_even_averages_middle_two(self):
        self.assertEqual(cr._median([1.0, 2.0, 3.0, 4.0]), 2.5)


class TmbMarkdown(unittest.TestCase):
    HDR = ["sample", "tmb_sample_id", "tmb_total_pass_variants",
           "tmb_coding_non_silent", "tmb_tmb_mut_per_mb",
           "tmb_all_somatic_mut_per_mb"]

    def test_patient_summary_column_subset(self):
        with tempfile.TemporaryDirectory() as td:
            p = _tsv(Path(td) / "t.tsv", self.HDR,
                     [["P1", "T1", 100, 50, 3.0, 5.0]])
            out = cr.tmb_markdown(str(p), title="TMB summary")
            self.assertIn("**TMB summary**", out)
            self.assertIn("TMB coding (mut/Mb)", out)
            self.assertIn("P1", out)

    def test_raw_table_passthrough(self):
        with tempfile.TemporaryDirectory() as td:
            p = _tsv(Path(td) / "t.tsv", ["sample", "tmb"], [["P1", 1.2]])
            out = cr.tmb_markdown(str(p))
            self.assertIn("| sample | tmb |", out)

    def test_no_data(self):
        self.assertIn("no data", cr.tmb_markdown(None))

    def test_truncation_note(self):
        with tempfile.TemporaryDirectory() as td:
            rows = [[f"P{i}", f"T{i}", 1, 1, 1.0, 1.0] for i in range(25)]
            p = _tsv(Path(td) / "t.tsv", self.HDR, rows)
            out = cr.tmb_markdown(str(p), max_rows=20)
            self.assertIn("5 more rows", out)


class Interpretation(unittest.TestCase):
    HDR = ["sample", "tmb_tmb_mut_per_mb", "tmb_all_somatic_mut_per_mb",
           "tmb_indels", "tmb_total_pass_variants"]

    def _run(self, rows):
        with tempfile.TemporaryDirectory() as td:
            p = _tsv(Path(td) / "t.tsv", self.HDR, rows)
            return cr.interpretation_markdown(str(p))

    def test_fda_label_at_13(self):
        out = self._run([["A", 2.0, 2.0, 0, 100], ["B", 14.0, 2.0, 0, 100]])
        self.assertIn("FDA label", out)

    def test_legacy_between_10_and_13(self):
        out = self._run([["A", 2.0, 2.0, 0, 100], ["B", 11.0, 2.0, 0, 100]])
        self.assertIn("legacy high-TMB", out)
        self.assertIn("not FDA label", out)

    def test_five_x_median_outlier(self):
        out = self._run([["A", 1.0, 1.0, 0, 100], ["B", 1.0, 1.0, 0, 100],
                         ["C", 20.0, 1.0, 0, 100]])
        self.assertIn("cohort median", out)

    def test_indel_fraction_msi_hint(self):
        out = self._run([["A", 1.0, 1.0, 40, 100]])
        self.assertIn("indel fraction", out)
        self.assertIn("MSI", out)

    def test_no_outliers(self):
        out = self._run([["A", 1.0, 1.0, 5, 100]])
        self.assertIn("No sample exceeds", out)

    def test_no_data(self):
        self.assertIn("no data", cr.interpretation_markdown(None))


class MdToHtml(unittest.TestCase):
    def test_table_and_separator(self):
        md = "| a | b |\n|---|---|\n| 1 | 2 |\n"
        out = cr.md_to_html(md)
        self.assertIn("<table>", out)
        self.assertIn("<th>a</th>", out)
        self.assertIn("<td>1</td>", out)
        self.assertIn("</table>", out)

    def test_cell_escaped(self):
        md = "| gene | note |\n|---|---|\n| TP53 | a<b & c |\n"
        out = cr.md_to_html(md)
        self.assertIn("a&lt;b &amp; c", out)

    def test_headings_and_list(self):
        out = cr.md_to_html("# H1\n## H2\n### H3\n- item\n")
        self.assertIn("<h1>H1</h1>", out)
        self.assertIn("<h2>H2</h2>", out)
        self.assertIn("<h3>H3</h3>", out)
        self.assertIn("<li>item</li>", out)

    def test_inline_code_and_bold(self):
        out = cr.md_to_html("text `code` and **bold** here\n")
        self.assertIn("<code>code</code>", out)
        self.assertIn("<b>bold</b>", out)


class MsiNotes(unittest.TestCase):
    def test_saturation_wording(self):
        rows = [{"sample": "P1", "uint16_saturated": "true",
                 "msi_status_wgs": "MSI-H"}]
        out = cr.msi_notes(rows)
        self.assertIn("saturation ceiling", out)
        self.assertIn("P1", out)

    def test_no_saturation(self):
        rows = [{"sample": "P1", "uint16_saturated": "false",
                 "msi_status_wgs": "MSS"}]
        out = cr.msi_notes(rows)
        self.assertIn("No sample in this cohort reached", out)
        self.assertIn("No sample exceeds either threshold", out)


class MainEndToEnd(unittest.TestCase):
    def _run(self, args):
        proc = subprocess.run(
            [sys.executable, os.path.join(REPO, "scripts", "clinical_report.py")]
            + args, capture_output=True, text=True)
        return proc

    def test_minimal_sections_write_md_and_html(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            tmb = _tsv(wd / "tmb.tsv",
                       ["sample", "tmb_tmb_mut_per_mb",
                        "tmb_all_somatic_mut_per_mb", "tmb_indels",
                        "tmb_total_pass_variants"],
                       [["P1", 1.0, 1.0, 5, 100]])
            methods = wd / "methods.md"
            methods.write_text("## Methods (generated)\n\nbody\n")
            out_md = wd / "report.md"
            out_html = wd / "report.html"
            proc = self._run([
                "--tmb", str(tmb), "--methods", str(methods),
                "--output-md", str(out_md), "--output-html", str(out_html)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            md = out_md.read_text()
            self.assertIn("# Venus cohort report", md)
            self.assertIn("Methods (generated)", md)
            self.assertTrue(out_html.exists())
            self.assertIn("<table>", out_html.read_text())

    def test_all_optional_absent(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            out_md = wd / "report.md"
            proc = self._run(["--output-md", str(out_md)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            md = out_md.read_text()
            # Missing methods fragment degrades to an explicit placeholder.
            self.assertIn("methods fragment missing", md)


if __name__ == "__main__":
    unittest.main(verbosity=2)
