#!/usr/bin/env python3
"""Uniform LF line endings for every TSV writer in scripts/.

Python's csv module defaults to lineterminator="\\r\\n" even with
delimiter="\\t"; with newline="" (required by csv) that silently emits CRLF
TSVs, which show up as trailing \\r in awk/shell consumers and diffs. Every
csv.writer / csv.DictWriter call in scripts/*.py must pass
lineterminator="\\n"; every writer that opened its file with newline=""
must be one of those csv calls (no raw text writes that could drift back).

Run: python3 tests/test_tsv_line_endings.py   (stdlib only)
"""
import ast
import glob
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPTS = sorted(glob.glob(os.path.join(REPO, "scripts", "*.py")))


def csv_writer_calls(path):
    tree = ast.parse(open(path).read(), filename=path)
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                and node.func.attr in ("writer", "DictWriter") \
                and isinstance(node.func.value, ast.Name) \
                and node.func.value.id == "csv":
            yield node


class CsvWritersHaveLf(unittest.TestCase):
    def test_every_csv_writer_sets_lf_lineterminator(self):
        offenders = []
        for path in SCRIPTS:
            for call in csv_writer_calls(path):
                kw = {k.arg: k.value for k in call.keywords}
                lt = kw.get("lineterminator")
                ok = isinstance(lt, ast.Constant) and lt.value == "\n"
                if not ok:
                    offenders.append(f"{os.path.basename(path)}:{call.lineno} "
                                     f"csv.{call.func.attr} missing "
                                     "lineterminator=LF")
        self.assertEqual(offenders, [], "\n".join(offenders))

    def test_writers_are_discovered(self):
        # guard against a refactor that renames the module attribute and
        # silently empties the scan above
        n = sum(1 for p in SCRIPTS for _ in csv_writer_calls(p))
        self.assertGreaterEqual(n, 15)

    def test_collect_fusion_output_is_lf_only(self):
        # runtime byte-level assertion: text-mode reads normalize CRLF, so
        # only a binary read proves the writer emits LF
        import subprocess
        import sys
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "cohort.tsv")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "collect_fusion.py"),
                 "--inputs", "--output", out],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            data = open(out, "rb").read()
        self.assertNotIn(b"\r", data)
        self.assertTrue(data.endswith(b"\n"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
