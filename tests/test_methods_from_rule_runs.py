#!/usr/bin/env python3
"""Offline tests for methods_from_rule_runs (issue #33 N9).

Covers the pieces of real logic in the methods-section generator that a
silent regression would corrupt in a clinical deliverable:

  * load_manifest [[include]] resolution — absolute paths pass through,
    relative paths resolve against the workflow file's OWN directory, and
    a missing/unparsable include is warned-and-skipped rather than fatal;
  * load_manifest legacy fallback — no usable [[include]] list -> scan
    rules_dir/*.oxoflow (the fix #5 case);
  * attribute_rule_runs longest-first attribution so a per-instance
    ``<rule>_<instance>`` key is never mis-attributed to a prefix sibling;
  * tool_name / citation_for through a pixi ``bash -c`` wrapper (unwrap +
    TOOL_META), including the real ``-c 'set -euo pipefail\\n<cmd>'`` prelude
    (the engine separates the prelude from the command with a NEWLINE, not a
    semicolon — confirmed from a live checkpoint);
  * TOOL_META attribution never hijacked by a data/script filename: the
    3-char key ``msi`` must not match ``msi_cohort.tsv`` or
    ``msi_frameshift_join.py`` (20261211 audit — seven rules were
    mislabelled MSIsensor in the generated methods table);
  * shorten_cmd whitespace collapse and width truncation;
  * main() FATAL: an empty manifest returns 2 and writes no output file.

Run: python3 tests/test_methods_from_rule_runs.py   (stdlib only)
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import methods_from_rule_runs as mfr  # noqa: E402


def _write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


RULE_A = '[[rules]]\nname = "qc_fastp"\nshell = "fastp -i a -o b"\n'
RULE_B = '[[rules]]\nname = "align_bwa"\nshell = "bwa-mem2 mem ref r1 r2"\n'


class LoadManifest(unittest.TestCase):
    def test_relative_include_resolves_against_workflow_dir(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            _write(wd / "rules" / "align.oxoflow", RULE_B)
            wf = _write(
                wd / "venus.oxoflow",
                '[[include]]\npath = "rules/qc.oxoflow"\n'
                '[[include]]\npath = "rules/align.oxoflow"\n')
            # rules_dir deliberately elsewhere: relative includes must NOT
            # be reinterpreted as rules_dir/<basename> (the fix #5 bug).
            man = mfr.load_manifest(wd / "nonexistent-rules-dir", wf)
            self.assertEqual(list(man), ["qc", "align"])
            self.assertEqual(man["qc"][0]["name"], "qc_fastp")
            self.assertEqual(man["align"][0]["name"], "align_bwa")

    def test_absolute_include_passes_through(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            abs_rule = _write(wd / "shared" / "somatic.oxoflow", RULE_A)
            wf = _write(wd / "workflows" / "venus.oxoflow",
                        f'[[include]]\npath = "{abs_rule}"\n')
            man = mfr.load_manifest(wd / "no-rules", wf)
            self.assertEqual(list(man), ["somatic"])
            self.assertEqual(man["somatic"][0]["name"], "qc_fastp")

    def test_missing_include_warned_and_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            wf = _write(
                wd / "venus.oxoflow",
                '[[include]]\npath = "rules/qc.oxoflow"\n'
                '[[include]]\npath = "rules/gone.oxoflow"\n')
            err = _capture_stderr(lambda: mfr.load_manifest(wd / "rules", wf))
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual(list(man), ["qc"])
            self.assertIn("gone.oxoflow", err)

    def test_unparsable_include_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            _write(wd / "rules" / "broken.oxoflow", "[[rules]\nname =\n")
            wf = _write(
                wd / "venus.oxoflow",
                '[[include]]\npath = "rules/qc.oxoflow"\n'
                '[[include]]\npath = "rules/broken.oxoflow"\n')
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual(list(man), ["qc"])

    def test_legacy_fallback_scans_rules_dir(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "b_second.oxoflow", RULE_B)
            _write(wd / "rules" / "a_first.oxoflow", RULE_A)
            # Workflow with no [[include]] at all -> fallback scan, sorted.
            wf = _write(wd / "venus.oxoflow", 'project = "x"\n')
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual(list(man), ["a_first", "b_second"])

    def test_no_workflow_file_falls_back(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "a_first.oxoflow", RULE_A)
            man = mfr.load_manifest(wd / "rules", wd / "does-not-exist.oxoflow")
            self.assertEqual(list(man), ["a_first"])

    def test_multiple_rules_keep_file_order(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "both.oxoflow",
                   '[[rules]]\nname = "one"\n\n[[rules]]\nname = "two"\n')
            wf = _write(wd / "venus.oxoflow",
                        '[[include]]\npath = "rules/both.oxoflow"\n')
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual([r["name"] for r in man["both"]], ["one", "two"])


class Attribution(unittest.TestCase):
    def _manifest(self, names):
        man = {}
        man["m"] = [{"name": n} for n in names]
        return man

    def test_instance_key_attributed_not_prefix_sibling(self):
        man = self._manifest(["ascat_cohort", "ascat_cohort_tumoronly"])
        runs = {
            "ascat_cohort_tumoronly_GC01": {"exit_code": 0},
            "ascat_cohort_Pt01": {"exit_code": 0},
        }
        att = mfr.attribute_rule_runs(runs, man)
        self.assertEqual(set(att["ascat_cohort_tumoronly"]),
                         {"ascat_cohort_tumoronly_GC01"})
        self.assertEqual(set(att["ascat_cohort"]), {"ascat_cohort_Pt01"})

    def test_bare_singleton_key(self):
        man = self._manifest(["qc_fastp"])
        att = mfr.attribute_rule_runs({"qc_fastp": {"exit_code": 0}}, man)
        self.assertEqual(set(att["qc_fastp"]), {"qc_fastp"})

    def test_unmatched_key_dropped(self):
        man = self._manifest(["qc_fastp"])
        att = mfr.attribute_rule_runs({"orphan_thing": {"exit_code": 0}}, man)
        self.assertEqual(att, {})

    def test_non_dict_records_ignored(self):
        man = self._manifest(["qc_fastp"])
        att = mfr.attribute_rule_runs(
            {"qc_fastp": {"exit_code": 0}, "meta": "not-a-dict"}, man)
        self.assertEqual(set(att["qc_fastp"]), {"qc_fastp"})

    def test_multiple_instances_collected(self):
        man = self._manifest(["ampliconsuite"])
        runs = {"ampliconsuite_GC01": {"exit_code": 0},
                "ampliconsuite_GC02": {"exit_code": 1},
                "ampliconsuite_GC03": {"exit_code": 0}}
        att = mfr.attribute_rule_runs(runs, man)
        self.assertEqual(set(att["ampliconsuite"]),
                         {"ampliconsuite_GC01", "ampliconsuite_GC02",
                          "ampliconsuite_GC03"})


class ToolIdentity(unittest.TestCase):
    # Real engine shape: prelude separated from the command by a NEWLINE.
    PIXI = ("pixi run --manifest-path /e/pixi.toml bash -c "
            "'set -euo pipefail\nbwa-mem2 mem -t 8 ref r1 r2'")

    def test_unwrap_strips_prelude(self):
        inner = mfr.unwrap_bash_c(self.PIXI)
        self.assertIsNotNone(inner)
        self.assertFalse(inner.lstrip().startswith("set"))
        self.assertTrue(inner.lstrip().startswith("bwa-mem2"))

    def test_unwrap_strips_semicolon_prelude_too(self):
        # Tolerate the semicolon form as well (defensive).
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail; samtools sort a.bam'")
        inner = mfr.unwrap_bash_c(cmd)
        self.assertTrue(inner.lstrip().startswith("samtools"))

    def test_unwrap_no_wrapper_returns_none(self):
        self.assertIsNone(mfr.unwrap_bash_c("samtools sort a.bam"))

    def test_tool_name_through_pixi_wrapper(self):
        self.assertEqual(mfr.tool_name(self.PIXI), "BWA-MEM2")

    def test_citation_through_pixi_wrapper(self):
        self.assertIn("Vasimuddin", mfr.citation_for(self.PIXI))

    def test_tool_name_msisensor_still_matches(self):
        # The tool itself must still resolve through the ``msi`` key.
        self.assertEqual(mfr.tool_name("msisensor-pro scan a b"), "MSIsensor")
        self.assertIn("Niu", mfr.citation_for("msisensor-pro scan a b"))

    def test_tool_name_direct_binary(self):
        self.assertEqual(mfr.tool_name("fastp -i a -o b"), "fastp")

    def test_tool_name_python_script_identity(self):
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "python3 /repo/scripts/msi_frameshift_join.py --out x'")
        self.assertEqual(mfr.tool_name(cmd), "msi_frameshift_join.py")

    def test_data_filename_does_not_hijack_tool(self):
        # 20261211 audit: an msi_*.tsv data arg must not attribute the rule
        # to MSIsensor — the analytical identity is the script.
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "python3 /repo/scripts/collect_msi.py "
               "--out report/msi_cohort.tsv'")
        self.assertEqual(mfr.tool_name(cmd), "collect_msi.py")
        self.assertEqual(mfr.citation_for(cmd), "")

    def test_python_interpreter_base_not_hijacked(self):
        # Bare interpreter + python script: base is python3, script wins.
        cmd = "python3 scripts/msi_frameshift_join.py --out y"
        self.assertEqual(mfr.tool_name(cmd), "msi_frameshift_join.py")

    def test_tool_name_unmapped_falls_back_to_base(self):
        self.assertEqual(mfr.tool_name("mysterytool --flag"), "mysterytool")

    def test_citation_empty_when_unmapped(self):
        self.assertEqual(mfr.citation_for("mysterytool --flag"), "")

    def test_key_hit_semantics(self):
        # exact, non-underscore continuation -> hit; underscore -> miss.
        self.assertTrue(mfr._key_hit("msi", "msi"))
        self.assertTrue(mfr._key_hit("msisensor-pro", "msi"))
        self.assertFalse(mfr._key_hit("msi_cohort.tsv", "msi"))
        self.assertFalse(mfr._key_hit("msi_frameshift_join.py", "msi"))
        self.assertFalse(mfr._key_hit("", "msi"))
        # dot-joined key still matches by identity; a dot continuation is
        # allowed (sibling build artifacts are not seen in real commands).
        self.assertTrue(mfr._key_hit("cnvkit.py", "cnvkit.py"))
        self.assertTrue(mfr._key_hit("cnvkit.py.something", "cnvkit.py"))

    def test_housekeeping_only_rule_has_no_tool(self):
        # A rule whose whole command stages files or emits a constant table has
        # no analytical tool: the first token is mkdir only by execution order.
        # Naming it would print a shell builtin in a clinical methods table.
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "mkdir -p '\''report'\''\n"
               "mkdir -p report logs && printf '\''a\tb\n'\'' > report/x.tsv'")
        self.assertEqual(mfr.tool_name(cmd), "")

    def test_no_tool_meta_key_hijacks_snake_case_artifact(self):
        # General guard (20261211 audit coverage gap): no TOOL_META key may
        # match this pipeline's own snake_case scripts/tables. The real
        # collision was the 3-char key ``msi``; this catches any future key
        # that is a prefix of a ``<key>_*.py`` / ``<key>_*.tsv`` artifact.
        for key in mfr.TOOL_META:
            self.assertFalse(
                mfr._key_hit(f"{key}_cohort.py", key), f"{key} hijacked a script")
            self.assertFalse(
                mfr._key_hit(f"{key}_cohort.tsv", key), f"{key} hijacked a table")

    def test_no_tool_meta_key_shadows_another(self):
        # General guard (20261211 audit): _key_hit accepts a non-underscore
        # continuation, so a short key shadows any longer key it prefixes.
        # No TOOL_META key may prefix another, or dict order decides the
        # attribution silently.
        keys = list(mfr.TOOL_META)
        for a in keys:
            for b in keys:
                if a != b:
                    self.assertFalse(mfr._key_hit(b, a), (a, b))

    def test_mosdepth_resolves_not_to_mkdir(self):
        # wgs_mosdepth's command opens with `mkdir -p ... && cd ... && mosdepth`.
        # mosdepth must win over the housekeeping prefix (20261211 audit).
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "mkdir -p '\''qc/alignqc'\''\n"
               "mkdir -p qc/alignqc logs && cd qc/alignqc && "
               "mosdepth --by 1000000 --no-per-base s.bam'")
        self.assertEqual(mfr.tool_name(cmd), "mosdepth")
        self.assertIn("Pedersen", mfr.citation_for(cmd))


class ShortenCmd(unittest.TestCase):
    def test_whitespace_collapsed(self):
        self.assertEqual(mfr.shorten_cmd("a   b\n\tc"), "a b c")

    def test_short_command_unchanged(self):
        self.assertEqual(mfr.shorten_cmd("samtools sort a", width=240),
                         "samtools sort a")

    def test_width_truncation(self):
        out = mfr.shorten_cmd("x" * 100, width=20)
        self.assertEqual(len(out), 20)
        self.assertTrue(out.endswith("..."))


class MainFatal(unittest.TestCase):
    def test_empty_manifest_returns_2_and_writes_nothing(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            # workflow present but points at a nonexistent include ->
            # manifest resolves to 0 rules.
            wf = _write(wd / "venus.oxoflow",
                        '[[include]]\npath = "rules/missing.oxoflow"\n')
            cp = _write(wd / "checkpoint.json",
                        json.dumps({"rule_runs": {}}))
            out = wd / "methods.md"
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "methods_from_rule_runs.py"),
                 "--checkpoint", str(cp),
                 "--rules-dir", str(wd / "rules"),
                 "--workflow", str(wf),
                 "--output", str(out)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 2)
            self.assertIn("FATAL", proc.stderr)
            self.assertFalse(out.exists())

    def test_success_writes_methods(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            wf = _write(wd / "venus.oxoflow",
                        '[[include]]\npath = "rules/qc.oxoflow"\n')
            cp = _write(wd / "checkpoint.json", json.dumps({
                "rule_runs": {"qc_fastp": {"exit_code": 0,
                                           "command": "fastp -i a -o b"}}}))
            out = wd / "methods.md"
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "methods_from_rule_runs.py"),
                 "--checkpoint", str(cp),
                 "--rules-dir", str(wd / "rules"),
                 "--workflow", str(wf),
                 "--output", str(out)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = out.read_text()
            self.assertIn("qc_fastp", text)
            self.assertIn("Methods (generated from actual pipeline execution)",
                          text)


def _capture_stderr(fn):
    import io
    import contextlib
    buf = io.StringIO()
    with contextlib.redirect_stderr(buf):
        fn()
    return buf.getvalue()


if __name__ == "__main__":
    unittest.main(verbosity=2)
