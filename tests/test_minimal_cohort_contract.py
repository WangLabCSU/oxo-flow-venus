#!/usr/bin/env python3
"""Regression contract tests for minimal-cohort and rerun edge cases.

Two failures surfaced during a tiny synthetic live test (one DNA pair, no
bulkRNA/scRNA, gates disabled):

1. MultiQC (rules/qc.oxoflow) validates every scan root with Click and exits
   rc=2 if a directory is missing. Assay-subset cohorts never create the
   unused roots (e.g. scrna/fastqc, rna/star, rna/counts), so multiqc must
   create all whitelisted roots before invoking the tool.

2. vep_annotate (rules/annotation.oxoflow) failed on a header-only PASS VCF
   (vep-rs needs --format vcf when the VCF has no records) and on --rerun
   when the undeclared plain deliver/{pair_id}.somatic.pass.vep.vcf remained
   (vep-rs needs --force_overwrite).

Both checks parse the rule shells statically and fail if either fix is
reverted. Run: python3 tests/test_minimal_cohort_contract.py  (stdlib only)
"""
import os
import re
import shlex
import tomllib
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def load_rule(fragment, name):
    path = os.path.join(REPO, "rules", fragment)
    with open(path, "rb") as fh:
        doc = tomllib.load(fh)
    for rule in doc.get("rules", []):
        if rule.get("name") == name:
            return rule
    raise AssertionError(f"rule {name!r} not found in {fragment}")


def shell_commands(shell):
    """Return logical shell commands: comments dropped, continuations joined,
    and `&&` / `;` separators split into individual command strings."""
    logical = []
    buf = ""
    for raw in shell.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.endswith("\\"):
            buf += line[:-1].rstrip() + " "
        else:
            buf += line
            logical.append(buf)
            buf = ""
    if buf.strip():
        logical.append(buf)
    commands = []
    for line in logical:
        for part in re.split(r"\s*(?:&&|;)\s*", line):
            part = part.strip()
            if part:
                commands.append(part)
    return commands


def find_command(commands, startswith):
    for cmd in commands:
        if cmd.startswith(startswith):
            return cmd
    raise AssertionError(f"no command starting with {startswith!r} in {commands}")


class MultiqcScanRoots(unittest.TestCase):
    SCAN_ROOTS = {
        "qc/trim", "qc/fastqc", "scrna/fastqc", "qc/alignqc", "align",
        "rna/star", "rna/counts",
    }

    def test_multiqc_creates_every_scan_root(self):
        rule = load_rule("qc.oxoflow", "multiqc")
        commands = shell_commands(rule["shell"])
        mkdir_cmd = find_command(commands, "mkdir -p ")
        multiqc_cmd = find_command(commands, "multiqc ")

        mkdir_tokens = shlex.split(mkdir_cmd)
        self.assertEqual(mkdir_tokens[:2], ["mkdir", "-p"])
        mkdir_dirs = set(mkdir_tokens[2:])

        # MultiQC's positional arguments are its scan roots, before the
        # first --option (--filename).
        tokens = shlex.split(multiqc_cmd)
        scan_roots = []
        for tok in tokens[1:]:
            if tok.startswith("--"):
                break
            scan_roots.append(tok)
        self.assertEqual(set(scan_roots), self.SCAN_ROOTS)

        missing = self.SCAN_ROOTS - mkdir_dirs
        self.assertFalse(
            missing,
            f"multiqc scans {sorted(missing)} but the preceding mkdir -p "
            f"does not create them: {mkdir_cmd}",
        )
        self.assertLess(commands.index(mkdir_cmd), commands.index(multiqc_cmd))


class VepAnnotateEdgeCases(unittest.TestCase):
    def test_vep_annotate_supports_empty_vcf_and_rerun_overwrite(self):
        rule = load_rule("annotation.oxoflow", "vep_annotate")
        commands = shell_commands(rule["shell"])
        vep_cmd = find_command(commands, "{config.vep_bin} ")
        tokens = shlex.split(vep_cmd)

        self.assertIn("--force_overwrite", tokens)
        self.assertIn("--format", tokens)
        idx = tokens.index("--format")
        self.assertLess(idx + 1, len(tokens))
        self.assertEqual(tokens[idx + 1], "vcf")


if __name__ == "__main__":
    unittest.main(verbosity=2)
