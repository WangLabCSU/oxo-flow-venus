#!/usr/bin/env python3
"""Static contract tests for the heavy-module gates and their companions.

The four opt-out gates (run_ecdna / run_neoantigen / run_ascat /
run_verifybamid2) default to "true" (unchanged production plan). When a gate
is false, every gated producer must be replaced by a companion writing the
same output paths so the report chain stays resolvable; companions must have
empty inputs, a complementary when-gate, and identical output/protected_output
lists. Also checks the header-only script entry points used by companions.

Run: python3 tests/test_gated_contract.py   (stdlib only)
"""
import os
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def load_docs():
    docs = [tomllib.load(open(os.path.join(REPO, "venus.oxoflow"), "rb"))]
    rules_dir = os.path.join(REPO, "rules")
    for name in sorted(os.listdir(rules_dir)):
        if name.endswith(".oxoflow"):
            docs.append(tomllib.load(open(os.path.join(rules_dir, name), "rb")))
    rules = {}
    for doc in docs:
        for rule in doc.get("rules", []):
            name = rule.get("name")
            if name:
                if name in rules:
                    raise AssertionError(f"duplicate rule name {name}")
                rules[name] = rule
    return docs[0], rules


MAIN, RULES = load_docs()

GATES = ["run_ecdna", "run_neoantigen", "run_ascat", "run_verifybamid2"]

# gate -> rules whose when must require config.<gate> == 'true'
GATED_RULES = {
    "run_ecdna": ["ampliconsuite"],
    "run_ascat": ["ascat_paired", "ascat_cohort", "hla_loh", "hla_loh_cohort"],
    "run_verifybamid2": ["wgs_verifybamid2"],
    "run_neoantigen": [
        "vep_reannotate_plugins",
        "hla_type_dna",
        "gene_symbol_map",
        "pvacseq_run",
        "pvacseq_run_paired",
        "neoantigen_report",
        "neoantigen_report_paired",
        "pvacfuse_run_paired",
        "pvacfuse_run_tumoronly",
        "scrna_corroboration",
        "neoantigen_report_scrna",
        "hla_dna_rna_qc",
        "hla_loh",
        "hla_loh_cohort",
        "neoantigen_cohort",
    ],
}

# active rule -> header-only companion sharing its declared outputs
COMPANIONS = {
    "ampliconsuite": "ampliconsuite_notrun",
    "ascat_cohort": "ascat_cohort_notrun",
    "scrna_integrate": "scrna_integrate_none",
    "scrna_metrics_cohort": "scrna_metrics_cohort_none",
    "neoantigen_cohort": "neoantigen_cohort_none",
    "wgs_verifybamid2": "wgs_verifybamid2_notrun",
}


class GatedContract(unittest.TestCase):
    def test_gate_config_defaults_true(self):
        config = MAIN["config"]
        for gate in GATES:
            self.assertEqual(config[gate], "true", gate)

    def test_gated_rules_reference_their_gate(self):
        for gate, names in GATED_RULES.items():
            needle = f"config.{gate} == 'true'"
            for name in names:
                self.assertIn(name, RULES)
                self.assertIn(needle, RULES[name].get("when", ""),
                              f"{name} missing {needle}")

    def test_companions_share_outputs_with_complementary_gate(self):
        for active, comp in COMPANIONS.items():
            self.assertIn(active, RULES)
            self.assertIn(comp, RULES, f"missing companion {comp}")
            a, c = RULES[active], RULES[comp]
            self.assertEqual(sorted(a["output"]), sorted(c["output"]),
                             f"{comp} output mismatch")
            self.assertEqual(
                sorted(a.get("protected_output", [])),
                sorted(c.get("protected_output", [])),
                f"{comp} protected_output mismatch")
            self.assertEqual(c.get("input", []), [],
                             f"{comp} companion must declare empty input")
            when = c.get("when", "")
            self.assertTrue("<=" in when or "!=" in when or "== 'false'" in when
                            or "== 0" in when,
                            f"{comp} when is not a complement: {when}")

    def test_shared_output_groups_are_exactly_the_expected_pairs(self):
        by_output = {}
        for name, rule in RULES.items():
            for out in rule.get("output", []):
                by_output.setdefault(out, []).append(name)
        for active, comp in COMPANIONS.items():
            if active == "ascat_cohort":
                continue  # three-way split checked below
            for out in RULES[active]["output"]:
                self.assertEqual(sorted(by_output[out]),
                                 sorted([active, comp]), out)
        # ascat has a three-way split: paired / tumor-only / not-run.
        self.assertEqual(
            sorted(by_output["ascat/cohort_ascat.tsv"]),
            ["ascat_cohort", "ascat_cohort_notrun",
             "ascat_cohort_tumoronly"])

    def test_companion_shells_write_declared_headers(self):
        ecd = RULES["ampliconsuite_notrun"]["shell"]
        for header in ("#sample\tecDNA_count\tecdna_genes",
                       "sample_name\tamplicon_number\tfeature\tgene",
                       "Feature ID\tClassification\tSample Name"):
            self.assertIn(header, ecd)
        ver = RULES["wgs_verifybamid2_notrun"]["shell"]
        self.assertIn("{sample}.selfSM", ver)
        self.assertIn("{sample}.Ancestry", ver)
        self.assertIn("not run", ver)

    def test_no_scRNA_companion_gates(self):
        self.assertIn("len(config.samples_scRNA) == 0",
                      RULES["scrna_integrate_none"]["when"])
        self.assertIn("len(config.samples_scRNA) > 0",
                      RULES["scrna_integrate"]["when"])
        self.assertIn("len(config.samples_scRNA) == 0",
                      RULES["scrna_metrics_cohort_none"]["when"])
        self.assertIn("len(config.samples_scRNA) > 0",
                      RULES["scrna_metrics_cohort"]["when"])

    def test_scripts_write_header_only_tables(self):
        with tempfile.TemporaryDirectory() as td:
            out = os.path.join(td, "neo.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts",
                                              "collect_neoantigen.py"),
                 "--output", out],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            lines = Path(out).read_text().splitlines()
            self.assertEqual(len(lines), 1)
            self.assertTrue(lines[0].startswith("sample\thla_alleles_typed"))

            out2 = os.path.join(td, "scrna_metrics.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts",
                                              "scrna_metrics.py"),
                 "--none", "--output", out2],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            lines = Path(out2).read_text().splitlines()
            self.assertEqual(len(lines), 1)
            self.assertTrue(lines[0].startswith("sample\tdoublet_pct"))

            out3 = os.path.join(td, "scrna_clusters.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts",
                                              "scrna_integrate.py"),
                 "--none", "--output", out3],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                Path(out3).read_text().strip(),
                "sample\tn_cells\tn_clusters\tclusters\ttop_markers")


if __name__ == "__main__":
    unittest.main(verbosity=2)
