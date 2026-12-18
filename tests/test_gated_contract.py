#!/usr/bin/env python3
"""Static contract tests for the heavy-module gates and their companions.

The four opt-out gates (run_ecdna / run_neoantigen / run_ascat /
run_verifybamid2) default to "true" (unchanged production plan). When a gate
is false, every gated producer must be replaced by a companion writing the
same output paths so the report chain stays resolvable; companions must have
empty inputs, a complementary when-gate, and identical output/protected_output
lists. Complementarity is checked by evaluating the when expressions over the
full boolean/length truth table of each shared-output group, so a duplicate or
missing producer can never pass. Also checks the header-only script entry
points and the ecDNA not-run report text.

Run: python3 tests/test_gated_contract.py   (stdlib only)
"""
import itertools
import os
import re
import subprocess
import sys
import tempfile
import tomllib
import types
import unittest
from pathlib import Path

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

GATED_RULES = {
    "run_ecdna": ["ampliconsuite"],
    "run_ascat": ["ascat_paired", "ascat_cohort", "hla_loh",
                  "hla_loh_cohort"],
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
        "neoantigen_report_scrna_paired",
        "hla_dna_rna_qc",
        "hla_loh",
        "hla_loh_cohort",
        "neoantigen_cohort",
    ],
}

COMPANIONS = {
    "ampliconsuite": "ampliconsuite_notrun",
    "ascat_cohort": "ascat_cohort_notrun",
    "scrna_integrate": "scrna_integrate_none",
    "scrna_metrics_cohort": "scrna_metrics_cohort_none",
    "neoantigen_cohort": "neoantigen_cohort_none",
    "wgs_verifybamid2": "wgs_verifybamid2_notrun",
    "msi_cohort": "msi_cohort_tumoronly",
    "clinical_cohort": "clinical_cohort_none",
    "ecdna_cohort": "ecdna_cohort_none",
    "cohort_tables": "cohort_tables_none",
    "rna_qc_summary": "rna_qc_summary_none",
    "rna_fusion_cohort": "rna_fusion_cohort_none",
    "wgs_alignqc_summary": "wgs_alignqc_summary_nodna",
}

# Groups whose 4-way partition holds ONLY when the module gate itself is on
# (they are downstream of pvacseq_run / pvacseq_run_paired, which exist only
# when run_neoantigen == 'true'; with the gate off there is deliberately no
# producer for these per-pair tables).
ONLY_WHEN = {
    "neoantigen/{pair_id}.candidates.tsv": "run_neoantigen",
    "neoantigen/{pair_id}.summary.tsv": "run_neoantigen",
    "neoantigen/{pair_id}.report.md": "run_neoantigen",
}

# Every shared-output group affected by the gates/companions. For each
# assignment of the referenced config flags/list lengths/wildcard values,
# exactly one rule must be active (or zero for non-WGS samples in the WGS
# VerifyBamID2 pair; or zero when ONLY_WHEN[out] gate is off).
SHARED_GROUPS = {
    "ecdna/{pair_id}/{pair_id}_ecDNA_counts.tsv":
        ["ampliconsuite", "ampliconsuite_notrun"],
    "ecdna/{pair_id}/{pair_id}_gene_list.tsv":
        ["ampliconsuite", "ampliconsuite_notrun"],
    "ecdna/{pair_id}/{pair_id}_feature_basic_properties.tsv":
        ["ampliconsuite", "ampliconsuite_notrun"],
    "ecdna/{pair_id}/{pair_id}_amplicon_classification_profiles.tsv":
        ["ampliconsuite", "ampliconsuite_notrun"],
    "ecdna/{pair_id}/{pair_id}_result_table.tsv":
        ["ampliconsuite", "ampliconsuite_notrun"],
    "ecdna/{pair_id}/.suite_finished":
        ["ampliconsuite", "ampliconsuite_notrun"],
    "ascat/cohort_ascat.tsv":
        ["ascat_cohort", "ascat_cohort_notrun", "ascat_cohort_tumoronly"],
    "report/neoantigen_cohort.tsv":
        ["neoantigen_cohort", "neoantigen_cohort_none"],
    "report/hla_loh_cohort.tsv":
        ["hla_loh_cohort", "hla_loh_cohort_none"],
    "report/scrna_metrics.tsv":
        ["scrna_metrics_cohort", "scrna_metrics_cohort_none"],
    "scrna/cohort_clusters.tsv":
        ["scrna_integrate", "scrna_integrate_none"],
    "qc/alignqc/{sample}.selfSM":
        ["wgs_verifybamid2", "wgs_verifybamid2_notrun"],
    "qc/alignqc/{sample}.Ancestry":
        ["wgs_verifybamid2", "wgs_verifybamid2_notrun"],
    "report/msi_cohort.tsv":
        ["msi_cohort", "msi_cohort_tumoronly"],
    "neoantigen/{pair_id}.candidates.tsv":
        ["neoantigen_report", "neoantigen_report_paired",
         "neoantigen_report_scrna", "neoantigen_report_scrna_paired"],
    "neoantigen/{pair_id}.summary.tsv":
        ["neoantigen_report", "neoantigen_report_paired",
         "neoantigen_report_scrna", "neoantigen_report_scrna_paired"],
    "neoantigen/{pair_id}.report.md":
        ["neoantigen_report", "neoantigen_report_paired",
         "neoantigen_report_scrna", "neoantigen_report_scrna_paired"],
    "report/clinical_cohort.tsv":
        ["clinical_cohort", "clinical_cohort_none"],
    "report/clinical_therapies_cohort.tsv":
        ["clinical_cohort", "clinical_cohort_none"],
    "report/cohort_ecdna.tsv":
        ["ecdna_cohort", "ecdna_cohort_none"],
    "report/ecdna_genes.tsv":
        ["ecdna_cohort", "ecdna_cohort_none"],
    "report/cohort_summary.tsv":
        ["cohort_tables", "cohort_tables_none"],
    "rna/qc/rna_qc_summary.tsv":
        ["rna_qc_summary", "rna_qc_summary_none"],
    "report/fusion_screen_cohort.tsv":
        ["rna_fusion_cohort", "rna_fusion_cohort_none"],
    "qc/alignqc/wgs_alignqc_summary.tsv":
        ["wgs_alignqc_summary", "wgs_alignqc_summary_nodna"],
}

CONFIG_DOMAIN = {
    "run_ecdna": ["true", "false"],
    "run_neoantigen": ["true", "false"],
    "run_ascat": ["true", "false"],
    "run_verifybamid2": ["true", "false"],
    "run_bqsr": ["true", "false"],
    "run_hla_loh": ["true", "false"],
    "run_hla_rna": ["true", "false"],
    "run_scrna_corr": ["true", "false"],
    "tumor_only": ["true", "false"],
    "has_dna": ["true", "false"],
    "pairs_list": [[], ["Pt01"]],
    "samples_scRNA": [[], ["Pt01"]],
    "samples_DNA": [[], ["Pt01-TD"]],
    "samples_bulkRNA": [[], ["Pt01-TR"]],
    "oncokb_token_file": ["", "token"],
}
WILDCARD_DOMAIN = {
    "control": ["", "ctrl"],
    "assay": ["wgs", "rnaseq", "scrna"],
}


def eval_when(expr, config, wildcard):
    if not expr:
        return True
    py = expr.replace("&&", " and ").replace("||", " or ")
    ns = {
        "config": types.SimpleNamespace(**config),
        "wildcard": types.SimpleNamespace(**wildcard),
        "len": len,
    }
    return bool(eval(py, {"__builtins__": {}}, ns))


def referenced_keys(rules):
    cfg, wild = set(), set()
    for rule in rules:
        when = rule.get("when", "")
        cfg.update(re.findall(r"config\.([A-Za-z_][A-Za-z0-9_]*)", when))
        wild.update(re.findall(r"wildcard\.([A-Za-z_][A-Za-z0-9_]*)", when))
    return sorted(cfg), sorted(wild)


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

    def test_companions_share_outputs_and_inputs(self):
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

    def test_hla_loh_cohort_companion_shares_outputs(self):
        a, c = RULES["hla_loh_cohort"], RULES["hla_loh_cohort_none"]
        self.assertEqual(sorted(a["output"]), sorted(c["output"]))
        self.assertEqual(sorted(a.get("protected_output", [])),
                         sorted(c.get("protected_output", [])))

    def test_shared_output_groups_partition_all_states(self):
        for out, expected in SHARED_GROUPS.items():
            actual = sorted(name for name, rule in RULES.items()
                            if out in rule.get("output", []))
            self.assertEqual(actual, sorted(expected), out)
            rules = [RULES[name] for name in expected]
            cfg_keys, wild_keys = referenced_keys(rules)
            cfg_domains = [CONFIG_DOMAIN.get(k, ["", "x"]) for k in cfg_keys]
            wild_domains = [WILDCARD_DOMAIN.get(k, ["x"]) for k in wild_keys]
            for cfg_vals in itertools.product(*cfg_domains):
                cfg = dict(zip(cfg_keys, cfg_vals))
                for wild_vals in itertools.product(*wild_domains):
                    wild = dict(zip(wild_keys, wild_vals))
                    active = [name for name in expected
                              if eval_when(RULES[name].get("when", ""),
                                           cfg, wild)]
                    if out.startswith("qc/alignqc/{sample}.selfSM") or \
                            out.startswith("qc/alignqc/{sample}.Ancestry"):
                        want = 1 if wild.get("assay") == "wgs" else 0
                    elif out in ONLY_WHEN and \
                            cfg.get(ONLY_WHEN[out]) != "true":
                        want = 0
                    else:
                        want = 1
                    self.assertEqual(
                        len(active), want,
                        f"{out}: cfg={cfg} wild={wild} active={active}")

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

            out4 = os.path.join(td, "star.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts",
                                              "summarize_star_logs.py"),
                 "--none", "--output", out4],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            lines = Path(out4).read_text().splitlines()
            self.assertEqual(len(lines), 1)
            self.assertTrue(lines[0].startswith("sample\ttotal_reads"))

            c1 = os.path.join(td, "ecdna_counts.tsv")
            c2 = os.path.join(td, "ecdna_genes.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts",
                                              "collect_ecdna.py"),
                 "--none", "--counts-output", c1, "--genes-output", c2],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(Path(c1).read_text().strip(),
                             "sample\tecDNA_count")
            self.assertTrue(Path(c2).read_text().splitlines()[0].startswith(
                "sample\tamplicon\tclassification\tgene"))

            out5 = os.path.join(td, "cohort.tsv")
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO, "scripts",
                                              "cohort_tables.py"),
                 "--none", "--output", out5],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(Path(out5).read_text().strip(), "sample")

    def test_ecdna_not_run_report_text(self):
        with tempfile.TemporaryDirectory() as td:
            ecdna = Path(td) / "cohort_ecdna.tsv"
            ecdna.write_text("sample\tecDNA_count\n")
            out = Path(td) / "report.md"
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "clinical_report.py"),
                 "--ecdna", str(ecdna), "--output-md", str(out)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("eCDNA/AmpliconSuite analysis did not run",
                          out.read_text())


if __name__ == "__main__":
    unittest.main(verbosity=2)
