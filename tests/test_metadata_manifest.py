#!/usr/bin/env python3
"""Manifest/metadata/docs consistency guards for the venus catalog entry.

CI previously validated TOML syntax only; this verifies the catalog metadata
scope/count against the actual rule manifest, every env has its lock, and the
corrected method/rationale statements stay fixed.
"""
import json
import re
import tomllib
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent


def load_rules():
    names = []
    for p in [REPO / "venus.oxoflow"] + sorted((REPO / "rules").glob("*.oxoflow")):
        doc = tomllib.load(open(p, "rb"))
        names.extend(r["name"] for r in doc.get("rules", []))
    return names


class MetadataManifest(unittest.TestCase):
    def test_rule_count_and_scope_match_manifest(self):
        names = load_rules()
        self.assertEqual(len(names), len(set(names)), "duplicate rule names")
        meta = json.loads((REPO / "metadata.json").read_text())
        self.assertEqual(meta["rule_count"], len(names))
        self.assertEqual(sorted(meta["scope"]), sorted(names))
        for missing in ("clinical_cohort_none", "cohort_tables_none",
                        "ecdna_cohort_none", "neoantigen_report_scrna_paired",
                        "rna_fusion_cohort_none", "rna_qc_summary_none"):
            self.assertIn(missing, meta["scope"])

    def test_every_env_has_lock_and_metadata_path_is_correct(self):
        envs = sorted((REPO / "envs").glob("*/pixi.toml"))
        self.assertTrue(envs)
        for e in envs:
            lock = e.with_name("pixi.lock")
            self.assertTrue(lock.exists(), f"missing {lock}")
        meta = json.loads((REPO / "metadata.json").read_text())
        inst = json.dumps(meta["installation"]).lower()
        self.assertNotIn(".oxo-flow/pixi", inst)
        self.assertNotIn("except arcas", inst)
        self.assertIn("envs/<module>/.pixi/envs/default", inst)
        self.assertNotIn("may mix", inst)

    def test_docs_no_longer_contain_false_audit_claims(self):
        rationale = (REPO / "docs" / "method-rationale.md").read_text()
        self.assertNotIn("germline SV calling for normal tissue", rationale)
        self.assertNotIn("SigProfiler SBS96 fitting", rationale)
        self.assertNotIn("below ~0.80", rationale)
        self.assertNotIn("neoantigen module is tumor-only-gated", rationale)
        readme = (REPO / "README.md").read_text()
        self.assertNotIn("may mix both modes", readme)
        self.assertNotIn("sv.candidate.vcf.gz", readme)
        self.assertNotIn("≥10 mut/Mb cutoff", readme)
        arcas = (REPO / "envs" / "arcas" / "pixi.toml").read_text()
        self.assertNotIn("does NOT exist", arcas)
        venus = (REPO / "venus.oxoflow").read_text()
        self.assertNotIn("via --coding-mb in tmb_from_maf.py", venus)
        self.assertIn("--interval-set-rule INTERSECTION", venus)
        artifacts = (REPO / "docs" / "artifacts.md").read_text()
        self.assertIn("align/{sample}/{sample}.markdup.bai", artifacts)
        c_row = next(line for line in artifacts.splitlines()
                     if line.startswith("| **C — declared, deletable**"))
        self.assertIn("align/{sample}/{sample}.markdup.bai", c_row)
        self.assertIn("mosdepth.regions.bed.gz", c_row)
        self.assertNotIn("only `align/{sample}/{sample}.markdup.bam`", c_row)
        self.assertNotIn("only declared deletable class left", artifacts)


class RuleStaticContracts(unittest.TestCase):
    def setUp(self):
        self.rules = {}
        for p in [REPO / "venus.oxoflow"] + sorted((REPO / "rules").glob("*.oxoflow")):
            doc = tomllib.load(open(p, "rb"))
            for r in doc.get("rules", []):
                self.rules[r["name"]] = r

    def test_mutect2_interval_intersection_is_always_passed(self):
        for name in ("mutect2_paired", "mutect2_tumoronly"):
            sh = self.rules[name]["shell"]
            self.assertIn("--interval-set-rule INTERSECTION", sh, name)
            self.assertLess(sh.index("--interval-set-rule INTERSECTION"),
                            sh.index("{config.mutect_target_args}"), name)

    def test_hla_qc_has_no_unused_declared_inputs(self):
        self.assertNotIn("{config.venus_tools}/hla_consistency.py",
                         self.rules["hla_type_rna"]["input"])
        self.assertNotIn("hla/{experiment}/hla.result.txt",
                         self.rules["hla_dna_rna_qc"]["input"])
        self.assertIn("{config.venus_tools}/hla_consistency.py",
                      self.rules["hla_dna_rna_qc"]["input"])

    def test_merge_counts_declares_gtf_input(self):
        r = self.rules["merge_counts"]
        self.assertIn("{config.gencode_gtf}", r["input"])
        self.assertIn('gtf="$1"; shift;', r["shell"])
        self.assertIn('--gtf "$gtf"', r["shell"])

    def test_tmb_rule_passes_gtf_and_known_sample(self):
        r = self.rules["tmb_per_pair"]
        self.assertIn("{config.gencode_gtf}", r["input"])
        self.assertIn("--gtf {input[2]}", r["shell"])
        self.assertIn("--samples '{experiment}'", r["shell"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
