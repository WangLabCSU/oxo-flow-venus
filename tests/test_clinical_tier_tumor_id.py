#!/usr/bin/env python3
"""Regression for --tumor-id in a paired, NORMAL-FIRST VCF (issue #30 / PR #59).

pVAC/paired CRC VCFs list the NORMAL first, so the historical
`sample = list(vcf.header.samples)[0]` in clinical_tier.py silently reported
the normal's AF/AD/DP as if it were the tumor's. clinical_tier.py now resolves
the tumor BY NAME and refuses to guess when the name is absent. This test
locks in all three contracts:

  1. --tumor-id present  -> the named tumor's genotype is used
  2. --tumor-id absent   -> documented legacy fallback (first sample)
  3. --tumor-id unknown  -> non-zero exit, refuses to guess

Run: python3 tests/test_clinical_tier_tumor_id.py   (needs pandas + pysam)
"""
import csv
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPT = os.path.join(REPO, "scripts", "clinical_tier.py")

VAR_HDR = ["variant_id", "feature_name", "variant", "hgvs_descriptions",
           "vicc_compliant_name", "single_variant_molecular_profile_id",
           "clinvar_ids", "reference_build", "chromosome", "start", "stop",
           "reference_bases", "variant_bases"]
EV_HDR = ["molecular_profile_id", "therapies", "disease", "evidence_level",
          "evidence_type"]
AS_HDR = ["molecular_profile_id", "therapies", "disease", "amp_category",
          "assertion_type", "regulatory_approval", "nccn_guideline",
          "significance"]


def _w(path, cols):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")


class TumorId(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        for name, cols in (("var.tsv", VAR_HDR), ("ev.tsv", EV_HDR),
                           ("as.tsv", AS_HDR)):
            _w(os.path.join(d, name), cols)

        # Two-sample VCF, NORMAL listed FIRST (the paired-VCF contract).
        # NORMAL carries a low AF (10/100); TUMOR a high AF (70/100).
        csq_def = "SYMBOL|Consequence|HGVSp"
        vcf = [
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr7>",
            "##INFO=<ID=CSQ,Number=.,Type=String,"
            'Description="Format: ' + csq_def + '">',
            '##INFO=<ID=AF,Number=A,Type=Float,Description="gnomAD AF">',
            '##INFO=<ID=CLNSIG,Number=.,Type=String,'
            'Description="ClinVar significance">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="G">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR",
            "chr7\t55191822\t.\tC\tT\t100\tPASS\t"
            "CSQ=EGFR|missense_variant|ENSP00000275493.2:p.Leu858Arg\t"
            "GT:AD:DP\t0/0:90,10:100\t0/1:30,70:100",
        ]
        cls.vcf = os.path.join(d, "in.vcf")
        with open(cls.vcf, "w") as fh:
            fh.write("\n".join(vcf) + "\n")
        cls.d = d

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def _run(self, *extra):
        out = os.path.join(self.d, "out.tsv")
        proc = subprocess.run(
            [sys.executable, SCRIPT, "--vcf", self.vcf,
             "--civic-variant-tsv", os.path.join(self.d, "var.tsv"),
             "--civic-evidence-tsv", os.path.join(self.d, "ev.tsv"),
             "--civic-assertion-tsv", os.path.join(self.d, "as.tsv"),
             "--out", out, *extra],
            capture_output=True, text=True)
        rows = []
        if os.path.exists(out):
            with open(out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
        return proc, rows

    def test_tumor_id_picks_named_tumor_not_normal(self):
        proc, rows = self._run("--tumor-id", "TUMOR")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(rows), 1)
        # 30/70 -> 0.7, NOT the normal's 10/90 -> 0.1
        self.assertEqual(rows[0]["tumor_vaf"], "0.7")
        self.assertEqual(rows[0]["tumor_dp"], "100")

    def test_default_still_first_sample_documents_legacy(self):
        # No --tumor-id: first sample (NORMAL) is used — the pre-fix path,
        # retained deliberately as the documented fallback.
        proc, rows = self._run()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(rows[0]["tumor_vaf"], "0.1")

    def test_absent_tumor_id_refuses_to_guess(self):
        proc, _ = self._run("--tumor-id", "NOSUCH")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("not among VCF", proc.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
