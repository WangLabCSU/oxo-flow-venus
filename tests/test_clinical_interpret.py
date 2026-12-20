#!/usr/bin/env python3
"""Tests for clinical_interpret.py — audit M7 (therapy-matching layer).

Covers: NMPA reachability contract (every curated row must be reachable from
at least one code key-construction path), ERBB2 amp wiring (M2), NTRK folding
(M3), BRCA1/2 somatic-loss context row (M4), per-gene CNV tiers (M5), and
cohort-mode caveats (m1).

Run: python3 tests/test_clinical_interpret.py   (needs pandas)
"""
import csv
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import clinical_interpret as ci  # noqa: E402

NMPA = os.path.join(REPO, "resources", "clinical", "nmpa_oncology_approvals.tsv")
FUSIONS = os.path.join(REPO, "resources", "clinical", "actionable_fusion_pairs.tsv")
CNVGENES = os.path.join(REPO, "resources", "clinical", "actionable_cnv_genes.tsv")

SNV_COLS = ["chrom", "pos", "ref", "alt", "gene", "hgvsp", "consequence",
            "tumor_vaf", "tumor_dp", "gnomad_af", "clinvar_id", "clinvar_sig",
            "kb_tag", "civic_variant_id", "civic_variant",
            "civic_evidence_levels", "civic_evidence_types", "civic_therapies",
            "civic_diseases", "amp_tier", "amp_level", "evidence_source",
            "tier_basis"]


def write_tsv(path, cols, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


def run_interpret(tmp, snv_rows, cnv_rows, sv_rows, tmb_rows=None,
                  cohort_mode="tumor_only", tumor_type="", extra_args=()):
    d = tmp
    write_tsv(os.path.join(d, "snv.tsv"), SNV_COLS, snv_rows)
    write_tsv(os.path.join(d, "cnv.tsv"),
              ["gene", "call", "segment_log2", "segment_cn", "segment",
               "ecDNA_evidence", "disease_context", "therapy_context",
               "amp_tier"], cnv_rows)
    write_tsv(os.path.join(d, "sv.tsv"),
              ["fusion_candidate", "gene_5_call", "gene_3_call", "breakpoint1",
               "breakpoint2", "scoring"], sv_rows)
    if tmb_rows is None:
        tmb_path = ""
    else:
        write_tsv(os.path.join(d, "tmb.tsv"),
                  ["pair_id", "coding_mb", "tmb_mut_per_mb",
                   "all_somatic_mut_per_mb"], tmb_rows)
        tmb_path = os.path.join(d, "tmb.tsv")
    cmd = [sys.executable, os.path.join(REPO, "scripts", "clinical_interpret.py"),
           "--patient", "T1", "--snv-evidence", os.path.join(d, "snv.tsv"),
           "--cnv-evidence", os.path.join(d, "cnv.tsv"),
           "--sv-evidence", os.path.join(d, "sv.tsv"),
           "--tmb", tmb_path, "--nmpa", NMPA,
           "--cohort-mode", cohort_mode,
           "--out-biomarkers", os.path.join(d, "bm.tsv"),
           "--out-therapies", os.path.join(d, "th.tsv")]
    if tumor_type:
        cmd += ["--tumor-type", tumor_type]
    cmd += list(extra_args)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    with open(os.path.join(d, "bm.tsv")) as fh:
        bm = list(csv.DictReader(fh, delimiter="\t"))
    with open(os.path.join(d, "th.tsv")) as fh:
        th = list(csv.DictReader(fh, delimiter="\t"))
    return bm, th


def empty_snv():
    return ["7", "1", "A", "T", "TEST1", "A1T", "missense_variant",
            "0.5", "100", "0.0001", "", "", "", "", "", "", "", "", "", "", "",
            "", "no_kb_match"]


class Reachability(unittest.TestCase):
    def test_every_nmpa_row_is_reachable(self):
        """Audit M7: static contract — each DNA/status-keyed curated row must
        be constructible by at least one code path. Protein-keyed rows
        (IHC-defined: HER2-low RC48, CLDN18.2 zolbetuximab) are exempt by
        design: WGS cannot map them automatically; they belong to the
        orthogonal-testing recommendation."""
        table = list(csv.DictReader(open(NMPA), delimiter="\t"))
        table_keys = {r["biomarker_key"] for r in table
                      if r["keying_modality"] != "protein"}
        keys = set(ci.ALLELE_NMPA_KEYS.values())
        keys |= {"MSI-H positive", "TMB-H (FDA >=13 mut/Mb)",
                 "TMB borderline (10-<13 mut/Mb)",
                 "BRCA1/2 loss (somatic, context)"}
        for row in csv.DictReader(open(CNVGENES), delimiter="\t"):
            if row["call_type"] == "amp":
                keys.add(f"{row['gene']} amp")
        for row in csv.DictReader(open(FUSIONS), delimiter="\t"):
            keys.add(ci.fusion_nmpa_key(row["gene_5"]))
        self.assertEqual(set(), table_keys - keys,
                         "unreachable NMPA rows (dead keys)")
        protein = [r for r in table if r["keying_modality"] == "protein"]
        for r in protein:
            self.assertEqual("false", r["context_only"],
                             "protein rows are IHC label realities; they must "
                             "stay visible in curation docs")

    def test_ntrk_folding(self):
        self.assertEqual(ci.fusion_nmpa_key("NTRK1"), "NTRK fusion resolved")
        self.assertEqual(ci.fusion_nmpa_key("NTRK3"), "NTRK fusion resolved")
        self.assertEqual(ci.fusion_nmpa_key("ALK"), "ALK fusion resolved")

    def test_every_row_has_tumor_scope(self):
        """P1: the tumor-type gate depends on every curated row declaring a
        tumor_scope so scoping is total (no silently-ungated row)."""
        table = list(csv.DictReader(open(NMPA), delimiter="\t"))
        self.assertIn("tumor_scope", table[0],
                      "NMPA table must carry a tumor_scope column")
        for r in table:
            self.assertTrue(r["tumor_scope"].strip(),
                            f"row '{r['biomarker_key']}' missing tumor_scope")


class TumorScopeGate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_empty_tumor_type_is_pre_scope_behaviour(self):
        """No --tumor-type => every row emitted (gastric rows visible in what
        would otherwise be a colorectal cohort)."""
        _, th = run_interpret(self.tmp.name, [empty_snv()], [
            ["BRCA1", "deletion", "-1.5", "0", "17:1-2(1.0Mb)",
             "", "gastric", "PARP context", "III"]], [])
        self.assertTrue([t for t in th if "olaparib" in t["therapy"]],
                        "pre-scope behaviour must keep the context row")

    def test_gastric_row_suppressed_in_colorectal_cohort(self):
        """P1: a BRCA1-loss PARP row is gastric/GEJ-scoped and must be
        suppressed when the cohort declares colorectal."""
        bm, th = run_interpret(self.tmp.name, [empty_snv()], [
            ["BRCA1", "deletion", "-1.5", "0", "17:1-2(1.0Mb)",
             "", "gastric", "PARP context", "III"]], [],
            tumor_type="colorectal")
        bio = [b for b in bm if b["biomarker"].startswith("BRCA1")][0]
        self.assertEqual(bio["nmpa_key"], "BRCA1/2 loss (somatic, context)")
        self.assertFalse([t for t in th if "olaparib" in t["therapy"]],
                         "gastric-scoped PARP row leaked into a CRC cohort")

    def test_gastric_row_kept_in_gastric_cohort(self):
        _, th = run_interpret(self.tmp.name, [empty_snv()], [
            ["BRCA1", "deletion", "-1.5", "0", "17:1-2(1.0Mb)",
             "", "gastric", "PARP context", "III"]], [],
            tumor_type="gastric_gej")
        row = [t for t in th if "olaparib" in t["therapy"]]
        self.assertTrue(row and "context only" in row[0]["region_or_approval"])

    def test_pan_cancer_row_survives_any_cohort(self):
        """NTRK is tissue-agnostic (pan_cancer scope): 1L therapy mapping
        must survive a colorectal cohort."""
        bm, th = run_interpret(self.tmp.name, [empty_snv()], [], [
            ["TPM3--NTRK1", "TPM3", "NTRK1", "chr1:1", "chr1:2", "paired-both"]],
            tumor_type="colorectal")
        bio = [b for b in bm if "fusion" in b["biomarker"]
               and "screening" not in b["class"]]
        self.assertTrue(bio and bio[0]["amp_tier"] == "II")
        self.assertTrue(any("larotrectinib" in t["therapy"] for t in th))

    def test_erbb2_amp_gastric_row_suppressed_in_crc(self):
        """ERBB2 amp maps to gastric/GEJ trastuzumab rows; a colorectal
        cohort must not surface them."""
        _, th = run_interpret(self.tmp.name, [empty_snv()], [
            ["ERBB2", "focal_amplification", "3.1", "12", "17:35-38(0.5Mb)",
             "yes", "gastric/GEJ", "anti-HER2", "II"]], [],
            tumor_type="colorectal")
        ths = {t["therapy"] for t in th if t["biomarker"].startswith("ERBB2")}
        self.assertNotIn("trastuzumab + chemo (FL/XELOX)", ths)
        self.assertNotIn("trastuzumab deruxtecan (T-DXd)", ths)


class Behaviors(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_erbb2_amp_wires_her2_rows(self):
        bm, th = run_interpret(self.tmp.name, [empty_snv()], [
            ["ERBB2", "focal_amplification", "3.1", "12", "17:35-38(0.5Mb)",
             "yes", "gastric/GEJ", "anti-HER2", "II"]], [])
        bio = [b for b in bm if b["biomarker"].startswith("ERBB2")]
        self.assertTrue(bio and bio[0]["amp_tier"] == "II")
        ths = {t["therapy"] for t in th if t["biomarker"].startswith("ERBB2")}
        self.assertIn("trastuzumab + chemo (FL/XELOX)", ths)
        self.assertIn("trastuzumab deruxtecan (T-DXd)", ths)
        req = next(t["requires"] for t in th
                   if t["therapy"].startswith("trastuzumab + chemo"))
        self.assertIn("IHC3+", req)

    def test_ntrk1_fusion_maps_curated_row(self):
        bm, th = run_interpret(self.tmp.name, [empty_snv()], [], [
            ["TPM3--NTRK1", "TPM3", "NTRK1", "chr1:1", "chr1:2", "paired-both"]])
        bio = [b for b in bm if "fusion" in b["biomarker"] and "screening" not in b["class"]]
        self.assertTrue(bio and bio[0]["amp_tier"] == "II")
        ths = {t["therapy"] for t in th}
        self.assertTrue(any("larotrectinib" in t for t in ths))

    def test_brca1_del_is_context_only(self):
        bm, th = run_interpret(self.tmp.name, [empty_snv()], [
            ["BRCA1", "deletion", "-1.5", "0", "17:1-2(1.0Mb)",
             "", "gastric", "PARP context", "III"]], [])
        bio = [b for b in bm if b["biomarker"].startswith("BRCA1")][0]
        self.assertEqual(bio["nmpa_key"], "BRCA1/2 loss (somatic, context)")
        row = [t for t in th if "olaparib" in t["therapy"]]
        self.assertTrue(row and "context only" in row[0]["region_or_approval"])

    def test_cnv_tier_from_table_not_blanket_ii(self):
        bm, th = run_interpret(self.tmp.name, [empty_snv()], [
            ["CCNE1", "focal_amplification", "2.0", "8", "19:1-2(0.3Mb)",
             "yes", "gastric/ovarian", "trial", "III"]], [])
        bio = [b for b in bm if b["biomarker"].startswith("CCNE1")][0]
        self.assertEqual(bio["amp_tier"], "III")

    def test_cohort_mode_paired_caveat(self):
        row = list(empty_snv())
        row[13] = "v9"  # civic match -> variant is retained by `keep`
        bm, _ = run_interpret(self.tmp.name, [row], [], [],
                              cohort_mode="paired")
        snv = [b for b in bm if b["class"] == "SNV/indel"
               and b["biomarker"].startswith("TEST1")]
        self.assertTrue(snv, bm)
        self.assertIn("matched-normal filtered", snv[0]["caveat"])

    def test_germline_screen_counts_clinvar(self):
        row = list(empty_snv())
        row[11] = "Pathogenic"  # clinvar_sig
        bm, _ = run_interpret(self.tmp.name, [row], [], [],
                              tmb_rows=[["T1", "30", "15.0", "20.0"]])
        tmb = [b for b in bm if b["class"] == "TMB"][0]
        self.assertIn("germline screen: 1 pathogenic", tmb["detail"])
        self.assertIn("0 likely pathogenic", tmb["detail"])
        self.assertIn("0 conflicting (excluded)", tmb["detail"])
        self.assertIn("TMB-H (FDA >=13", tmb["biomarker"])


class AuditG4Regressions(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def test_intragenic_bnd_is_not_resolved_actionable_fusion(self):
        bm, th = run_interpret(
            self.tmp.name, [empty_snv()], [],
            [["NTRK1--NTRK1", "NTRK1", "NTRK1", "chr1:1", "chr1:2",
              "paired-both"]])
        fusions = [b for b in bm if b["class"].startswith("SV/fusion")]
        self.assertEqual(len(fusions), 1)
        self.assertEqual(fusions[0]["class"], "SV/fusion screening")
        self.assertEqual(fusions[0]["amp_tier"], "")
        self.assertIn("intragenic", fusions[0]["detail"])
        self.assertEqual(fusions[0]["nmpa_key"], "")
        self.assertFalse([t for t in th if "larotrectinib" in t["therapy"]])

    def test_header_only_snv_is_zero_calls_not_not_run(self):
        bm, _ = run_interpret(
            self.tmp.name, [], [], [],
            tmb_rows=[["T1", "30.00", "0.000", "0.000"]])
        snv = [b for b in bm if b["class"] == "SNV/indel"]
        self.assertEqual(len(snv), 1)
        self.assertIn("zero calls", snv[0]["biomarker"])
        self.assertNotEqual(snv[0]["biomarker"], "not_run")
        tmb = [b for b in bm if b["class"] == "TMB"][0]
        self.assertIn("not TMB-H", tmb["biomarker"])
        self.assertNotIn("not_run", tmb["biomarker"])

    def test_missing_snv_table_is_not_run(self):
        d = self.tmp.name
        snv = os.path.join(d, "snv.tsv")
        cnv = os.path.join(d, "cnv.tsv")
        sv = os.path.join(d, "sv.tsv")
        write_tsv(cnv, ["gene", "call", "segment_log2", "segment_cn",
                        "segment", "ecDNA_evidence", "disease_context",
                        "therapy_context", "amp_tier"], [])
        write_tsv(sv, ["fusion_candidate", "gene_5_call", "gene_3_call",
                       "breakpoint1", "breakpoint2", "scoring"], [])
        proc = subprocess.run(
            [sys.executable, os.path.join(REPO, "scripts",
                                          "clinical_interpret.py"),
             "--patient", "T1", "--snv-evidence", snv,
             "--cnv-evidence", cnv, "--sv-evidence", sv,
             "--tmb", "", "--nmpa", NMPA,
             "--out-biomarkers", os.path.join(d, "bm.tsv"),
             "--out-therapies", os.path.join(d, "th.tsv")],
            capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        bm = list(csv.DictReader(open(os.path.join(d, "bm.tsv")),
                                 delimiter="\t"))
        snv_bm = [b for b in bm if b["class"] == "SNV/indel"][0]
        self.assertEqual(snv_bm["biomarker"], "not_run")

    def test_header_only_maf_to_zero_tmb_chain(self):
        d = self.tmp.name
        maf = os.path.join(d, "zero.maf")
        maf_cols = ("Chromosome\tStart_Position\tEnd_Position\t"
                    "Reference_Allele\tTumor_Seq_Allele2\t"
                    "Tumor_Sample_Barcode\tVariant_Type\t"
                    "Variant_Classification\n")
        with open(maf, "w") as fh:
            fh.write("## header-only MAF\n" + maf_cols)
        gtf = os.path.join(d, "genes.gtf")
        with open(gtf, "w") as fh:
            fh.write('chr1\tsrc\tCDS\t1\t1000000\t.\t+\t.\t'
                     'gene_id "G1"; transcript_id "T1";\n')
        tmb = os.path.join(d, "tmb.tsv")
        proc = subprocess.run(
            [sys.executable, os.path.join(REPO, "scripts", "tmb_from_maf.py"),
             "--mafs", maf, "--gtf", gtf, "--samples", "T1",
             "--target-mb", "3000", "--output", tmb],
            capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        write_tsv(os.path.join(d, "snv.tsv"), SNV_COLS, [])
        write_tsv(os.path.join(d, "cnv.tsv"),
                  ["gene", "call", "segment_log2", "segment_cn",
                   "segment", "ecDNA_evidence", "disease_context",
                   "therapy_context", "amp_tier"], [])
        write_tsv(os.path.join(d, "sv.tsv"),
                  ["fusion_candidate", "gene_5_call", "gene_3_call",
                   "breakpoint1", "breakpoint2", "scoring"], [])
        proc2 = subprocess.run(
            [sys.executable, os.path.join(REPO, "scripts",
                                          "clinical_interpret.py"),
             "--patient", "T1", "--snv-evidence", os.path.join(d, "snv.tsv"),
             "--cnv-evidence", os.path.join(d, "cnv.tsv"),
             "--sv-evidence", os.path.join(d, "sv.tsv"),
             "--tmb", tmb, "--nmpa", NMPA,
             "--out-biomarkers", os.path.join(d, "bm.tsv"),
             "--out-therapies", os.path.join(d, "th.tsv")],
            capture_output=True, text=True)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        bm = list(csv.DictReader(open(os.path.join(d, "bm.tsv")),
                                 delimiter="\t"))
        snv = [b for b in bm if b["class"] == "SNV/indel"][0]
        self.assertIn("zero calls", snv["biomarker"])
        tmb_bm = [b for b in bm if b["class"] == "TMB"][0]
        self.assertIn("not TMB-H (0.0 mut/Mb coding)", tmb_bm["biomarker"])
        self.assertNotEqual(tmb_bm["biomarker"], "not_run")

    def test_tmb_provenance_reports_configured_pon(self):
        pon = "/ref/cohort_1000g_pon.vcf.gz"
        bm, _ = run_interpret(
            self.tmp.name, [empty_snv()], [], [],
            tmb_rows=[["T1", "30.00", "5.000", "6.000"]],
            cohort_mode="tumor_only", extra_args=["--pon", pon])
        tmb = [b for b in bm if b["class"] == "TMB"][0]
        self.assertIn(f"tumor-only, PoN {pon}", tmb["detail"])
        self.assertNotIn("no PoN", tmb["detail"])

    def test_clinvar_significance_tokens_exclude_conflicting_and_split_likely(self):
        rows = []
        for i, sig in enumerate([
                "Pathogenic", "Likely_pathogenic",
                "Conflicting_interpretations_of_pathogenicity"]):
            r = list(empty_snv())
            r[4] = f"GENE{i}"
            r[11] = sig
            rows.append(r)
        bm, _ = run_interpret(
            self.tmp.name, rows, [], [],
            tmb_rows=[["T1", "30.00", "5.000", "6.000"]])
        tmb = [b for b in bm if b["class"] == "TMB"][0]
        self.assertIn("1 pathogenic", tmb["detail"])
        self.assertIn("1 likely pathogenic", tmb["detail"])
        self.assertIn("1 conflicting (excluded)", tmb["detail"])
        self.assertNotIn("3 pathogenic", tmb["detail"])

    def test_msi_raw_fallback_uses_assay_specific_cutoff(self):
        msi = os.path.join(self.tmp.name, "raw.msi.tsv")
        write_tsv(msi, ["Total_Number_of_Sites", "Number_of_Unstable_Sites", "%"],
                  [["100", "5", "5.0"]])
        bm_wgs, _ = run_interpret(
            self.tmp.name, [empty_snv()], [], [],
            cohort_mode="paired",
            extra_args=["--msi", msi, "--msi-mode", "wgs"])
        msi_wgs = [b for b in bm_wgs if b["class"] == "MSI"][0]
        self.assertEqual(msi_wgs["amp_tier"], "I")
        self.assertIn("WGS cutoff 3.5%", msi_wgs["biomarker"])
        bm_wes, _ = run_interpret(
            self.tmp.name, [empty_snv()], [], [],
            cohort_mode="paired",
            extra_args=["--msi", msi, "--msi-mode", "wes"])
        msi_wes = [b for b in bm_wes if b["class"] == "MSI"][0]
        self.assertEqual(msi_wes["amp_tier"], "")
        self.assertIn("WES cutoff 15%", msi_wes["biomarker"])

    def test_msi_wes_status_without_raw_summary_is_not_not_run(self):
        msi_cohort = os.path.join(self.tmp.name, "msi_cohort.tsv")
        write_tsv(msi_cohort, ["sample", "msi_status_wgs", "msi_status_wes"],
                  [["T1", "", "MSI-H"]])
        bm, _ = run_interpret(
            self.tmp.name, [empty_snv()], [], [],
            cohort_mode="paired",
            extra_args=["--msi-cohort", msi_cohort])
        msi = [b for b in bm if b["class"] == "MSI"][0]
        self.assertEqual(msi["amp_tier"], "I")
        self.assertIn("MSI-H (WES 15%)", msi["biomarker"])

    def test_paired_screening_evidence_uses_somaticSV_label(self):
        bm, _ = run_interpret(
            self.tmp.name, [empty_snv()], [],
            [["FGFR2 (single breakpoint; partner unresolved)", "FGFR2", "",
              "chr10:1", "chr7:2", "somaticSV"]],
            cohort_mode="paired")
        row = [b for b in bm if b["class"].startswith("SV/fusion")][0]
        self.assertIn("somaticSV coordinate screen", row["evidence"])
        self.assertNotIn("tumorSV", row["evidence"])

    def test_nmpa_line_or_level_has_no_pipe_separator(self):
        _, th = run_interpret(
            self.tmp.name, [], [],
            [["TPM3--NTRK1", "TPM3", "NTRK1", "chr1:1", "chr1:2",
              "paired-both"]])
        nmpa = [t for t in th if t["therapy"].startswith("larotrectinib")]
        self.assertTrue(nmpa)
        self.assertNotIn("|", nmpa[0]["line_or_level"])

    def test_oncokb_columns_propagate_to_biomarkers(self):
        d = self.tmp.name
        cols = SNV_COLS + ["oncokb_level", "oncokb_treatment",
                           "oncokb_mutation_effect", "oncokb_oncogenic",
                           "oncokb_fda_level", "oncokb_tumor_type",
                           "oncokb_data_version"]
        row = list(empty_snv())
        row[13] = ""  # no CIViC match: OncoKB alone must retain the row
        row += ["LEVEL_2", "drugX[LEVEL_2]", "Gain-of-function",
                "Oncogenic", "LEVEL_Fda2", "COADREAD", "v7.8"]
        write_tsv(os.path.join(d, "snv.tsv"), cols, [row])
        write_tsv(os.path.join(d, "cnv.tsv"),
                  ["gene", "call", "segment_log2", "segment_cn",
                   "segment", "ecDNA_evidence", "disease_context",
                   "therapy_context", "amp_tier"], [])
        write_tsv(os.path.join(d, "sv.tsv"),
                  ["fusion_candidate", "gene_5_call", "gene_3_call",
                   "breakpoint1", "breakpoint2", "scoring"], [])
        proc = subprocess.run(
            [sys.executable, os.path.join(REPO, "scripts",
                                          "clinical_interpret.py"),
             "--patient", "T1", "--snv-evidence", os.path.join(d, "snv.tsv"),
             "--cnv-evidence", os.path.join(d, "cnv.tsv"),
             "--sv-evidence", os.path.join(d, "sv.tsv"),
             "--tmb", "", "--nmpa", NMPA,
             "--out-biomarkers", os.path.join(d, "bm.tsv"),
             "--out-therapies", os.path.join(d, "th.tsv")],
            capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        bm = list(csv.DictReader(open(os.path.join(d, "bm.tsv")),
                                 delimiter="\t"))
        snv = [b for b in bm if b["class"] == "SNV/indel"
               and b["biomarker"].startswith("TEST1")][0]
        self.assertEqual(snv["oncokb_level"], "LEVEL_2")
        self.assertEqual(snv["oncokb_treatment"], "drugX[LEVEL_2]")
        self.assertEqual(snv["oncokb_data_version"], "v7.8")


if __name__ == "__main__":
    unittest.main(verbosity=2)
