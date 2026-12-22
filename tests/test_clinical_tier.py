#!/usr/bin/env python3
"""Unit + integration tests for clinical_tier.py (issue #30 acceptance).

Run: python3 tests/test_clinical_tier.py   (needs pandas + pysam)
Integration fixtures mirror the CIViC monthly-dump TSV column contract used
by load_civic() and a minimal VEP-style CSQ VCF.
"""
import csv
import os
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import clinical_tier as ct  # noqa: E402

VARIANT_COLS = ["variant_id", "feature_name", "variant", "hgvs_descriptions",
                "vicc_compliant_name", "single_variant_molecular_profile_id",
                "clinvar_ids", "reference_build", "chromosome", "start",
                "stop", "reference_bases", "variant_bases"]
EVIDENCE_COLS = ["molecular_profile_id", "therapies", "disease",
                 "evidence_level", "evidence_type"]
ASSERTION_COLS = ["molecular_profile_id", "therapies", "disease",
                  "amp_category", "assertion_type", "regulatory_approval",
                  "nccn_guideline", "significance"]


def tsv(path, cols, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


# variant_id, gene, name, hgvs, vicc, mp
VARIANTS = [
    ("v1", "EGFR", "E746_A750del", "", "", "mp1"),
    ("v2", "EGFR", "L858R", "", "", "mp2"),
    ("v3", "EGFR", "L747_P753delinsS", "", "", "mp3"),
    ("v4", "EGFR", "V769_D770insASV", "NP_005219.2:p.Val769_Asp770insAlaSerVal", "", "mp4"),
    ("v5", "EGFR", "H773_V774insH", "", "", "mp5"),
    ("v6", "MET", "EX14 skipping", "", "", "mp6"),
    ("v7", "EGFR", "E746_T751del", "", "", "mp7"),
]
EVIDENCE = [
    ("mp1", "erlotinib", "lung non-small cell carcinoma", "A", "Predictive"),
    ("mp2", "osimertinib", "lung non-small cell carcinoma", "A", "Predictive"),
    ("mp3", "afatinib", "lung non-small cell carcinoma", "B", "Predictive"),
    ("mp4", "alectinib", "lung non-small cell carcinoma", "A", "Predictive"),
    ("mp5", "osimertinib", "lung non-small cell carcinoma", "B", "Predictive"),
    ("mp6", "tepotinib", "lung non-small cell carcinoma", "B", "Predictive"),
    ("mp7", "", "lung non-small cell carcinoma", "C", "Predictive"),
]
ASSERTIONS = [("mp2", "", "", "Tier I - Level A", "Predictive", "", "", "")]


class IntervalParsing(unittest.TestCase):
    def test_del_range(self):
        self.assertEqual(ct.parse_p_interval("ENSP:x:p.Glu746_Ala750del"),
                         ("del", 746, 750))

    def test_del_1letter(self):
        self.assertEqual(ct.parse_p_interval("E746_A750del"), ("del", 746, 750))

    def test_delins(self):
        self.assertEqual(ct.parse_p_interval("p.Val600_Lys601delinsGluAla"),
                         ("delins", 600, 601))

    def test_ins(self):
        self.assertEqual(ct.parse_p_interval("p.Met751_Ile752insArg"),
                         ("ins", 751, 752))

    def test_dup_normalized_to_ins(self):
        self.assertEqual(ct.parse_p_interval("p.His773dup"), ("ins", 773, 773))

    def test_single_residue_del(self):
        self.assertEqual(ct.parse_p_interval("p.Lys7del"), ("del", 7, 7))

    def test_substitution_rejected(self):
        self.assertIsNone(ct.parse_p_interval("p.Thr315Ile"))

    def test_frameshift_rejected(self):
        self.assertIsNone(ct.parse_p_interval("p.Gly746ValfsTer12"))

    def test_nonsense_rejected(self):
        self.assertIsNone(ct.parse_p_interval("p.Glu384Ter"))

    def test_nucleotide_form_rejected(self):
        self.assertIsNone(ct.parse_p_interval("c.2235_2236delGG"))
        self.assertIsNone(ct.parse_p_interval("g.55181319_55181320insGGT"))

    def test_prose_rejected(self):
        self.assertIsNone(ct.parse_p_interval("EX14 skipping"))
        self.assertIsNone(ct.parse_p_interval(""))


class CivicIndex(unittest.TestCase):
    def test_name_interval_key(self):
        self.assertEqual(ct.civic_interval_keys("E746_A750del", "", ""),
                         {("del", 746, 750)})

    def test_p_hgvs_key(self):
        self.assertEqual(ct.civic_interval_keys(
            "V769_D770insASV", "NP_005219.2:p.Val769_Asp770insAlaSerVal", ""),
            {("ins", 769, 770)})

    def test_named_event_yields_nothing(self):
        self.assertEqual(ct.civic_interval_keys("EX14 skipping", "", ""), set())

    def test_vicc_source(self):
        self.assertEqual(ct.civic_interval_keys("", "", "p.Glu746_Ala750del"),
                         {("del", 746, 750)})


class Integration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.tmp.name
        tsv(os.path.join(d, "var.tsv"), VARIANT_COLS,
            [(*v[:5], *v[5:], "", "", "", "", "", "", "") for v in VARIANTS])
        tsv(os.path.join(d, "ev.tsv"), EVIDENCE_COLS, EVIDENCE)
        tsv(os.path.join(d, "as.tsv"), ASSERTION_COLS, ASSERTIONS)

        csq_def = "SYMBOL|Consequence|HGVSp"
        recs = [
            # chrom pos id ref alt -> CSQ, extra INFO ; expected (civic, tier, basis)
            ("chr7", 55174721, ".", "A", "T", "EGFR|inframe_deletion|ENSP00000275493.2:p.Glu746_Ala750del", "", ("E746_A750del", "I", "interval:del:746-750")),
            ("chr7", 55191822, ".", "C", "T", "EGFR|missense_variant|ENSP00000275493.2:p.Leu858Arg", ";CLNSIG=Pathogenic", ("L858R", "I", "protein:EGFR:L858R")),
            ("chr7", 55174715, ".", "AC", "T", "EGFR|inframe_deletion|ENSP00000275493.2:p.Leu747_Pro753delinsSer", "", ("L747_P753delinsS", "I", "interval:delins:747-753")),
            ("chr7", 55181296, ".", "A", "AGGT", "EGFR|inframe_insertion|ENSP00000275493.2:p.Val769_Asp770insAlaSerVal", "", ("V769_D770insASV", "I", "interval:ins:769-770")),
            ("chr7", 55181290, ".", "A", "AGGT", "EGFR|inframe_insertion|ENSP00000275493.2:p.His773dup", "", ("H773_V774insH", "I", "interval:ins:773-774")),
            ("chr7", 55174718, ".", "AGT", "A", "EGFR|inframe_deletion|ENSP00000275493.2:p.Glu749_Ala750del", "", ("", "III", "no_kb_match")),
            ("chr7", 55181378, ".", "A", "ACGG", "MET|inframe_insertion|ENSP00000286626.4:p.Met751_Ile752insArg", "", ("", "III", "no_kb_match")),
            ("chr7", 55249071, ".", "G", "A", "EGFR|missense_variant|ENSP00000275493.2:p.Thr790Met", "", ("", "III", "no_kb_match")),
        ]
        vcf = ["##fileformat=VCFv4.2", "##contig=<ID=chr7>",
               "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: " + csq_def + "\">",
               "##INFO=<ID=AF,Number=A,Type=Float,Description=\"gnomAD AF\">",
               "##INFO=<ID=CLNSIG,Number=.,Type=String,Description=\"ClinVar significance\">",
               "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">",
               "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">",
               "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR"]
        for c, p, i, r, a, csq, extra, _ in recs:
            vcf.append(f"{c}\t{p}\t{i}\t{r}\t{a}\t100\tPASS\tCSQ={csq}{extra}\tGT:AD:DP\t0/1:30,70:100")
        cls.vcf_path = os.path.join(d, "in.vcf")
        with open(cls.vcf_path, "w") as fh:
            fh.write("\n".join(vcf) + "\n")

        cls.out_path = os.path.join(d, "out.tsv")
        import subprocess
        script = os.path.join(os.path.dirname(__file__), "..", "scripts",
                              "clinical_tier.py")
        proc = subprocess.run([sys.executable, script, "--vcf", cls.vcf_path,
                               "--civic-variant-tsv", os.path.join(d, "var.tsv"),
                               "--civic-evidence-tsv", os.path.join(d, "ev.tsv"),
                               "--civic-assertion-tsv", os.path.join(d, "as.tsv"),
                               "--out", cls.out_path],
                              capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError(
                f"clinical_tier.py failed rc={proc.returncode}\n"
                f"stderr:\n{proc.stderr}")
        import csv
        with open(cls.out_path) as fh:
            cls.rows = list(csv.DictReader(fh, delimiter="\t"))
        cls.by_pos = {r["pos"]: r for r in cls.rows}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def _check(self, pos, civic, tier, basis):
        r = self.by_pos[pos]
        self.assertEqual(r["civic_variant"], civic, f"pos {pos}")
        self.assertEqual(r["amp_tier"], tier, f"pos {pos}")
        self.assertEqual(r["tier_basis"], basis, f"pos {pos}")

    def test_egfr_exon19_del_matches(self):
        self._check("55174721", "E746_A750del", "I", "interval:del:746-750")

    def test_substitution_exact_and_assertion_amp(self):
        self._check("55191822", "L858R", "I", "protein:EGFR:L858R")

    def test_delins_matches(self):
        self._check("55174715", "L747_P753delinsS", "I", "interval:delins:747-753")

    def test_insertion_matches(self):
        self._check("55181296", "V769_D770insASV", "I", "interval:ins:769-770")

    def test_dup_query_unifies_with_ins_variant(self):
        self._check("55181290", "H773_V774insH", "I", "interval:ins:773-774")

    def test_unindexed_named_event_no_match(self):
        self._check("55181378", "", "III", "no_kb_match")
        self.assertEqual(self.by_pos["55181378"]["hgvsp"], "Met751_Ile752insArg")

    def test_no_match_still_tier3(self):
        self._check("55249071", "", "III", "no_kb_match")

    def test_edge_grazing_interval_rejected(self):
        # audit M6: query del 749-750 overlaps CIViC 746-750 by only 2/5
        # residues — must NOT inherit the hotspot's tier/therapy mapping
        self._check("55174718", "", "III", "no_kb_match")

    def test_clnsig_scalar_not_charjoined(self):
        # audit M1: pysam returns a scalar str for Number=. String INFO;
        # char-joining it used to corrupt the value and zero the germline screen
        self.assertEqual(self.by_pos["55191822"]["clinvar_sig"], "Pathogenic")


class AuditG4Regression(unittest.TestCase):
    """Regression tests for the G4 scientific-audit findings in clinical_tier."""

    def _run_vcf(self, tmp, vcf_lines, var_rows, ev_rows=(), as_rows=()):
        var_p = os.path.join(tmp, "var.tsv")
        ev_p = os.path.join(tmp, "ev.tsv")
        as_p = os.path.join(tmp, "as.tsv")
        out_p = os.path.join(tmp, "out.tsv")
        tsv(var_p, VARIANT_COLS, var_rows)
        tsv(ev_p, EVIDENCE_COLS, ev_rows)
        tsv(as_p, ASSERTION_COLS, as_rows)
        vcf_p = os.path.join(tmp, "in.vcf")
        header = [
            "##fileformat=VCFv4.2", "##contig=<ID=chr7>",
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: "
            "SYMBOL|Consequence|HGVSp\">",
            "##INFO=<ID=AF,Number=A,Type=Float,Description=\"gnomAD AF\">",
            "##INFO=<ID=CLNSIG,Number=.,Type=String,Description=\"ClinVar\">",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">",
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR",
        ]
        with open(vcf_p, "w") as fh:
            fh.write("\n".join(header) + "\n" + "\n".join(vcf_lines) + "\n")
        proc = subprocess.run(
            [sys.executable,
             os.path.join(os.path.dirname(__file__), "..", "scripts",
                          "clinical_tier.py"),
             "--vcf", vcf_p, "--civic-variant-tsv", var_p,
             "--civic-evidence-tsv", ev_p, "--civic-assertion-tsv", as_p,
             "--out", out_p], capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError(proc.stderr)
        with open(out_p) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def test_frameshift_and_indel_hgvsp_do_not_make_missense_keys(self):
        self.assertEqual(ct.norm_hgvsp_core("ENSP:p.Gly746ValfsTer12"), "")
        self.assertEqual(ct.norm_hgvsp_core("p.Ala56GlyfsTer74"), "")
        self.assertEqual(ct.norm_hgvsp_core("p.Glu746_Ala750del"), "")
        self.assertEqual(ct.norm_hgvsp_core("p.Glu746_Ala750delinsSer"), "")
        self.assertEqual(ct.norm_hgvsp_core("p.Gly12="), "")
        self.assertEqual(ct.norm_hgvsp_core("p.Leu858Arg"), "L858R")
        self.assertEqual(ct.norm_hgvsp_core("p.(Leu858Arg)"), "L858R")
        self.assertEqual(ct.civic_protein_keys(
            "W288C", "NP_002511.1:p.Trp288CysfsTer12"), set())
        self.assertEqual(ct.civic_protein_keys(
            "K159S", "NP_000259.1:p.Lys159Serfs"), set())
        self.assertEqual(ct.civic_protein_keys(
            "L858R", "NP_005219.2:p.Leu858Arg"), {"L858R"})

    def test_frameshift_variant_does_not_inherit_missense_civic(self):
        with tempfile.TemporaryDirectory() as tmp:
            rows = self._run_vcf(
                tmp,
                ["chr7\t55191822\t.\tG\tA\t100\tPASS\t"
                 "CSQ=EGFR|missense_variant|ENSP:p.Leu858Arg\t"
                 "GT:AD:DP\t0/1:30,70:100"],
                [("v1", "EGFR", "L858R", "NP:p.Leu858Arg", "", "mp1",
                  "", "", "", "", "", "", "")],
                [("mp1", "osimertinib", "NSCLC", "A", "Predictive")])
            self.assertEqual(rows[0]["civic_variant"], "L858R")
            # Query a frameshift at the same residue: no missense key match
            rows2 = self._run_vcf(
                tmp,
                ["chr7\t55191822\t.\tG\tA\t100\tPASS\t"
                 "CSQ=EGFR|frameshift_variant|ENSP:p.Leu858ArgfsTer10\t"
                 "GT:AD:DP\t0/1:30,70:100"],
                [("v1", "EGFR", "L858R", "NP:p.Leu858Arg", "", "mp1",
                  "", "", "", "", "", "", "")],
                [("mp1", "osimertinib", "NSCLC", "A", "Predictive")])
            self.assertEqual(rows2[0]["civic_variant"], "")
            self.assertEqual(rows2[0]["tier_basis"], "no_kb_match")

    def test_duplicate_protein_keys_aggregate_order_independently(self):
        with tempfile.TemporaryDirectory() as tmp:
            vrows = [
                ("vA", "EGFR", "L858R", "", "", "mpA", "", "", "", "", "", "", ""),
                ("vB", "EGFR", "L858R", "", "", "mpB", "", "", "", "", "", "", ""),
            ]
            erows = [
                ("mpA", "drugA", "diseaseA", "A", "Predictive"),
                ("mpB", "drugB", "diseaseB", "B", "Predictive"),
            ]
            arows = [("mpA", "", "", "Tier I - Level A", "Predictive", "", "", "")]
            vcf = ["chr7\t55191822\t.\tG\tA\t100\tPASS\t"
                   "CSQ=EGFR|missense_variant|ENSP:p.Leu858Arg\t"
                   "GT:AD:DP\t0/1:30,70:100"]
            out1 = self._run_vcf(tmp, vcf, vrows, erows, arows)
            out2 = self._run_vcf(tmp, vcf, list(reversed(vrows)),
                                 list(reversed(erows)), arows)
            self.assertEqual(out1[0]["civic_therapies"], "drugA;drugB")
            self.assertEqual(out1[0]["civic_therapies"], out2[0]["civic_therapies"])
            self.assertEqual(out1[0]["civic_diseases"], "diseaseA;diseaseB")
            self.assertEqual(out1[0]["amp_tier"], out2[0]["amp_tier"])
            self.assertEqual(out1[0]["civic_variant"], "L858R")
            self.assertEqual(out1[0]["civic_variant_id"], "vA;vB")
            self.assertEqual(out2[0]["civic_variant_id"], "vA;vB")

    def test_benign_tier_iv_before_nontherapeutic_tier_iii_fallback(self):
        with tempfile.TemporaryDirectory() as tmp:
            var_p = os.path.join(tmp, "var.tsv")
            ev_p = os.path.join(tmp, "ev.tsv")
            as_p = os.path.join(tmp, "as.tsv")
            tsv(var_p, VARIANT_COLS, [
                ("v1", "TP53", "R175H", "", "", "mp1", "", "", "", "", "", "", ""),
                ("v2", "EGFR", "L858R", "", "", "mp2", "", "", "", "", "", "", ""),
                ("v3", "NF2", "K159S", "", "", "mp3", "", "", "", "", "", "", ""),
            ])
            tsv(ev_p, EVIDENCE_COLS, [])
            tsv(as_p, ASSERTION_COLS, [
                ("mp1", "", "", "Tier IV", "Prognostic", "", "", ""),
                ("mp2", "", "", "Tier II - Level C", "Predictive", "", "", ""),
                ("mp2", "", "", "Tier IV", "Prognostic", "", "", "Benign"),
                ("mp3", "", "", "", "Prognostic", "", "", "Likely Benign"),
            ])
            variants, by_protein, *_ = ct.load_civic(var_p, ev_p, as_p)
            self.assertEqual(variants["v1"]["amp_tier"], "IV")
            self.assertEqual(variants["v2"]["amp_tier"], "II")
            self.assertTrue(variants["v2"]["benign"])  # marker set, actionable II preserved
            self.assertTrue(variants["v3"]["benign"])
            self.assertEqual(variants["v3"]["amp_tier"], "IV")

    def test_aggregate_union_keeps_clinvar_ids_as_scalar_string(self):
        with tempfile.TemporaryDirectory() as tmp:
            var_p = os.path.join(tmp, "var.tsv")
            ev_p = os.path.join(tmp, "ev.tsv")
            as_p = os.path.join(tmp, "as.tsv")
            tsv(var_p, VARIANT_COLS, [
                ("vA", "EGFR", "L858R", "", "", "mpA", "111", "", "", "", "", "", ""),
                ("vB", "EGFR", "L858R", "", "", "mpB", "222", "", "", "", "", "", ""),
            ])
            tsv(ev_p, EVIDENCE_COLS, [])
            tsv(as_p, ASSERTION_COLS, [])
            variants, by_protein, *_ = ct.load_civic(var_p, ev_p, as_p)
            agg = ct.aggregate_variants(variants, by_protein[("EGFR", "L858R")])
            self.assertEqual(agg["clinvar_ids"], "111;222")
            self.assertNotIn("{", agg["clinvar_ids"])


class MultiallelicRegression(unittest.TestCase):
    """Mutect2 multiallelic records: per-ALT CSQ, AD/AF and tiering rows."""

    VCF_HEADER = [
        "##fileformat=VCFv4.2", "##contig=<ID=chr7>",
        "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: "
        "Allele|SYMBOL|Consequence|HGVSp\">",
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"gnomAD AF\">",
        "##INFO=<ID=CLNSIG,Number=.,Type=String,Description=\"ClinVar\">",
        "##INFO=<ID=CLNDN,Number=.,Type=String,Description=\"ClinVar disease\">",
        "##INFO=<ID=GENEINFO,Number=1,Type=String,Description=\"ClinVar gene\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">",
        "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR",
    ]

    def _run(self, tmp, records, variant_rows=None, evidence_rows=None,
             header_lines=None, script=None):
        var_p = os.path.join(tmp, "var.tsv")
        ev_p = os.path.join(tmp, "ev.tsv")
        as_p = os.path.join(tmp, "as.tsv")
        out_p = os.path.join(tmp, "out.tsv")
        if variant_rows is None:
            variant_rows = [
                ("v1", "EGFR", "L858R", "NP:p.Leu858Arg", "", "mp1",
                 "", "", "", "", "", "", ""),
                # Coordinate-only bridge for ALT T (protein key S768I does not
                # match the CSQ HGVSp Arg175Ter).
                ("v2", "TP53", "S768I", "NP:p.Ser768Ile", "", "mp2",
                 "", "GRCh38", "7", "100", "100", "G", "T"),
            ]
        if evidence_rows is None:
            evidence_rows = [
                ("mp1", "osimertinib", "NSCLC", "A", "Predictive"),
                ("mp2", "drugT", "NSCLC", "C", "Predictive"),
            ]
        tsv(var_p, VARIANT_COLS, variant_rows)
        tsv(ev_p, EVIDENCE_COLS, evidence_rows)
        tsv(as_p, ASSERTION_COLS, [])
        vcf_p = os.path.join(tmp, "in.vcf")
        with open(vcf_p, "w") as fh:
            fh.write("\n".join(header_lines or self.VCF_HEADER) + "\n"
                     + "\n".join(records) + "\n")
        proc = subprocess.run(
            [sys.executable,
             script or os.path.join(os.path.dirname(__file__), "..", "scripts",
                                    "clinical_tier.py"),
             "--vcf", vcf_p, "--civic-variant-tsv", var_p,
             "--civic-evidence-tsv", ev_p, "--civic-assertion-tsv", as_p,
             "--tumor-id", "TUMOR", "--out", out_p],
            capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError(proc.stderr)
        with open(out_p) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def test_multiallelic_per_alt_rows_csq_ad_af_and_tiers(self):
        with tempfile.TemporaryDirectory() as tmp:
            # CSQ entries intentionally reversed vs ALT order (T first, A
            # second): each ALT must take its own Allele's consequence.
            rec = (
                "chr7\t100\t.\tG\tA,T\t100\tPASS\t"
                "CSQ=T|TP53|stop_gained|ENSP:p.Arg175Ter,"
                "A|EGFR|missense_variant|ENSP:p.Leu858Arg;"
                "AF=0.001,0.002\t"
                "GT:AD:DP:AF\t1/2:50,20,30:100:0.20,0.30"
            )
            rows = self._run(tmp, [rec])
            self.assertEqual(len(rows), 2)
            by_alt = {r["alt"]: r for r in rows}
            a, t = by_alt["A"], by_alt["T"]
            self.assertEqual(a["pos"], "100")
            self.assertEqual(a["ref"], "G")
            self.assertEqual(a["gene"], "EGFR")
            self.assertEqual(a["consequence"], "missense_variant")
            self.assertEqual(a["hgvsp"], "L858R")
            self.assertEqual(a["tumor_vaf"], "0.2")
            self.assertEqual(a["gnomad_af"], "0.001")
            self.assertEqual(a["civic_variant"], "L858R")
            self.assertEqual(a["amp_tier"], "I")
            self.assertEqual(a["tier_basis"], "protein:EGFR:L858R")
            self.assertEqual(a["civic_therapies"], "osimertinib")
            self.assertEqual(t["gene"], "TP53")
            self.assertEqual(t["consequence"], "stop_gained")
            self.assertEqual(t["hgvsp"], "R175*")
            self.assertEqual(t["tumor_vaf"], "0.3")
            self.assertEqual(t["gnomad_af"], "0.002")
            self.assertEqual(t["civic_variant"], "S768I")
            self.assertEqual(t["amp_tier"], "II")
            self.assertEqual(t["tier_basis"], "grch38_coord")
            self.assertEqual(t["civic_therapies"], "drugT")

    def test_multiallelic_ad_fallback_vaf_without_format_af(self):
        with tempfile.TemporaryDirectory() as tmp:
            rec = (
                "chr7\t100\t.\tG\tA,T\t100\tPASS\t"
                "CSQ=T|TP53|stop_gained|ENSP:p.Arg175Ter,"
                "A|EGFR|missense_variant|ENSP:p.Leu858Arg;"
                "AF=0.001,0.002\t"
                "GT:AD:DP\t1/2:50,20,30:100"
            )
            rows = self._run(tmp, [rec])
            by_alt = {r["alt"]: r for r in rows}
            self.assertEqual(len(rows), 2)
            self.assertEqual(by_alt["A"]["tumor_vaf"], "0.2")
            self.assertEqual(by_alt["T"]["tumor_vaf"], "0.3")
            # gnomAD INFO AF is still remapped per ALT.
            self.assertEqual(by_alt["A"]["gnomad_af"], "0.001")
            self.assertEqual(by_alt["T"]["gnomad_af"], "0.002")

    CLINVAR_VARIANTS = [
        ("v1", "EGFR", "L858R", "NP:p.Leu858Arg", "", "mp1",
         "16609", "", "", "", "", "", ""),
    ]
    CLINVAR_EVIDENCE = [("mp1", "osimertinib", "NSCLC", "A", "Predictive")]
    RECORD_LEVEL_CLINVAR_REC = (
        "chr7\t200\t16609\tG\tA,T\t100\tPASS\t"
        "CSQ=A|EGFR|missense_variant|ENSP:p.Leu858Arg,"
        "T|TP53|missense_variant|ENSP:p.Arg175Pro;"
        "AF=0.0001,.;CLNSIG=Pathogenic;CLNDN=not_provided;GENEINFO=EGFR:1956\t"
        "GT:AD:DP:AF\t1/2:50,20,30:100:0.20,0.30"
    )

    def _assert_record_level_clinvar_rows(self, rows):
        self.assertEqual(len(rows), 2)
        by_alt = {r["alt"]: r for r in rows}
        a, t = by_alt["A"], by_alt["T"]
        self.assertEqual(a["gene"], "EGFR")
        self.assertEqual(a["hgvsp"], "L858R")
        self.assertEqual(a["tumor_vaf"], "0.2")
        self.assertEqual(a["gnomad_af"], "0.0001")
        self.assertEqual(a["clinvar_id"], "")
        self.assertEqual(a["clinvar_sig"], "")
        self.assertEqual(a["civic_variant"], "L858R")
        self.assertEqual(a["amp_tier"], "I")
        self.assertEqual(a["civic_therapies"], "osimertinib")
        self.assertEqual(a["tier_basis"], "protein:EGFR:L858R")
        self.assertEqual(t["gene"], "TP53")
        self.assertEqual(t["hgvsp"], "R175P")
        self.assertEqual(t["tumor_vaf"], "0.3")
        self.assertEqual(t["gnomad_af"], "")
        self.assertEqual(t["clinvar_id"], "")
        self.assertEqual(t["clinvar_sig"], "")
        self.assertEqual(t["civic_variant"], "")
        self.assertEqual(t["civic_variant_id"], "")
        self.assertEqual(t["amp_tier"], "III")
        self.assertEqual(t["civic_therapies"], "")
        self.assertEqual(t["tier_basis"], "no_kb_match")

    def _interpret_detail(self, tmp, snv_path):
        cnv_p = os.path.join(tmp, "cnv.tsv")
        sv_p = os.path.join(tmp, "sv.tsv")
        tmb_p = os.path.join(tmp, "tmb.tsv")
        bm_p = os.path.join(tmp, "bm.tsv")
        th_p = os.path.join(tmp, "th.tsv")
        tsv(cnv_p, ["gene", "call", "segment_log2", "segment_cn", "segment",
                    "ecDNA_evidence", "disease_context", "therapy_context",
                    "amp_tier"], [])
        tsv(sv_p, ["fusion_candidate", "gene_5_call", "gene_3_call",
                   "breakpoint1", "breakpoint2", "scoring"], [])
        tsv(tmb_p, ["pair_id", "coding_mb", "tmb_mut_per_mb",
                    "all_somatic_mut_per_mb"], [["T1", "30", "1.0", "1.0"]])
        nmpa = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "resources", "clinical", "nmpa_oncology_approvals.tsv")
        proc = subprocess.run(
            [sys.executable,
             os.path.join(os.path.dirname(__file__), "..", "scripts",
                          "clinical_interpret.py"),
             "--patient", "T1", "--snv-evidence", snv_path,
             "--cnv-evidence", cnv_p, "--sv-evidence", sv_p, "--tmb", tmb_p,
             "--nmpa", nmpa, "--cohort-mode", "paired",
             "--out-biomarkers", bm_p, "--out-therapies", th_p],
            capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError(proc.stderr)
        with open(bm_p) as fh:
            bm = list(csv.DictReader(fh, delimiter="\t"))
        return [b for b in bm if b["class"] == "TMB"][0]["detail"]

    def test_multiallelic_record_level_clinvar_not_attributed(self):
        with tempfile.TemporaryDirectory() as tmp:
            rows = self._run(
                tmp, [self.RECORD_LEVEL_CLINVAR_REC],
                variant_rows=self.CLINVAR_VARIANTS,
                evidence_rows=self.CLINVAR_EVIDENCE,
            )
            self._assert_record_level_clinvar_rows(rows)
            detail = self._interpret_detail(tmp, os.path.join(tmp, "out.tsv"))
            self.assertIn(
                "germline screen: 0 pathogenic + 0 likely pathogenic + "
                "0 conflicting (excluded) ClinVar significance + "
                "0 gnomAD_AF>0.001 of 2 coding rows",
                detail,
            )

    def _clnsig_header(self, number):
        return [
            h if not h.startswith("##INFO=<ID=CLNSIG")
            else f'##INFO=<ID=CLNSIG,Number={number},Type=String,Description="ClinVar per allele">'
            for h in self.VCF_HEADER
        ]

    def _single_alt_clinvar_rec(self, clnsig):
        return (
            "chr7\t200\t16609\tG\tA\t100\tPASS\t"
            "CSQ=A|EGFR|missense_variant|ENSP:p.Leu858Arg;"
            f"AF=0.0001;CLNSIG={clnsig}\t"
            "GT:AD:DP:AF\t0/1:70,30:100:0.30"
        )

    def test_multiallelic_allele_specific_clnsig_supported(self):
        header = self._clnsig_header("A")
        base = (
            "chr7\t200\t16609\tG\tA,T\t100\tPASS\t"
            "CSQ=A|EGFR|missense_variant|ENSP:p.Leu858Arg,"
            "T|TP53|missense_variant|ENSP:p.Arg175Pro;"
            "AF=0.0001,0.0002;CLNSIG={clnsig}\t"
            "GT:AD:DP:AF\t1/2:50,20,30:100:0.20,0.30"
        )
        for clnsig, expected_a, expected_t in (
            ("Pathogenic,.", "Pathogenic", ""),
            (".,Pathogenic", "", "Pathogenic"),
        ):
            with self.subTest(clnsig=clnsig), tempfile.TemporaryDirectory() as tmp:
                rec = base.format(clnsig=clnsig)
                rows = self._run(
                    tmp, [rec], variant_rows=self.CLINVAR_VARIANTS,
                    evidence_rows=self.CLINVAR_EVIDENCE, header_lines=header,
                )
                self.assertEqual(len(rows), 2)
                by_alt = {r["alt"]: r for r in rows}
                a, t = by_alt["A"], by_alt["T"]
                # Record-level ID is still not attributed to either ALT.
                self.assertEqual(a["clinvar_id"], "")
                self.assertEqual(t["clinvar_id"], "")
                self.assertEqual(a["clinvar_sig"], expected_a)
                self.assertEqual(t["clinvar_sig"], expected_t)
                # Only the EGFR L858R ALT matches CIViC; TP53 R175P never
                # inherits it via the shared record ID.
                self.assertEqual(a["civic_variant"], "L858R")
                self.assertEqual(a["amp_tier"], "I")
                self.assertEqual(a["tier_basis"], "protein:EGFR:L858R")
                self.assertEqual(a["civic_therapies"], "osimertinib")
                self.assertEqual(t["civic_variant"], "")
                self.assertEqual(t["amp_tier"], "III")
                self.assertEqual(t["tier_basis"], "no_kb_match")
                self.assertEqual(t["civic_therapies"], "")
                self.assertEqual(a["gnomad_af"], "0.0001")
                self.assertEqual(t["gnomad_af"], "0.0002")

    def test_multiallelic_number_r_clnsig_supported(self):
        header = self._clnsig_header("R")
        base = (
            "chr7\t200\t16609\tG\tA,T\t100\tPASS\t"
            "CSQ=A|EGFR|missense_variant|ENSP:p.Leu858Arg,"
            "T|TP53|missense_variant|ENSP:p.Arg175Pro;"
            "AF=0.0001,0.0002;CLNSIG={clnsig}\t"
            "GT:AD:DP:AF\t1/2:50,20,30:100:0.20,0.30"
        )
        for clnsig, expected_a, expected_t in (
            (".,Pathogenic,Likely_pathogenic", "Pathogenic", "Likely_pathogenic"),
            ("Pathogenic,.,Benign", "", "Benign"),
            # Number=R on 2 ALTs needs REF + 2 ALTs = 3 values: fail closed.
            (".,Pathogenic", "", ""),
            ("Pathogenic,.,", "", ""),
        ):
            with self.subTest(clnsig=clnsig), tempfile.TemporaryDirectory() as tmp:
                rows = self._run(
                    tmp, [base.format(clnsig=clnsig)],
                    variant_rows=self.CLINVAR_VARIANTS,
                    evidence_rows=self.CLINVAR_EVIDENCE, header_lines=header,
                )
                self.assertEqual(len(rows), 2)
                by_alt = {r["alt"]: r for r in rows}
                a, t = by_alt["A"], by_alt["T"]
                self.assertEqual(a["clinvar_id"], "")
                self.assertEqual(t["clinvar_id"], "")
                self.assertEqual(a["clinvar_sig"], expected_a)
                self.assertEqual(t["clinvar_sig"], expected_t)
                self.assertEqual(a["civic_variant"], "L858R")
                self.assertEqual(a["amp_tier"], "I")
                self.assertEqual(t["civic_variant"], "")
                self.assertEqual(t["amp_tier"], "III")

    def test_single_alt_vector_clnsig_supported(self):
        zero_screen = (
            "germline screen: 0 pathogenic + 0 likely pathogenic + "
            "0 conflicting (excluded) ClinVar significance + "
            "0 gnomAD_AF>0.001 of 1 coding rows"
        )
        one_screen = (
            "germline screen: 1 pathogenic + 0 likely pathogenic + "
            "0 conflicting (excluded) ClinVar significance + "
            "0 gnomAD_AF>0.001 of 1 coding rows"
        )
        cases = [
            # Number=R carries (REF, ALT); only the ALT value may be used.
            ("R", ".,Pathogenic", "Pathogenic", one_screen),
            ("R", "Pathogenic,.", "", zero_screen),
            ("R", "Pathogenic,Benign", "Benign", zero_screen),
            ("R", "Pathogenic", "", zero_screen),       # needs 2 values
            ("A", "Pathogenic", "Pathogenic", one_screen),
            ("A", ".,Pathogenic", "", zero_screen),     # len 2 != 1 ALT
            ("A", "Pathogenic,Benign", "", zero_screen),
            ("A", ".", "", zero_screen),
        ]
        for number, clnsig, expected_sig, expected_screen in cases:
            with self.subTest(number=number, clnsig=clnsig), \
                    tempfile.TemporaryDirectory() as tmp:
                rows = self._run(
                    tmp, [self._single_alt_clinvar_rec(clnsig)],
                    variant_rows=self.CLINVAR_VARIANTS,
                    evidence_rows=self.CLINVAR_EVIDENCE,
                    header_lines=self._clnsig_header(number),
                )
                self.assertEqual(len(rows), 1)
                row = rows[0]
                self.assertEqual(row["clinvar_sig"], expected_sig)
                self.assertEqual(row["civic_variant"], "L858R")
                self.assertEqual(row["amp_tier"], "I")
                self.assertEqual(row["tier_basis"], "protein:EGFR:L858R")
                detail = self._interpret_detail(tmp, os.path.join(tmp, "out.tsv"))
                self.assertIn(expected_screen, detail)

    def test_single_alt_clinvar_record_keeps_legacy_attribution(self):
        rec = (
            "chr7\t200\t16609\tG\tA\t100\tPASS\t"
            "CSQ=A|EGFR|missense_variant|ENSP:p.Leu858Arg;"
            "AF=0.0001;CLNSIG=Pathogenic;CLNDN=not_provided;GENEINFO=EGFR:1956\t"
            "GT:AD:DP:AF\t0/1:70,30:100:0.30"
        )
        with tempfile.TemporaryDirectory() as tmp:
            rows = self._run(
                tmp, [rec], variant_rows=self.CLINVAR_VARIANTS,
                evidence_rows=self.CLINVAR_EVIDENCE,
            )
            self.assertEqual(len(rows), 1)
            r = rows[0]
            self.assertEqual(r["clinvar_id"], "16609")
            self.assertEqual(r["clinvar_sig"], "Pathogenic")
            self.assertEqual(r["civic_variant"], "L858R")
            self.assertEqual(r["amp_tier"], "I")
            self.assertEqual(r["tier_basis"], "protein:EGFR:L858R")
            detail = self._interpret_detail(tmp, os.path.join(tmp, "out.tsv"))
            self.assertIn(
                "germline screen: 1 pathogenic + 0 likely pathogenic + "
                "0 conflicting (excluded) ClinVar significance + "
                "0 gnomAD_AF>0.001 of 1 coding rows",
                detail,
            )

    def test_clinvar_helpers_fail_closed(self):
        rec = types.SimpleNamespace(id="16609", info={"CLNSIG": ("Pathogenic", "Benign")})
        self.assertEqual(ct.clinvar_id_for_alt(rec, 1), "16609")
        self.assertEqual(ct.clinvar_id_for_alt(rec, 2), "")
        # Multi-ALT record-level non-vector fails closed.
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 0, 2, "."), "")
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 0, 2, "1"), "")
        # Multi-ALT Number=A exact mapping.
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 0, 2, "A"), "Pathogenic")
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 1, 2, "A"), "Benign")
        # Multi-ALT Number=R exact mapping (REF + 2 ALTs = 3 values).
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 1, 2, "R"), "")
        multi_r = types.SimpleNamespace(
            id="16609", info={"CLNSIG": ("Pathogenic", ".", "Benign")})
        self.assertEqual(ct.clinvar_sig_for_alt(multi_r, 0, 2, "R"), "")
        self.assertEqual(ct.clinvar_sig_for_alt(multi_r, 1, 2, "R"), "Benign")
        # Single-ALT explicit vectors: REF/missing never attributed to ALT.
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 0, 1, "A"), "")  # len 2 != 1
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 0, 1, "R"), "Benign")  # (REF, ALT)
        single_r = types.SimpleNamespace(
            id="16609", info={"CLNSIG": (".", "Pathogenic")})
        self.assertEqual(ct.clinvar_sig_for_alt(single_r, 0, 1, "R"), "Pathogenic")
        single_r_missing = types.SimpleNamespace(
            id="16609", info={"CLNSIG": ("Pathogenic", ".")})
        self.assertEqual(ct.clinvar_sig_for_alt(single_r_missing, 0, 1, "R"), "")
        # Single-ALT non-vector keeps legacy record-level join.
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 0, 1, "."), "Pathogenic;Benign")
        self.assertEqual(ct.clinvar_sig_for_alt(rec, 0, 1, "1"), "Pathogenic;Benign")
        scalar = types.SimpleNamespace(id=None, info={"CLNSIG": "Pathogenic"})
        self.assertEqual(ct.clinvar_sig_for_alt(scalar, 0, 1, "."), "Pathogenic")
        self.assertEqual(ct.clinvar_sig_for_alt(scalar, 0, 1, "A"), "Pathogenic")
        self.assertEqual(ct.clinvar_sig_for_alt(scalar, 0, 2, "A"), "")

    def test_multiallelic_clinvar_mutation_self_test(self):
        script = Path(__file__).resolve().parents[1] / "scripts" / "clinical_tier.py"
        source = script.read_text()
        mutated = source.replace(
            '    if n_alts != 1 or not rec.id:\n'
            '        return ""\n'
            '    return str(rec.id)',
            '    if not rec.id:\n'
            '        return ""\n'
            '    return str(rec.id)',
            1,
        )
        self.assertNotEqual(mutated, source, "ID fail-closed mutation anchor missing")
        old_sig = (
            '    elif n_alts == 1:\n'
            '        # pysam returns a scalar str for Number=1 String INFO and a tuple for\n'
            "        # Number=.; join tuples with ';' rather than iterating characters\n"
            '        # ("Pathogenic" -> "P;a;t;h;o;g;e;n;i;c", audit M1).\n'
            '        if isinstance(raw, str):\n'
            '            return raw\n'
            '        return ";".join(raw) if raw else ""\n'
            '    else:\n'
            '        return ""\n'
        )
        new_sig = (
            '    else:\n'
            '        # pysam returns a scalar str for Number=1 String INFO and a tuple for\n'
            "        # Number=.; join tuples with ';' rather than iterating characters\n"
            '        # ("Pathogenic" -> "P;a;t;h;o;g;e;n;i;c", audit M1).\n'
            '        if isinstance(raw, str):\n'
            '            return raw\n'
            '        return ";".join(raw) if raw else ""\n'
        )
        before_sig = mutated
        mutated = mutated.replace(old_sig, new_sig, 1)
        self.assertNotEqual(mutated, before_sig, "CLNSIG fail-closed mutation anchor missing")
        with tempfile.TemporaryDirectory() as tmp:
            mut_dir = os.path.join(tmp, "mut")
            os.makedirs(mut_dir)
            mut_script = os.path.join(mut_dir, "clinical_tier.py")
            with open(mut_script, "w") as fh:
                fh.write(mutated)
            rows = self._run(
                tmp, [self.RECORD_LEVEL_CLINVAR_REC],
                variant_rows=self.CLINVAR_VARIANTS,
                evidence_rows=self.CLINVAR_EVIDENCE,
                script=mut_script,
            )
            with self.assertRaises(AssertionError):
                self._assert_record_level_clinvar_rows(rows)
            t = next(r for r in rows if r["alt"] == "T")
            self.assertEqual(t["clinvar_id"], "16609")
            self.assertEqual(t["clinvar_sig"], "Pathogenic")
            self.assertEqual(t["civic_variant"], "L858R")
            self.assertEqual(t["amp_tier"], "I")
            self.assertEqual(t["tier_basis"], "clinvar:16609")

    def test_single_alt_vector_clnsig_mutation_self_test(self):
        script = Path(__file__).resolve().parents[1] / "scripts" / "clinical_tier.py"
        source = script.read_text()
        anchor = '    number = str(info_number or "").upper()\n'
        early_legacy = (
            '    if n_alts == 1:\n'
            '        if isinstance(raw, str):\n'
            '            return raw\n'
            '        return ";".join(raw) if raw else ""\n'
        )
        mutated = source.replace(anchor, early_legacy + anchor, 1)
        self.assertNotEqual(mutated, source, "single-ALT vector mutation anchor missing")
        with tempfile.TemporaryDirectory() as tmp:
            mut_dir = os.path.join(tmp, "mut")
            os.makedirs(mut_dir)
            mut_script = os.path.join(mut_dir, "clinical_tier.py")
            with open(mut_script, "w") as fh:
                fh.write(mutated)
            for clnsig, wrong_sig, expected_sig in (
                ("Pathogenic,Benign", "Pathogenic;Benign", "Benign"),
                ("Pathogenic,.", "Pathogenic;.", ""),
            ):
                with self.subTest(clnsig=clnsig), \
                        tempfile.TemporaryDirectory() as run_tmp:
                    rows = self._run(
                        run_tmp, [self._single_alt_clinvar_rec(clnsig)],
                        variant_rows=self.CLINVAR_VARIANTS,
                        evidence_rows=self.CLINVAR_EVIDENCE,
                        header_lines=self._clnsig_header("R"),
                        script=mut_script,
                    )
                    self.assertEqual(len(rows), 1)
                    row = rows[0]
                    # Old precedence: single-ALT legacy join returns REF+ALT
                    # or a missing entry and falsely counts pathogenic.
                    self.assertEqual(row["clinvar_sig"], wrong_sig)
                    detail = self._interpret_detail(
                        run_tmp, os.path.join(run_tmp, "out.tsv"))
                    self.assertIn("germline screen: 1 pathogenic", detail)
                    with self.assertRaises(AssertionError):
                        self.assertEqual(row["clinvar_sig"], expected_sig)
                    with self.assertRaises(AssertionError):
                        self.assertIn("germline screen: 0 pathogenic", detail)

    def test_helpers_alt_selection_and_number_a_remapping(self):
        raw = ("T|TP53|stop_gained|ENSP:p.Arg175Ter,"
               "A|EGFR|missense_variant|ENSP:p.Leu858Arg")
        fields = ["Allele", "SYMBOL", "Consequence", "HGVSp"]
        alts = ["A", "T"]
        self.assertEqual(ct.csq_pick(raw, fields, alt="A", alt_index=0, alts=alts)["SYMBOL"], "EGFR")
        self.assertEqual(ct.csq_pick(raw, fields, alt="T", alt_index=1, alts=alts)["SYMBOL"], "TP53")
        self.assertIsNone(ct.csq_pick(raw, fields, alt="C", alt_index=0, alts=["A", "C"]))
        self.assertEqual(ct.csq_pick(raw, fields, alt="unmatched", alt_index=0, alts=["unmatched"])["SYMBOL"], "TP53")
        self.assertEqual(ct.allele_value((0.2, 0.3), 1, 2), 0.3)
        self.assertIsNone(ct.allele_value((0.2,), 1, 2))
        self.assertEqual(ct.allele_value(0.5, 0, 1), 0.5)
        self.assertEqual(ct.ad_vaf((50, 20, 30), 0, 2), 0.2)
        self.assertEqual(ct.ad_vaf((50, 20, 30), 1, 2), 0.3)
        self.assertIsNone(ct.ad_vaf((50, 30), 1, 2))


if __name__ == "__main__":
    unittest.main(verbosity=2)
