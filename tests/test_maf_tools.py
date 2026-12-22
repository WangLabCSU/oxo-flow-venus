#!/usr/bin/env python3
"""Offline tests for the MAF-domain tools (issue #33 N9).

Covers vcf2maf_light (CSQ header parsing, indel anchor trimming and MAF
coordinates, classification incl. frameshift by type, sample-column
resolution, ref==alt skip) and tmb_from_maf (dedupe key, coding vs total
denominators, BED merging, gzip input, malformed-row skip).

Run: python3 tests/test_maf_tools.py   (stdlib only)
"""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import tmb_from_maf  # noqa: E402
import vcf2maf_light as v2m  # noqa: E402

# vep-rs style CSQ header (Format: inside Description)
CSQ_HEADER = (
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations'
    ' from Ensembl VEP. Format: Allele|Consequence|SYMBOL|Feature|HGVSc|'
    'HGVSp">\n')
CHROM_LINE = (
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n")


def write_vcf(path, body, gz=False):
    text = CSQ_HEADER + CHROM_LINE + body
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        with open(path, "w") as fh:
            fh.write(text)


def run_vcf2maf(tmp, body, gz=False, tumor="TUMOR", normal="NORMAL"):
    vcf = os.path.join(tmp, "in.vcf.gz" if gz else "in.vcf")
    write_vcf(vcf, body, gz=gz)
    out = os.path.join(tmp, "out.maf")
    proc = subprocess.run(
        [sys.executable, os.path.join(REPO, "scripts", "vcf2maf_light.py"),
         "--vcf", vcf, "--tumor-id", tumor, "--normal-id", normal,
         "--output", out],
        capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    with open(out) as fh:
        lines = fh.read().splitlines()
    header = lines[2].split("\t")
    rows = [dict(zip(header, ln.split("\t"))) for ln in lines[3:]]
    return rows, proc


class Vcf2mafHelpers(unittest.TestCase):
    def test_csq_format_header_variants(self):
        f1 = v2m.parse_csq_format(
            '##INFO=<ID=CSQ,Type=String,Description="x. Format: A|B|C">')
        self.assertEqual(f1, ["A", "B", "C"])
        f2 = v2m.parse_csq_format(
            '##INFO=<ID=CSQ,Number=.,Type=String,Format=A|B|C">')
        self.assertEqual(f2, ["A", "B", "C"])
        self.assertEqual(v2m.parse_csq_format("##INFO=<ID=DP>"), [])

    def test_trim_alleles_and_types(self):
        # 100 AGT->A (deletion): trim common suffix G? no — suffix 'T' vs 'A'
        # differ, so prefix trim: A|AGT -> GT vs '' with prefix 1
        ref, alt, prefix = v2m.trim_alleles("A", "AGT")
        self.assertEqual((ref, alt, prefix), ("", "GT", 1))
        # 100 AGT->A the other order
        ref, alt, prefix = v2m.trim_alleles("AGT", "A")
        self.assertEqual((ref, alt, prefix), ("GT", "", 1))
        self.assertEqual(v2m.variant_type("GT", ""), "DEL")
        self.assertEqual(v2m.variant_type("", "GT"), "INS")
        self.assertEqual(v2m.variant_type("A", "T"), "SNP")
        self.assertEqual(v2m.variant_type("AT", "GC"), "DNP")
        self.assertEqual(v2m.variant_type("ATG", "CCA"), "TNP")
        self.assertEqual(v2m.variant_type("ATGC", "GGGG"), "ONP")

    def test_classify_frameshift_by_type(self):
        self.assertEqual(v2m.classify("frameshift_variant", "DEL", "GT", ""),
                         "Frame_Shift_Del")
        self.assertEqual(v2m.classify("frameshift_variant", "INS", "", "GT"),
                         "Frame_Shift_Ins")
        # compound terms resolve to the first classed term
        self.assertEqual(
            v2m.classify("frameshift_variant&splice_region_variant", "DEL",
                         "GT", ""),
            "Frame_Shift_Del")
        self.assertEqual(v2m.classify("missense_variant", "SNP", "A", "T"),
                         "Missense_Mutation")
        self.assertEqual(v2m.classify("intergenic_variant", "SNP", "A", "T"),
                         "IGR")
        self.assertEqual(v2m.classify("totally_unknown_term", "SNP", "A", "T"),
                         "Targeted_Region")
        self.assertEqual(v2m.classify("", "SNP", "A", "T"), "IGR")

    def test_resolve_sample_columns(self):
        # tumor/normal resolved BY NAME, not position
        self.assertEqual(
            v2m.resolve_sample_columns(["NORMAL", "TUMOR"], "TUMOR", "NORMAL"),
            (1, 0))
        self.assertEqual(
            v2m.resolve_sample_columns(["TUMOR", "NORMAL"], "TUMOR", "NORMAL"),
            (0, 1))
        # tumor-only: one column, normal -1
        self.assertEqual(
            v2m.resolve_sample_columns(["TUMOR"], "TUMOR", ""), (0, -1))
        # multi-sample mismatch must fail closed, never guess (1, 0)
        with self.assertRaises(ValueError):
            v2m.resolve_sample_columns(["N", "T"], "NORMAL", "TUMOR")
        with self.assertRaises(ValueError):
            v2m.resolve_sample_columns(["S1", "S2"], "TUMOR", "")


class Vcf2mafEndToEnd(unittest.TestCase):
    def test_snp_row_schema_and_vaf(self):
        with tempfile.TemporaryDirectory() as tmp:
            body = (
                "7\t55191822\trs123\tG\tA\t.\tPASS\t"
                "CSQ=A|missense_variant|EGFR|ENST1|c.12A>C|p.T4A;"
                "DP=100;AD=70,30\tGT:DP:AD\t"
                "0/1:100:70,30\t0/1:100:70,30\n")
            rows, proc = run_vcf2maf(tmp, body)
            self.assertEqual(len(rows), 1)
            r = rows[0]
            self.assertEqual(r["Hugo_Symbol"], "EGFR")
            self.assertEqual(r["Chromosome"], "7")
            self.assertEqual(r["Start_Position"], "55191822")
            self.assertEqual(r["End_Position"], "55191822")
            self.assertEqual(r["Reference_Allele"], "G")
            self.assertEqual(r["Tumor_Seq_Allele1"], "G")
            self.assertEqual(r["Tumor_Seq_Allele2"], "A")
            self.assertEqual(r["Variant_Classification"], "Missense_Mutation")
            self.assertEqual(r["Variant_Type"], "SNP")
            self.assertEqual(r["Tumor_Sample_Barcode"], "TUMOR")
            self.assertEqual(r["Matched_Norm_Sample_Barcode"], "NORMAL")
            self.assertEqual(r["dbSNP_RS"], "rs123")
            self.assertEqual(r["t_depth"], "100")
            self.assertEqual(r["t_ref_count"], "70")
            self.assertEqual(r["t_alt_count"], "30")
            self.assertEqual(r["t_vaf"], "0.3000")
            self.assertEqual(r["HGVSc"], "c.12A>C")
            self.assertEqual(r["HGVSp"], "p.T4A")
            self.assertEqual(r["Transcript_ID"], "ENST1")

    def test_sample_id_mismatch_cli_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = os.path.join(tmp, "in.vcf")
            write_vcf(vcf, "7\t100\t.\tA\tG\t.\tPASS\t"
                           "CSQ=A|missense_variant|EGFR|ENST1|c.1A>G|p.T1A\t"
                           "GT:DP:AD\t0/1:10:5,5\t0/1:10:5,5\n")
            out = os.path.join(tmp, "out.maf")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "vcf2maf_light.py"),
                 "--vcf", vcf, "--tumor-id", "TUMOR_X",
                 "--normal-id", "NORMAL_X", "--output", out],
                capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("refusing to guess", proc.stderr)
            self.assertFalse(os.path.exists(out))

    def test_deletion_coordinates_and_indel_padding(self):
        with tempfile.TemporaryDirectory() as tmp:
            # VCF del at 100: REF=AGT ALT=A -> MAF Start=101 End=102, GT vs -
            body = (
                "1\t100\t.\tAGT\tA\t.\tPASS\tCSQ=A|frameshift_variant|KRAS|"
                "ENST2|c.1del|p.R2fs;DP=50;AD=30,20\tGT:DP:AD\t"
                "0/1:50:30,20\t0/1:50:30,20\n")
            rows, _ = run_vcf2maf(tmp, body)
            r = rows[0]
            self.assertEqual(r["Start_Position"], "101")
            self.assertEqual(r["End_Position"], "102")
            self.assertEqual(r["Reference_Allele"], "GT")
            self.assertEqual(r["Tumor_Seq_Allele2"], "-")
            self.assertEqual(r["Variant_Type"], "DEL")
            self.assertEqual(r["Variant_Classification"], "Frame_Shift_Del")

    def test_insertion_and_gz_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            # VCF ins at 100: A -> AGT -> MAF Start=End=101, - vs GT
            body = (
                "2\t100\t.\tA\tAGT\t.\tPASS\tCSQ=G|frameshift_variant|MET|"
                "ENST3|c.1ins|p.V2insI;DP=40;AD=20,20\tGT:DP:AD\t"
                "0/1:40:20,20\t0/1:40:20,20\n")
            rows, proc = run_vcf2maf(tmp, body, gz=True)
            self.assertIn("wrote 1 variants", proc.stderr)
            r = rows[0]
            self.assertEqual(r["Start_Position"], "101")
            self.assertEqual(r["End_Position"], "101")
            self.assertEqual(r["Reference_Allele"], "-")
            self.assertEqual(r["Tumor_Seq_Allele2"], "GT")
            self.assertEqual(r["Variant_Classification"], "Frame_Shift_Ins")

    def test_ref_equals_alt_skipped(self):
        with tempfile.TemporaryDirectory() as tmp:
            body = ("1\t100\t.\tA\tA\t.\tPASS\t;\tGT:DP:AD\t0/1:10:5,5\n")
            rows, proc = run_vcf2maf(tmp, body)
            self.assertEqual(rows, [])
            self.assertIn("wrote 0 variants", proc.stderr)

    def test_multiallelic_snv_splits_per_alt_csq_and_ad(self):
        # Mutect2 keeps two ALT alleles in one record; the MAF must carry two
        # rows with the CSQ matched by Allele and AD/DP remapped per allele.
        with tempfile.TemporaryDirectory() as tmp:
            body = (
                "chr1\t100\trs55\tA\tG,T\t.\tPASS\t"
                "CSQ=T|stop_gained|GENE1|ENST1|c.2A>T|p.K2*,"
                "G|missense_variant|GENE1|ENST1|c.1A>G|p.M1V\t"
                "GT:DP:AD\t0/1:120:110,5,5\t1/2:100:60,25,15\n")
            rows, proc = run_vcf2maf(tmp, body)
            self.assertEqual(len(rows), 2)
            self.assertIn("wrote 2 variants", proc.stderr)
            g, t = rows
            # ALT G: missense (second CSQ entry matched by Allele, not first)
            self.assertEqual(g["Tumor_Seq_Allele2"], "G")
            self.assertEqual(g["Reference_Allele"], "A")
            self.assertEqual(g["Variant_Type"], "SNP")
            self.assertEqual(g["Hugo_Symbol"], "GENE1")
            self.assertEqual(g["Variant_Classification"], "Missense_Mutation")
            self.assertEqual(g["HGVSc"], "c.1A>G")
            self.assertEqual(g["HGVSp"], "p.M1V")
            self.assertEqual(g["t_depth"], "100")
            self.assertEqual(g["t_ref_count"], "60")
            self.assertEqual(g["t_alt_count"], "25")
            self.assertEqual(g["t_vaf"], "0.2500")
            self.assertEqual(g["n_ref_count"], "110")
            self.assertEqual(g["n_alt_count"], "5")
            # ALT T: stop_gained with its own AD slot/VAF (not the first CSQ)
            self.assertEqual(t["Tumor_Seq_Allele2"], "T")
            self.assertEqual(t["Variant_Classification"], "Nonsense_Mutation")
            self.assertEqual(t["HGVSc"], "c.2A>T")
            self.assertEqual(t["HGVSp"], "p.K2*")
            self.assertEqual(t["t_ref_count"], "60")
            self.assertEqual(t["t_alt_count"], "15")
            self.assertEqual(t["t_vaf"], "0.1500")
            self.assertEqual(t["n_alt_count"], "5")

    def test_multiallelic_snv_plus_indel_reversed_csq_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            body = (
                "chr2\t200\t.\tA\tG,ATG\t.\tPASS\t"
                "CSQ=ATG|frameshift_variant|INSGENE|ENST2|c.2_4insTG|p.L2ins,"
                "G|missense_variant|SNPGENE|ENST1|c.1A>G|p.M1V\t"
                "GT:DP:AD\t0/0:90:80,10,0\t1/2:100:50,20,30\n")
            rows, proc = run_vcf2maf(tmp, body)
            self.assertEqual(len(rows), 2)
            snp, ins = rows
            self.assertEqual(snp["Tumor_Seq_Allele2"], "G")
            self.assertEqual(snp["Variant_Type"], "SNP")
            self.assertEqual(snp["Variant_Classification"], "Missense_Mutation")
            self.assertEqual(snp["Hugo_Symbol"], "SNPGENE")
            self.assertEqual(snp["Start_Position"], "200")
            self.assertEqual(snp["t_alt_count"], "20")
            self.assertEqual(snp["t_vaf"], "0.2000")
            self.assertEqual(ins["Tumor_Seq_Allele2"], "TG")
            self.assertEqual(ins["Reference_Allele"], "-")
            self.assertEqual(ins["Variant_Type"], "INS")
            self.assertEqual(ins["Variant_Classification"], "Frame_Shift_Ins")
            self.assertEqual(ins["Hugo_Symbol"], "INSGENE")
            self.assertEqual(ins["Start_Position"], "201")
            self.assertEqual(ins["End_Position"], "201")
            self.assertEqual(ins["t_alt_count"], "30")
            self.assertEqual(ins["t_vaf"], "0.3000")

    def test_select_csq_and_ad_helpers(self):
        entries = [
            {"Allele": "T", "SYMBOL": "Tgene"},
            {"Allele": "G", "SYMBOL": "Ggene"},
        ]
        self.assertEqual(
            v2m.select_csq_for_alt(entries, "G", 0, ["G", "T"])["SYMBOL"], "Ggene")
        self.assertEqual(
            v2m.select_csq_for_alt(entries, "A", 1, ["G", "A"]), {})
        # single ALT keeps the legacy first-entry fallback
        self.assertEqual(
            v2m.select_csq_for_alt(entries, "XYZ", 0, ["XYZ"])["SYMBOL"], "Tgene")
        # no Allele subfield + matching counts -> positional
        no_allele = [{"SYMBOL": "G0"}, {"SYMBOL": "T1"}]
        self.assertEqual(
            v2m.select_csq_for_alt(no_allele, "T", 1, ["G", "T"])["SYMBOL"], "T1")
        # multiallelic AD remap; short AD is refused instead of misread
        self.assertEqual(v2m.ad_of({"AD": "60,25,15"}, 1, 2), ("60", "15"))
        self.assertEqual(v2m.ad_of({"AD": "70,30"}, 1, 2), ("", ""))


class TmbHelpers(unittest.TestCase):
    def test_merge_bed_overlaps_and_bookends(self):
        with tempfile.TemporaryDirectory() as tmp:
            bed = os.path.join(tmp, "t.bed")
            with open(bed, "w") as fh:
                # chr1: [100,200) + [150,250) + bookend [250,300) -> 200
                # chr2: [0,100); the degenerate [500,500) is excluded from both
                fh.write("chr1\t100\t200\n"
                         "chr1\t150\t250\n"
                         "chr1\t250\t300\n"
                         "chr2\t0\t100\n"
                         "chr2\t500\t500\n")
            merged, raw = tmb_from_maf.merge_bed(bed)
            self.assertEqual(raw, 350)  # 100+100+50+100 (degenerate dropped)
            self.assertEqual(merged, 300)

    def test_read_maf_skips_comments_and_rejects_malformed_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            maf = os.path.join(tmp, "x.maf")
            header = ("Chromosome\tStart_Position\tEnd_Position\t"
                      "Reference_Allele\tTumor_Seq_Allele2\t"
                      "Tumor_Sample_Barcode\tVariant_Type\t"
                      "Variant_Classification\n")
            with open(maf, "w") as fh:
                fh.write("## banner\n#version 2.4.1\n" + header)
                fh.write("1\t10\t10\tA\tG\tT1\tSNP\tMissense_Mutation\n")
            rows = tmb_from_maf.read_maf(maf)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["Tumor_Sample_Barcode"], "T1")
            with open(maf, "w") as fh:
                # physical lines: 1 ## banner, 2 #version, 3 blank,
                # 4 header, 5 valid row, 6 malformed row
                fh.write("## banner\n#version 2.4.1\n\n" + header +
                         "1\t10\t10\tA\tG\tT1\tSNP\tMissense_Mutation\n"
                         "short-but-malformed\n")
            with self.assertRaises(SystemExit) as cm:
                tmb_from_maf.read_maf(maf)
            msg = str(cm.exception)
            self.assertIn("malformed MAF row 6", msg)
            self.assertIn("expected 8 columns, got 1", msg)


def maf_text(rows):
    cols = ("Chromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
            "Tumor_Seq_Allele2\tTumor_Sample_Barcode\tVariant_Type\t"
            "Variant_Classification\n")
    return cols + "".join("\t".join(r) + "\n" for r in rows)


class TmbEndToEnd(unittest.TestCase):
    def test_counts_denominators_and_dedupe(self):
        with tempfile.TemporaryDirectory() as tmp:
            m1 = os.path.join(tmp, "a.maf")
            with open(m1, "w") as fh:
                fh.write(maf_text([
                    # duplicate key must be counted once
                    ("1", "100", "100", "A", "G", "Pt01-TD", "SNP",
                     "Missense_Mutation"),
                    ("1", "100", "100", "A", "G", "Pt01-TD", "SNP",
                     "Missense_Mutation"),
                    # silent -> not coding, not SNP-typed? SNP yes
                    ("2", "200", "200", "C", "T", "Pt01-TD", "SNP", "Silent"),
                    ("3", "300", "301", "AT", "-", "Pt01-TD", "DEL",
                     "Frame_Shift_Del"),
                ]))
            m2 = os.path.join(tmp, "b.maf")
            with open(m2, "w") as fh:
                fh.write(maf_text([
                    ("7", "55191822", "55191822", "G", "A", "Pt02-TD", "SNP",
                     "Nonsense_Mutation"),
                ]))
            out = os.path.join(tmp, "tmb.tsv")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", m1, m2,
                 "--coding-mb", "34", "--target-mb", "3000",
                 "--output", out],
                capture_output=True, text=True)
            assert proc.returncode == 0, proc.stderr
            import csv
            with open(out) as fh:
                rows = {r["sample"]: r for r in csv.DictReader(fh,
                                                               delimiter="\t")}
            p1 = rows["Pt01-TD"]
            self.assertEqual(p1["total_pass_variants"], "3")  # dedupe dropped 1
            self.assertEqual(p1["coding_non_silent"], "2")  # missense + fs
            self.assertEqual(p1["snps"], "2")
            self.assertEqual(p1["indels"], "1")
            self.assertEqual(p1["tmb_mut_per_mb"], f"{2/34:.3f}")
            self.assertEqual(p1["all_somatic_mut_per_mb"], f"{3/3000:.3f}")
            self.assertIn("Pt02-TD", rows)

    def test_target_bed_uses_gtf_cds_intersection(self):
        with tempfile.TemporaryDirectory() as tmp:
            maf = os.path.join(tmp, "a.maf")
            with open(maf, "w") as fh:
                fh.write(maf_text([
                    ("1", "100", "100", "A", "G", "T1", "SNP",
                     "Missense_Mutation"),
                ]))
            bed = os.path.join(tmp, "targets.bed")
            with open(bed, "w") as fh:
                # 2 Mb capture, but only 300 kb of CDS inside it
                fh.write("chr1\t0\t2000000\n")
            gtf = os.path.join(tmp, "genes.gtf")
            with open(gtf, "w") as fh:
                fh.write("chr1\tsrc\tCDS\t1\t100001\t.\t+\t.\t"
                         "gene_id \"G1\"; transcript_id \"T1\";\n")
                fh.write("chr1\tsrc\tCDS\t500001\t700000\t.\t+\t.\t"
                         "gene_id \"G2\"; transcript_id \"T2\";\n")
                # outside the capture: must not inflate coding denominator
                fh.write("chr1\tsrc\tCDS\t3000001\t4000000\t.\t+\t.\t"
                         "gene_id \"G3\"; transcript_id \"T3\";\n")
            out = os.path.join(tmp, "tmb.tsv")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", maf, "--gtf", gtf, "--target-bed", bed,
                 "--output", out],
                capture_output=True, text=True)
            assert proc.returncode == 0, proc.stderr
            with open(out) as fh:
                body = [ln.split("\t") for ln in fh.read().splitlines()[1:]]
            # coding CDS ∩ capture = 0.30 Mb (not the 2.0 Mb capture or 34 Mb)
            self.assertEqual(body[0][5], "0.30")   # coding_mb
            self.assertEqual(body[0][6], "2.00")   # target_mb
            self.assertEqual(body[0][7], f"{1/0.30:.3f}")

    def test_empty_bed_and_bed_without_gtf_fail(self):
        with tempfile.TemporaryDirectory() as tmp:
            maf = os.path.join(tmp, "a.maf")
            with open(maf, "w") as fh:
                fh.write(maf_text([
                    ("1", "100", "100", "A", "G", "T1", "SNP",
                     "Missense_Mutation"),
                ]))
            bed = os.path.join(tmp, "empty.bed")
            open(bed, "w").close()
            gtf = os.path.join(tmp, "g.gtf")
            with open(gtf, "w") as fh:
                fh.write("chr1\ts\tCDS\t1\t100\t.\t+\t.\t"
                         "gene_id \"G\";\n")
            out = os.path.join(tmp, "tmb.tsv")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", maf, "--gtf", gtf, "--target-bed", bed,
                 "--output", out],
                capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("no positive-length intervals", proc.stderr)
            # capture size without a GTF is rejected (never used as coding Mb)
            proc2 = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", maf, "--target-bed", bed,
                 "--output", out],
                capture_output=True, text=True)
            self.assertNotEqual(proc2.returncode, 0)

    def test_gzip_maf_bed_gtf_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            maf = os.path.join(tmp, "a.maf.gz")
            with gzip.open(maf, "wt") as fh:
                fh.write(maf_text([
                    ("1", "100", "100", "A", "G", "T1", "SNP",
                     "Missense_Mutation"),
                ]))
            bed = os.path.join(tmp, "t.bed.gz")
            with gzip.open(bed, "wt") as fh:
                fh.write("chr1\t0\t600000\n")
            gtf = os.path.join(tmp, "g.gtf.gz")
            with gzip.open(gtf, "wt") as fh:
                fh.write('chr1\ts\tCDS\t1\t300001\t.\t+\t.\t'
                         'gene_id "G";\n')
            out = os.path.join(tmp, "tmb.tsv")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", maf, "--gtf", gtf, "--target-bed", bed,
                 "--output", out], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with open(out) as fh:
                body = fh.read().splitlines()[1].split("\t")
            self.assertEqual(body[5], "0.30")
            self.assertEqual(body[6], "0.60")

    def test_missing_maf_fails_loud(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "tmb.tsv")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", os.path.join(tmp, "nope.maf"),
                 "--samples", "T1", "--output", out],
                capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("does not exist", proc.stderr)
            self.assertFalse(os.path.exists(out))

    def test_header_only_maf_emits_zero_row_for_known_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            maf = os.path.join(tmp, "a.maf")
            with open(maf, "w") as fh:
                fh.write(maf_text([]))
            out = os.path.join(tmp, "tmb.tsv")
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", maf, "--samples", "Pt01-TD", "--output", out],
                capture_output=True, text=True)
            assert proc.returncode == 0, proc.stderr
            import csv
            with open(out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["sample"], "Pt01-TD")
            self.assertEqual(rows[0]["total_pass_variants"], "0")
            self.assertEqual(rows[0]["tmb_mut_per_mb"], "0.000")
            # without --samples a header-only MAF cannot identify a sample
            proc2 = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "tmb_from_maf.py"),
                 "--mafs", maf, "--output", out],
                capture_output=True, text=True)
            self.assertNotEqual(proc2.returncode, 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
