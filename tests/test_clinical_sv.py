#!/usr/bin/env python3
"""Offline tests for clinical_sv (issue #33 N9).

Covers BND ALT-string parsing, GTF gene-span lookup incl. inclusive
breakpoint boundaries, paired-pair matching (order-independent, `*` wildcard
for either gene column, single-breakpoint label), MATEID mirror dedupe and
coordinate-pair fallback dedupe, somatic filter honouring vs
--tumor-only unscored tumorSV labelling, and the output column contract.

Run: python3 tests/test_clinical_sv.py   (needs pandas + pysam;
self-skips otherwise)
"""
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPTS = os.path.join(REPO, "scripts")
sys.path.insert(0, SCRIPTS)

HAVE_DEPS = (importlib.util.find_spec("pandas") is not None
             and importlib.util.find_spec("pysam") is not None)
if HAVE_DEPS:
    import clinical_sv as csv_mod  # noqa: E402
else:  # pragma: no cover - dependency guard
    csv_mod = None

PAIRS_HDR = ["gene_5", "gene_3", "disease_context", "evidence_context", "notes"]
PAIRS = [
    ["CLDN18", "ARHGAP26", "gastric (diffuse/GS)", "Case study", "n1"],
    ["FGFR2", "*", "gastric", "Preclinical", "star rule"],
    ["ETV6", "NTRK3", "pan-cancer", "FDA/NMPA", "classic"],
    ["SLC34A2", "ROS1", "pan-cancer", "FDA/NMPA", "classic"],
    ["TPM3", "NTRK1", "pan-cancer", "FDA/NMPA", "classic"],
    ["NTRK1", "*", "pan-cancer", "FDA/NMPA", "wildcard"],
]
GTF_GENES = [
    ("chr3", 138000000, 138100000, "CLDN18"),
    ("chr5", 142800000, 143200000, "ARHGAP26"),
    ("chr10", 121480000, 121520000, "FGFR2"),
    ("chr12", 11800000, 11900000, "ETV6"),
    ("chr15", 88400000, 88500000, "NTRK3"),
    ("chr4", 48600000, 48700000, "SLC34A2"),
    ("chr6", 117000000, 117300000, "ROS1"),
    ("chr1", 156870000, 156900000, "TPM3"),
    ("chr1", 156800000, 156950000, "NTRK1"),
]
OUT_COLS = ["fusion_candidate", "gene_5_call", "gene_3_call",
            "breakpoint1", "breakpoint2", "sv_id", "filter", "scoring",
            "disease_context", "evidence_context", "notes"]


def write_gtf(path):
    with open(path, "w") as fh:
        for chrom, s, e, name in GTF_GENES:
            fh.write("\t".join([
                chrom, "HAVANA", "gene", str(s), str(e), ".", "+", ".",
                f'gene_id "ENSG_{name}.1"; gene_name "{name}";']) + "\n")
    return path


def write_pairs(path):
    with open(path, "w") as fh:
        fh.write("\t".join(PAIRS_HDR) + "\n")
        for r in PAIRS:
            fh.write("\t".join(r) + "\n")
    return path


def write_vcf(path, records, shift_pos=0):
    """records: list of (chrom, pos, id, alt, filter, info)."""
    contigs = sorted({g[0] for g in GTF_GENES})
    lines = [
        "##fileformat=VCFv4.2",
        *[f"##contig=<ID={c}>" for c in contigs],
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##INFO=<ID=MATEID,Number=.,Type=String,Description="Mate id">',
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=MinSomaticScore,Description="Low score">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    for chrom, pos, rid, alt, filt, info in records:
        lines.append("\t".join([
            chrom, str(pos + shift_pos), rid, "A", alt, ".", filt, info,
            "GT", "0/1"]))
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def read_out(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    header = lines[0].split("\t")
    return header, [dict(zip(header, ln.split("\t"))) for ln in lines[1:]]


# Canonical BND pair: CLDN18 (chr3:138005000) <-> ARHGAP26 (chr5:143000000)
BND_CLDN18 = ("chr3", 138005000, "ev1", "A[chr5:143000000[", "PASS",
              "SVTYPE=BND;MATEID=ev2")
BND_ARHGAP26 = ("chr5", 143000000, "ev2", "]chr3:138005000]A", "PASS",
                "SVTYPE=BND;MATEID=ev1")
# FGFR2 (chr10:121500000) with an unresolved outside-panel partner
BND_FGFR2 = ("chr10", 121500000, "ev3", "A[chr7:99999999[", "PASS",
             "SVTYPE=BND;MATEID=ev4")
BND_OUTSIDE = ("chr7", 99999999, "ev4", "]chr10:121500000]A", "PASS",
               "SVTYPE=BND;MATEID=ev3")
# Intragenic NTRK1 BND: both breakpoints inside NTRK1 (chr1:156800000-156950000)
BND_NTRK1_A = ("chr1", 156850000, "intra1", "A[chr1:156851000[", "PASS",
               "SVTYPE=BND;MATEID=intra2")
BND_NTRK1_B = ("chr1", 156851000, "intra2", "]chr1:156850000]A", "PASS",
               "SVTYPE=BND;MATEID=intra1")
# Intragenic FGFR2 BND (both breakpoints inside chr10:121480000-121520000)
BND_FGFR2_A = ("chr10", 121500000, "intra3", "A[chr10:121501000[", "PASS",
               "SVTYPE=BND;MATEID=intra4")
BND_FGFR2_B = ("chr10", 121501000, "intra4", "]chr10:121500000]A", "PASS",
               "SVTYPE=BND;MATEID=intra3")


@unittest.skipUnless(HAVE_DEPS, "needs pandas + pysam")
class SvHelpers(unittest.TestCase):
    def test_bnd_regex_parses_both_bracket_styles(self):
        m = csv_mod.BND_RE.search("A[chr5:143000000[")
        self.assertEqual(m.groups(), ("chr5", "143000000"))
        m = csv_mod.BND_RE.search("]chr3:138005000]A")
        self.assertEqual(m.groups(), ("chr3", "138005000"))
        self.assertIsNone(csv_mod.BND_RE.search("<DEL>"))

    def test_gene_at_inclusive_boundaries(self):
        spans = {"G": ("chr1", 100, 200)}
        self.assertEqual(csv_mod.gene_at(spans, "chr1", 100), "G")
        self.assertEqual(csv_mod.gene_at(spans, "chr1", 200), "G")
        self.assertEqual(csv_mod.gene_at(spans, "chr1", 99), "")
        self.assertEqual(csv_mod.gene_at(spans, "chr1", 201), "")
        self.assertEqual(csv_mod.gene_at(spans, "chr2", 150), "")

    def test_gene_spans_skips_wildcard_and_keeps_all_others(self):
        with tempfile.TemporaryDirectory() as td:
            gtf = write_gtf(os.path.join(td, "g.gtf"))
            spans = csv_mod.gene_spans_from_gtf(gtf, {"FGFR2", "CLDN18", "*"})
            self.assertEqual(sorted(spans), ["CLDN18", "FGFR2"])


@unittest.skipUnless(HAVE_DEPS, "needs pandas + pysam")
class ClinicalSvCli(unittest.TestCase):
    def _run(self, td, records, extra=()):
        gtf = write_gtf(os.path.join(td, "g.gtf"))
        pairs = write_pairs(os.path.join(td, "pairs.tsv"))
        vcf = write_vcf(os.path.join(td, "sv.vcf"), records)
        out = os.path.join(td, "out.tsv")
        proc = subprocess.run(
            [sys.executable, os.path.join(SCRIPTS, "clinical_sv.py"),
             "--vcf", vcf, "--gtf", gtf, "--pairs", pairs,
             "--out", out, *extra],
            capture_output=True, text=True)
        return proc, out

    def test_paired_fusion_and_wildcard_single_breakpoint(self):
        with tempfile.TemporaryDirectory() as td:
            proc, out = self._run(td, [BND_CLDN18, BND_ARHGAP26,
                                       BND_FGFR2, BND_OUTSIDE])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            header, rows = read_out(out)
            self.assertEqual(header, OUT_COLS)
            # mirror dedupe via MATEID keeps only the first of each pair
            self.assertEqual(len(rows), 2)
            pair_row = [r for r in rows if r["sv_id"] == "ev1"][0]
            self.assertEqual(pair_row["fusion_candidate"], "CLDN18--ARHGAP26")
            self.assertEqual(pair_row["gene_5_call"], "CLDN18")
            self.assertEqual(pair_row["gene_3_call"], "ARHGAP26")
            self.assertEqual(pair_row["breakpoint1"], "chr3:138005000")
            self.assertEqual(pair_row["breakpoint2"], "chr5:143000000")
            self.assertEqual(pair_row["scoring"], "somaticSV")
            self.assertEqual(pair_row["filter"], "PASS")
            self.assertEqual(pair_row["disease_context"], "gastric (diffuse/GS)")
            self.assertEqual(pair_row["evidence_context"], "Case study")
            self.assertEqual(pair_row["notes"], "n1")

            star_row = [r for r in rows if r["sv_id"] == "ev3"][0]
            self.assertEqual(star_row["gene_5_call"], "FGFR2")
            self.assertEqual(star_row["gene_3_call"], "")
            self.assertEqual(
                star_row["fusion_candidate"],
                "FGFR2 (single breakpoint; partner unresolved)")
            self.assertEqual(star_row["breakpoint2"], "chr7:99999999")

    def test_reciprocal_breakpoint_order_still_matches_pairs(self):
        # ARHGAP26 listed at breakpoint1, CLDN18 at breakpoint2
        with tempfile.TemporaryDirectory() as td:
            recs = [
                ("chr5", 143000000, "r1", "A[chr3:138005000[", "PASS",
                 "SVTYPE=BND;MATEID=r2"),
                ("chr3", 138005000, "r2", "]chr5:143000000]A", "PASS",
                 "SVTYPE=BND;MATEID=r1"),
            ]
            proc, out = self._run(td, recs)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            _, rows = read_out(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["fusion_candidate"],
                             "ARHGAP26--CLDN18")
            self.assertEqual(rows[0]["gene_3_call"], "CLDN18")

    def test_coordinate_dedupe_without_mateid(self):
        with tempfile.TemporaryDirectory() as td:
            recs = [
                ("chr3", 138005000, "no_mate_a", "A[chr5:143000000[", "PASS",
                 "SVTYPE=BND"),
                ("chr5", 143000000, "no_mate_b", "]chr3:138005000]A", "PASS",
                 "SVTYPE=BND"),
            ]
            proc, out = self._run(td, recs)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            _, rows = read_out(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["sv_id"], "no_mate_a")

    def test_somatic_filters_dropped_vs_tumor_only_kept(self):
        filtered = ("chr3", 138005000, "f1", "A[chr5:143000000[",
                    "MinSomaticScore", "SVTYPE=BND")
        with tempfile.TemporaryDirectory() as td:
            proc, out = self._run(td, [filtered])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            _, rows = read_out(out)
            self.assertEqual(rows, [])

        with tempfile.TemporaryDirectory() as td:
            proc, out = self._run(td, [filtered], extra=("--tumor-only",))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            _, rows = read_out(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["scoring"],
                             "tumorSV (unscored in tumor-only)")
            self.assertEqual(rows[0]["filter"], "MinSomaticScore")

    def test_intragenic_bnds_are_rejected_not_actionable_fusions(self):
        # Both breakpoints in the same gene (NTRK1 or FGFR2) must never match
        # exact pair or wildcard panel rows; old code emitted NTRK1--NTRK1
        # and FGFR2--FGFR2 with actionable therapy mapping.
        with tempfile.TemporaryDirectory() as td:
            recs = [BND_NTRK1_A, BND_NTRK1_B, BND_FGFR2_A, BND_FGFR2_B]
            proc, out = self._run(td, recs)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            header, rows = read_out(out)
            self.assertEqual(rows, [])
            proc2, out2 = self._run(td, recs, extra=("--tumor-only",))
            self.assertEqual(proc2.returncode, 0, proc2.stderr)
            _, rows2 = read_out(out2)
            self.assertEqual(rows2, [])

    def test_non_bnd_and_no_panel_hit_are_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            recs = [
                ("chr3", 138005000, "del1", "<DEL>", "PASS",
                 "SVTYPE=DEL;END=138005010"),
                ("chr7", 5000000, "far1", "A[chr7:6000000[", "PASS",
                 "SVTYPE=BND"),
            ]
            proc, out = self._run(td, recs)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            _, rows = read_out(out)
            self.assertEqual(rows, [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
