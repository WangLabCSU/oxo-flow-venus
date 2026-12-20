#!/usr/bin/env python3
"""Executed rule-shell/stub tests for venus audit fixes.

Unlike the pure helper unit tests, these load the real rule TOML, substitute
the engine's placeholders exactly as a rule run would, and execute the shell
under `set -euo pipefail` with deterministic stub tools on PATH.  They cover
the shell paths that previously shipped untested:

  * tcr_from_rna — TRUST4 report path reaches tcr_report (no no-op mv)
  * manta_tumoronly / sv_deliver_tumoronly — --tumorBam + tumorSV delivery
  * pvacseq_run — class-II typed/absent/failed branches (stub pvacseq)
  * pvacfuse_run_* — cp failure vs positive zero-fusion signal
  * bqsr_passthrough — declared Picard .markdup.bai, no samtools fallback
  * scrna_count — fresh per-sample outdir guard
  * hla_type_dna — paired vs tumor_only provenance mode
  * clinical_biomarkers_paired — PoN + target-bed-derived MSI mode args
  * helper dependencies — every {config.venus_tools}/helper is declared input

Run: python3 tests/test_rule_contracts.py   (stdlib only)
"""
import json
import os
import re
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
SCRIPTS = REPO / "scripts"


def load_rules():
    rules = {}
    files = [REPO / "venus.oxoflow"] + sorted((REPO / "rules").glob("*.oxoflow"))
    for path in files:
        doc = tomllib.load(open(path, "rb"))
        for r in doc.get("rules", []):
            rules[r["name"]] = r
    return rules


RULES = load_rules()


def render(rule_name, vals):
    shell = RULES[rule_name]["shell"]
    for key in sorted(vals, key=len, reverse=True):
        shell = shell.replace("{" + key + "}", str(vals[key]))
    leftovers = sorted(set(re.findall(r"\{[A-Za-z_][A-Za-z0-9_.\[\]]*\}", shell)))
    if leftovers:
        raise AssertionError(f"{rule_name}: unresolved placeholders {leftovers}")
    return shell


def write_exec(path, text):
    Path(path).write_text(text)
    os.chmod(path, 0o755)
    return str(path)


def python_stub(path, body):
    return write_exec(path, f"#!{sys.executable}\n" + body)


def run_bash(shell, cwd, env_extra=None):
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    return subprocess.run(["bash", "-c", "set -euo pipefail\n" + shell],
                          cwd=cwd, env=env, capture_output=True, text=True)


def base_paths(td, bindir):
    """Create empty config dirs and prepend bindir to PATH."""
    cfg = {}
    for key in ("bigmhc_shim_dir", "prime_dir", "mixmhcpred_dir",
                "mixmhc2pred_dir", "pvac_env_bin"):
        d = Path(td) / key
        d.mkdir(exist_ok=True)
        cfg["config." + key] = str(d)
    os.environ["PATH"] = str(bindir) + os.pathsep + os.environ.get("PATH", "")
    # subprocess env inherits the mutated PATH in run_bash
    return cfg


class HelperDeclarations(unittest.TestCase):
    def test_every_venus_tool_helper_is_declared_as_input(self):
        missing = []
        for name, rule in RULES.items():
            shell = rule.get("shell", "")
            inputs = " ".join(rule.get("input", []))
            for helper in re.findall(r"\{config\.venus_tools\}/([A-Za-z0-9_.\-]+)",
                                     shell):
                if helper not in inputs:
                    missing.append((name, helper))
        self.assertEqual(missing, [])

    def test_clinical_report_declares_pairs_tsv(self):
        inputs = RULES["clinical_report"]["input"]
        self.assertIn("config/pairs.tsv", inputs)
        self.assertIn("{config.venus_tools}/clinical_report.py", inputs)

    def test_expand_only_rules_keep_data_inputs_separate_from_helper(self):
        for name in ("ascat_cohort", "scrna_metrics_cohort", "msi_cohort",
                     "ecdna_cohort", "neoantigen_cohort", "hla_loh_cohort",
                     "merge_counts", "rna_qc_summary", "rna_fusion_cohort",
                     "scrna_integrate", "wgs_alignqc_summary"):
            sh = RULES[name]["shell"]
            self.assertIn("set -- {input}; shift;", sh, name)
            self.assertNotIn("--inputs {input}", sh, name)
            self.assertNotIn("--logs {input}", sh, name)
            self.assertNotIn("--clusters {input}", sh, name)


class Mutect2TargetIntersectionShell(unittest.TestCase):
    def test_second_exome_interval_set_is_intersected(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td); bindir = td / "bin"; bindir.mkdir()
            python_stub(bindir / "gatk", """
import json, os, sys
with open(os.environ["STUB_ARGS_LOG"], "w") as fh:
    json.dump(sys.argv[1:], fh)
""")
            base_paths(str(td), bindir)
            ins = []
            for p in ("bqsr/Pt01-TD/Pt01-TD.bqsr.bam",
                      "bqsr/Pt01-TD/Pt01-TD.bqsr.bai",
                      "ref.fa", "ref.dict", "gnomad.vcf", "pon.vcf"):
                fp = td / p; fp.parent.mkdir(parents=True, exist_ok=True); fp.write_text("x")
                ins.append(str(fp))
            outs = [str(td / "vcf.raw" / "Pt01" / "chr1.vcf.gz"),
                    str(td / "vcf.raw" / "Pt01" / "chr1.vcf.gz.stats"),
                    str(td / "vcf.raw" / "Pt01" / "chr1.tar.gz")]
            log = td / "args.json"
            sh = render("mutect2_tumoronly", {
                "input[0]": ins[0], "input[1]": ins[1],
                "input[2]": ins[2], "input[3]": ins[3],
                "input[4]": ins[4], "input[5]": ins[5],
                "output[0]": outs[0], "output[1]": outs[1], "output[2]": outs[2],
                "pair_id": "Pt01", "chr": "chr1", "threads": "1",
                "effective_memory_mb": "1024",
                "config.mutect_target_args": "-L /data/exome.bed",
            })
            proc = run_bash(sh, td, {"STUB_ARGS_LOG": str(log)})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            args = json.loads(log.read_text())
            self.assertIn("--interval-set-rule", args)
            self.assertEqual(args[args.index("--interval-set-rule") + 1],
                             "INTERSECTION")
            self.assertEqual(args.count("-L"), 2)
            self.assertIn("/data/exome.bed", args)
            self.assertIn("chr1", args)


class TcrFromRnaShell(unittest.TestCase):
    def test_trust4_report_reaches_tcr_report_without_noop_mv(self):
        self.assertNotIn("mv tcr/{sample}/trust_report.tsv", RULES["tcr_from_rna"]["shell"])
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            bindir = td / "bin"
            bindir.mkdir()
            # run-trust4 stub writes exactly <prefix>_report.tsv
            write_exec(bindir / "run-trust4", '''#!/bin/sh
out=""
while [ $# -gt 0 ]; do
  case "$1" in -o) out="$2"; shift 2;; *) shift;; esac
done
mkdir -p "$(dirname "$out")"
{
  printf '#count\\tfrequency\\tCDR3nt\\tCDR3aa\\tV\\tD\\tJ\\tC\\tcid\\tcid_full_length\\n'
  printf '42\\t1.000000e+00\\tTGTGCCAGCAGTCTGGGAGAATGG\\tCASSLGEW\\tTRBV5-1\\t.\\tTRBJ2-1\\tTRBC1\\tasm1\\t1\\n'
} > "${out}_report.tsv"
''')
            base_paths(str(td), bindir)
            sample = "Pt01-TR"
            bam = td / "rna" / "star" / sample / f"{sample}.Aligned.sortedByCoord.out.bam"
            bam.parent.mkdir(parents=True); bam.write_text("bam")
            bcrtcr = td / "bcrtcr.fa"; bcrtcr.write_text(">x\n")
            imgt = td / "imgt.fa"; imgt.write_text(">x\n")
            reps = SCRIPTS / "tcr_report.py"
            outs = [str(td / "tcr" / f"{sample}.tcrb.clonotypes.tsv"),
                    str(td / "tcr" / sample / "trust_report.tsv")]
            shell = render("tcr_from_rna", {
                "input[0]": str(bam), "input[1]": str(bcrtcr),
                "input[2]": str(imgt), "input[3]": str(reps),
                "output[0]": outs[0], "output[1]": outs[1],
                "log": str(td / "logs" / "tcr.log"), "sample": sample,
                "threads": "1", "config.venus_tools": str(SCRIPTS),
            })
            proc = run_bash(shell, td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertTrue(Path(outs[0]).exists())
            self.assertTrue(Path(outs[1]).exists())
            text = Path(outs[0]).read_text()
            self.assertIn("CASSLGEW", text)


class MantaTumorOnlyShell(unittest.TestCase):
    def _manta_stub(self, bindir):
        python_stub(bindir / "configManta.py", '''
import json, os, sys
args = sys.argv[1:]
run_dir = args[args.index("--runDir") + 1]
with open(os.environ["STUB_ARGS_LOG"], "w") as fh:
    json.dump(args, fh)
vd = os.path.join(run_dir, "results", "variants")
os.makedirs(vd, exist_ok=True)
for name in ("tumorSV.vcf.gz", "tumorSV.vcf.gz.tbi"):
    open(os.path.join(vd, name), "w").write("stub\\n")
rw = os.path.join(run_dir, "runWorkflow.py")
with open(rw, "w") as fh:
    fh.write("#!/bin/sh\\nexit 0\\n")
os.chmod(rw, 0o755)
''')

    def test_manta_tumoronly_uses_tumorBam_and_delivers_tumorSV(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td); bindir = td / "bin"; bindir.mkdir()
            self._manta_stub(bindir)
            base_paths(str(td), bindir)
            bam = td / "bqsr" / "Pt01-TD" / "Pt01-TD.bqsr.bam"
            bam.parent.mkdir(parents=True); bam.write_text("bam")
            fa = td / "ref.fa"; fa.write_text(">x\n")
            fai = td / "ref.fa.fai"; fai.write_text("x\t1\t1\t1\t1\n")
            args_log = td / "manta_args.json"
            outs = [str(td / "manta" / "Pt01" / "results" / "variants" / "tumorSV.vcf.gz"),
                    str(td / "manta" / "Pt01" / "results" / "variants" / "tumorSV.vcf.gz.tbi")]
            shell = render("manta_tumoronly", {
                "input[0]": str(bam), "input[1]": str(fa), "input[2]": str(fai),
                "output[0]": outs[0], "output[1]": outs[1],
                "pair_id": "Pt01", "experiment": "Pt01-TD",
                "threads": "1", "config.sv_exome_args": "",
                "config.genome_fa": str(fa), "config.genome_fai": str(fai),
            })
            proc = run_bash(shell, td, {"STUB_ARGS_LOG": str(args_log)})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            args = json.loads(args_log.read_text())
            self.assertIn("--tumorBam", args)
            self.assertIn(str(bam), args)
            self.assertNotIn("--bam", args)
            self.assertNotIn("--normalBam", args)
            run_dir = args[args.index("--runDir") + 1]
            self.assertEqual(Path(run_dir).as_posix(), "manta/Pt01")
            self.assertTrue((td / run_dir / "results" / "variants" /
                             "tumorSV.vcf.gz").exists())
            self.assertTrue(Path(outs[0]).exists())
            self.assertTrue(Path(outs[1]).exists())
            # delivery copies tumorSV to the truthful delivered path
            deliv = [str(td / "deliver" / "Pt01.sv.tumoronly.vcf.gz"),
                     str(td / "deliver" / "Pt01.sv.tumoronly.vcf.gz.tbi")]
            sh2 = render("sv_deliver_tumoronly", {
                "input[0]": outs[0], "output[0]": deliv[0], "output[1]": deliv[1],
                "pair_id": "Pt01"})
            proc2 = run_bash(sh2, td)
            self.assertEqual(proc2.returncode, 0, proc2.stderr)
            self.assertEqual(Path(deliv[0]).read_text(), "stub\n")
            self.assertTrue(Path(deliv[1]).exists())


class PvacseqClassIIShell(unittest.TestCase):
    def _setup(self, td, typed):
        td = Path(td); bindir = td / "bin"; bindir.mkdir()
        os.symlink(sys.executable, bindir / "python")
        write_exec(bindir / "mhcflurry-predict", '''#!/bin/sh
printf 'HLA-A*02:01\\n'
''')
        python_stub(bindir / "pvacseq", '''
import os, sys
from pathlib import Path
args = sys.argv[1:]
sample = args[2]
outdir = Path(args[5])
ci = outdir / "MHC_Class_I"; ci.mkdir(parents=True, exist_ok=True)
(ci / f"{sample}.MHC_I.filtered.tsv").write_text("gene\\nEGFR\\n")
(ci / f"{sample}.MHC_I.all_epitopes.tsv").write_text("gene\\nEGFR\\n")
if os.environ.get("DROP_CLASS2") != "1":
    cii = outdir / "MHC_Class_II"; cii.mkdir(parents=True, exist_ok=True)
    (cii / f"{sample}.MHC_II.filtered.tsv").write_text("gene\\nEGFR\\n")
    (cii / f"{sample}.MHC_II.all_epitopes.tsv").write_text("gene\\nEGFR\\n")
''')
        cfg = base_paths(str(td), bindir)
        cfg["venus_tools"] = str(SCRIPTS)
        vcf = td / "neoantigen" / "Pt01" / "vep_plugins.vcf.gz"
        vcf.parent.mkdir(parents=True); vcf.write_text("vcf")
        hla = td / "hla" / "Pt01-TD.alleles.tsv"
        hla.parent.mkdir(parents=True)
        rows = ["sample\tgene\tallele_1\tallele_2",
                "Pt01-TD\tA\tHLA-A*02:01\tHLA-A*24:02"]
        if typed:
            rows += ["Pt01-TD\tDRB1\tHLA-DRB1*04:01\tHLA-DRB1*07:01"]
        hla.write_text("\n".join(rows) + "\n")
        outs = [str(td / p) for p in (
            "neoantigen/Pt01/filtered.tsv", "neoantigen/Pt01/alleles.txt",
            "neoantigen/Pt01/filtered.class2.tsv",
            "neoantigen/Pt01/all_epitopes.tsv",
            "neoantigen/Pt01/all_epitopes.class2.tsv")]
        cfg.update({
            "input[0]": str(vcf), "input[1]": str(hla),
            "input[2]": str(SCRIPTS / "pvac_alleles.py"),
            "output[0]": outs[0], "output[1]": outs[1], "output[2]": outs[2],
            "output[3]": outs[3], "output[4]": outs[4],
            "pair_id": "Pt01", "experiment": "Pt01-TD", "threads": "1",
            "log": str(td / "logs" / "pvacseq_Pt01.log"),
            "config.mhcflurry_data_dir": str(td / "mhc"),
            "config.venus_tools": str(SCRIPTS),
            "config.neo_min_alleles": "1",
            "config.neo_tumor_purity": "",
            "config.neo_predictors_seq": "MHCflurry",
            "config.neo_binding_nm": "500",
            "config.neo_class_ii_epitope_len": "15",
        })
        return td, cfg, outs

    def test_typed_class_ii_missing_table_fails(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs = self._setup(td, typed=True)
            sh = render("pvacseq_run", cfg)
            proc = run_bash(sh, td, {"DROP_CLASS2": "1"})
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("class-II alleles typed but pvacseq wrote no MHC_Class_II",
                          proc.stderr)
            self.assertFalse(Path(outs[2]).exists())

    def test_paired_class_ii_missing_table_fails(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs = self._setup(td, typed=True)
            normal = td / "hla" / "Pt01-B.alleles.tsv"
            normal.write_text((td / "hla" / "Pt01-TD.alleles.tsv").read_text())
            cfg = dict(cfg)
            cfg["input[1]"] = str(normal)
            cfg["control"] = "Pt01-B"
            sh = render("pvacseq_run_paired", cfg)
            proc = run_bash(sh, td, {"DROP_CLASS2": "1"})
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("class-II alleles typed but pvacseq wrote no MHC_Class_II",
                          proc.stderr)
            self.assertFalse(Path(outs[2]).exists())

    def test_typed_class_ii_present_copies_both_tables(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs = self._setup(td, typed=True)
            sh = render("pvacseq_run", cfg)
            proc = run_bash(sh, td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            for o in outs:
                self.assertTrue(Path(o).exists(), o)
            self.assertIn("EGFR", Path(outs[2]).read_text())

    def test_untyped_class_ii_absent_writes_empty_placeholders(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs = self._setup(td, typed=False)
            sh = render("pvacseq_run", cfg)
            proc = run_bash(sh, td, {"DROP_CLASS2": "1"})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertTrue(Path(outs[0]).exists())
            self.assertTrue(Path(outs[3]).exists())
            self.assertEqual(Path(outs[2]).read_text(), "")
            self.assertEqual(Path(outs[4]).read_text(), "")


class PvacfuseShell(unittest.TestCase):
    def _setup(self, td, mode, tumoronly=False):
        td = Path(td); bindir = td / "bin"; bindir.mkdir()
        tools = td / "tools"; tools.mkdir()
        os.symlink(sys.executable, bindir / "python")
        python_stub(tools / "manta_to_arriba.py", '''
import os, sys
a = sys.argv[1:]
out = a[a.index("--output") + 1]
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w").write("#gene1\\tgene2\\n")
''')
        python_stub(tools / "pvac_alleles.py", '''
import sys
a = sys.argv[1:]
open(a[a.index("--out") + 1], "w").write("HLA-A*02:01\\n")
''')
        python_stub(bindir / "pvacfuse", '''
import os, sys
from pathlib import Path
args = sys.argv[1:]
outdir = Path(args[5])
mode = os.environ.get("PVACFUSE_MODE", "zero")
if mode == "copy":
    d = outdir / "MHC_Class_I"; d.mkdir(parents=True, exist_ok=True)
    (d / "Pt01.MHC_I.filtered.tsv").write_text("fusion_id\\nF1\\n")
elif mode == "zero":
    print("No processable fusions found. Aborting.")
# mode == "fail": exit 0 without output or the documented signal
''')
        cfg = base_paths(str(td), bindir)
        cfg["venus_tools"] = str(tools)
        vcf_name = ("Pt01.sv.tumoronly.vcf.gz" if tumoronly
                    else "Pt01.sv.vcf.gz")
        vcf = td / "deliver" / vcf_name; vcf.parent.mkdir(parents=True); vcf.write_text("vcf")
        gtf = td / "g.gtf"; gtf.write_text("")
        fa = td / "ref.fa"; fa.write_text("")
        hla_name = "Pt01-TD.alleles.tsv" if tumoronly else "Pt01-B.alleles.tsv"
        hla = td / "hla" / hla_name; hla.parent.mkdir(parents=True); hla.write_text("hla\n")
        out_name = "fuse.candidate.filtered.tsv" if tumoronly else "fuse.filtered.tsv"
        outs = [str(td / "neoantigen" / "Pt01" / out_name),
                str(td / "neoantigen" / "Pt01" / "fuse.alleles.txt")]
        cfg.update({
            "input[0]": str(vcf), "input[1]": str(gtf), "input[2]": str(fa),
            "input[3]": str(hla),
            "input[4]": str(tools / "manta_to_arriba.py"),
            "input[5]": str(tools / "pvac_alleles.py"),
            "output[0]": outs[0], "output[1]": outs[1],
            "pair_id": "Pt01", "experiment": "Pt01-TD", "control": "Pt01-B",
            "threads": "1", "log": str(td / "logs" / "pvacfuse_Pt01.log"),
            "config.mhcflurry_data_dir": str(td / "mhc"),
            "config.gencode_gtf": str(gtf), "config.genome_fa": str(fa),
            "config.neo_min_alleles": "1", "config.neo_predictors": "MHCflurry",
            "config.neo_binding_nm": "500", "config.venus_tools": str(tools),
        })
        return td, cfg, outs, mode

    def test_copy_success(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs, mode = self._setup(td, "copy")
            proc = run_bash(render("pvacfuse_run_paired", cfg), td,
                            {"PVACFUSE_MODE": mode})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("F1", Path(outs[0]).read_text())

    def test_positive_zero_fusion_signal_writes_header(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs, mode = self._setup(td, "zero")
            proc = run_bash(render("pvacfuse_run_paired", cfg), td,
                            {"PVACFUSE_MODE": mode})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = Path(outs[0]).read_text()
            self.assertTrue(text.startswith("fusion_id\tnote\n"))
            self.assertIn("zero processable fusions", text)

    def test_tumoronly_zero_signal_and_failure_branches(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs, mode = self._setup(td, "zero", tumoronly=True)
            proc = run_bash(render("pvacfuse_run_tumoronly", cfg), td,
                            {"PVACFUSE_MODE": mode})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = Path(outs[0]).read_text()
            self.assertTrue(text.startswith("fusion_id\tnote\n"))
            self.assertIn("Manta tumorSV", text)
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs, mode = self._setup(td, "fail", tumoronly=True)
            proc = run_bash(render("pvacfuse_run_tumoronly", cfg), td,
                            {"PVACFUSE_MODE": mode})
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("without its documented zero-fusion signal", proc.stderr)
            self.assertFalse(Path(outs[0]).exists())

    def test_missing_output_without_zero_signal_fails(self):
        with tempfile.TemporaryDirectory() as td:
            td, cfg, outs, mode = self._setup(td, "fail")
            proc = run_bash(render("pvacfuse_run_paired", cfg), td,
                            {"PVACFUSE_MODE": mode})
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("without its documented zero-fusion signal", proc.stderr)
            self.assertFalse(Path(outs[0]).exists())


class ExpandRuleShiftExecution(unittest.TestCase):
    def test_ascat_cohort_shifts_helper_before_data_inputs(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td); tools = td / "tools"; tools.mkdir()
            python_stub(tools / "collect_ascat.py", """
import json, os, sys
a = sys.argv[1:]
with open(os.environ["STUB_ARGS_LOG"], "w") as fh:
    json.dump(a, fh)
open(a[a.index("--output") + 1], "w").write("out\\n")
""")
            d1 = td / "ascat/Pt01/purity_ploidy.tsv"; d1.parent.mkdir(parents=True); d1.write_text("x")
            d2 = td / "ascat/Pt02/purity_ploidy.tsv"; d2.parent.mkdir(parents=True); d2.write_text("x")
            out = td / "ascat/cohort_ascat.tsv"
            log = td / "args.json"
            sh = render("ascat_cohort", {
                "input": f"{tools / 'collect_ascat.py'} {d1} {d2}",
                "output[0]": str(out),
                "config.venus_tools": str(tools),
            })
            proc = run_bash(sh, td, {"STUB_ARGS_LOG": str(log)})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            args = json.loads(log.read_text())
            self.assertEqual(args[:2], ["--inputs", str(d1)])
            self.assertIn(str(d2), args)
            self.assertNotIn(str(tools / "collect_ascat.py"), args)
            self.assertTrue(out.exists())


class BqsrAndScrnaGuards(unittest.TestCase):
    def test_mark_duplicates_writes_metrics_and_picard_index(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td); bindir = td / "bin"; bindir.mkdir()
            python_stub(bindir / "picard", """
import json, os, sys
a = sys.argv[1:]
with open(os.environ["STUB_ARGS_LOG"], "w") as fh:
    json.dump(a, fh)
bam = a[a.index("-O") + 1]
open(bam, "w").write("bam")
open(bam[:-4] + ".bai", "w").write("bai")
open(a[a.index("-M") + 1], "w").write("metrics")
""")
            base_paths(str(td), bindir)
            bam_in = td / "align/S1/S1.sorted.bam"
            bam_in.parent.mkdir(parents=True); bam_in.write_text("sorted")
            outs = [str(td / "align/S1/S1.markdup.bam"),
                    str(td / "align/S1/S1.markdup.bai"),
                    str(td / "align/S1/S1.dup_metrics.txt")]
            log = td / "args.json"
            sh = render("mark_duplicates", {
                "input": str(bam_in), "output[0]": outs[0],
                "output[1]": outs[1], "output[2]": outs[2],
                "sample": "S1", "effective_memory_mb": "1024",
                "log": str(td / "logs/mark_dup.log"),
            })
            proc = run_bash(sh, td, {"STUB_ARGS_LOG": str(log)})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            args = json.loads(log.read_text())
            self.assertEqual(args[args.index("-M") + 1], outs[2])
            self.assertEqual(args[args.index("-O") + 1], outs[0])
            self.assertTrue(outs[2].endswith("dup_metrics.txt"))
            self.assertEqual(args[args.index("--CREATE_INDEX") + 1], "true")
            for o in outs:
                self.assertTrue(Path(o).exists(), o)
            self.assertEqual(Path(outs[2]).read_text(), "metrics")

    def test_bqsr_passthrough_requires_declared_picard_index(self):
        self.assertNotIn("samtools", RULES["bqsr_passthrough"]["shell"])
        self.assertIn("align/{sample}/{sample}.markdup.bai",
                      RULES["bqsr_passthrough"]["input"])
        self.assertIn("align/{sample}/{sample}.markdup.bai",
                      RULES["mark_duplicates"]["output"])
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            bam = td / "align" / "S1" / "S1.markdup.bam"
            bai = td / "align" / "S1" / "S1.markdup.bai"
            bam.parent.mkdir(parents=True); bam.write_text("bam"); bai.write_text("bai")
            outs = [str(td / "bqsr" / "S1" / f"S1.{x}") for x in
                    ("recal.table", "bqsr.bam", "bqsr.bai")]
            shell = render("bqsr_passthrough", {
                "input[0]": str(bam), "input[1]": str(bai),
                "output[0]": outs[0], "output[1]": outs[1], "output[2]": outs[2],
                "sample": "S1"})
            proc = run_bash(shell, td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(Path(outs[1]).read_text(), "bam")
            self.assertEqual(Path(outs[2]).read_text(), "bai")
            os.remove(bai)
            proc2 = run_bash(shell, td)
            self.assertNotEqual(proc2.returncode, 0)

    def test_scrna_count_removes_stale_per_sample_outdir(self):
        self.assertIn("rm -rf scrna/count/{sample}", RULES["scrna_count"]["shell"])
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            bindir = td / "bin"; bindir.mkdir()
            python_stub(td / "dnbc4stub", '''
import os, sys
from pathlib import Path
args = sys.argv[1:]
sample = args[args.index("-n") + 1]
out = Path(args[args.index("-o") + 1]) / sample / "outs"
out.mkdir(parents=True, exist_ok=True)
(out / "marker").write_text("fresh")
''')
            cfg = base_paths(str(td), bindir)
            ins = []
            for suffix in ("SC_R1", "SC_R2", "SC-oligo_R1", "SC-oligo_R2"):
                p = td / "raw" / f"S1_{suffix}.fastq.gz"
                p.parent.mkdir(parents=True, exist_ok=True); p.write_text("x")
                ins.append(str(p))
            outs = [str(td / "scrna/count/S1/outs/raw_matrix/matrix.mtx.gz")]
            stale = td / "scrna/count/S1/stale.txt"
            stale.parent.mkdir(parents=True); stale.write_text("old")
            shell = render("scrna_count", {
                "input[0]": ins[0], "input[1]": ins[1],
                "input[2]": ins[2], "input[3]": ins[3],
                "output[0]": outs[0], "sample": "S1", "threads": "1",
                "log": str(td / "logs/scrna.log"),
                "config.scrna_bin": str(td / "dnbc4stub"),
                "config.scrna_reference": str(td / "ref"),
                "config.scrna_chemistry": "scRNAv2HT",
                "config.scrna_darkreaction": "R1,R1",
                "config.scrna_min_umi": "1000",
            })
            proc = run_bash(shell, td)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertFalse(stale.exists())
            self.assertTrue((td / "scrna/count/S1/outs/marker").exists())


class HlaAndClinicalArgsShell(unittest.TestCase):
    def test_hla_type_dna_passes_paired_mode_for_paired_cohort(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            bindir = td / "bin"; bindir.mkdir()
            os.symlink(sys.executable, bindir / "python")
            # SpecHLA stubs create the result table hla_parse consumes
            write_exec(bindir / "spechla-extract-hla-reads", '''#!/bin/sh
exit 0
''')
            write_exec(bindir / "spechla", '''#!/bin/sh
sample=""; out="hla"
while [ $# -gt 0 ]; do
  case "$1" in -n) sample="$2"; shift 2;; -o) out="$2"; shift 2;; *) shift;; esac
done
mkdir -p "$out/$sample"
{
  printf 'SpecHLA v1.0.12\\n'
  printf 'Sample\\tHLA_A_1\\tHLA_A_2\\tHLA_B_1\\tHLA_B_2\\tHLA_C_1\\tHLA_C_2\\tHLA_DPA1_1\\tHLA_DPA1_2\\tHLA_DPB1_1\\tHLA_DPB1_2\\tHLA_DQA1_1\\tHLA_DQA1_2\\tHLA_DQB1_1\\tHLA_DQB1_2\\tHLA_DRB1_1\\tHLA_DRB1_2\\n'
  printf 'S1\\tA*02:01:01\\tA*11:01:01\\tB*07:02:01\\tB*44:03:01\\tC*07:01:01\\tC*01:02:01\\t\\t\\t\\t\\t\\t\\t\\t\\tDRB1*04:01:01\\tDRB1*07:01:01\\n'
} > "$out/$sample/hla.result.txt"
printf 'Sample\\tHLA_A_1\\tHLA_A_2\\nS1\\tA*02:01:01G\\tA*11:01:01G\\n' > "$out/$sample/hla.result.g.group.txt"
''')
            base_paths(str(td), bindir)
            bam = td / "bqsr/S1/S1.bqsr.bam"; bam.parent.mkdir(parents=True); bam.write_text("b")
            bai = td / "bqsr/S1/S1.bqsr.bai"; bai.write_text("i")
            for mode, expected in (("false", "paired"), ("true", "tumor_only")):
                out = td / "hla/S1.alleles.tsv"
                if Path(out).exists(): os.remove(out)
                cfg = {
                    "input[0]": str(bam), "input[1]": str(bai),
                    "input[2]": str(SCRIPTS / "hla_parse.py"),
                    "output[0]": str(td / "hla/S1/hla.result.txt"),
                    "output[1]": str(out), "sample": "S1", "threads": "1",
                    "log": str(td / "logs/hla.log"),
                    "config.venus_tools": str(SCRIPTS),
                    "config.tumor_only": mode,
                }
                proc = run_bash(render("hla_type_dna", cfg), td)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                rows = Path(out).read_text().splitlines()
                header = rows[0].split("\t")
                rec = dict(zip(header, rows[1].split("\t")))
                self.assertEqual(rec["mode"], expected)
                self.assertEqual(bool(rec["caveat"]), expected == "tumor_only")

    def test_clinical_biomarkers_paired_passes_pon_and_targetbed_msi_mode(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            tools = td / "tools"; tools.mkdir()
            python_stub(tools / "clinical_interpret.py", '''
import json, os, sys
a = sys.argv[1:]
with open(os.environ["STUB_ARGS_LOG"], "w") as fh:
    json.dump(a, fh)
for flag in ("--out-biomarkers", "--out-therapies"):
    open(a[a.index(flag) + 1], "w").write("x\\n")
''')
            inputs = []
            paths = ["report/clinical/Pt01.snv_evidence.onco.tsv",
                     "report/clinical/Pt01.cnv_evidence.tsv",
                     "report/clinical/Pt01.sv_evidence.tsv",
                     "report/tmb/Pt01.tmb.tsv",
                     "report/signatures/Pt01.exposures.tsv",
                     "deliver/Pt01.msi.tsv",
                     "resources/clinical/nmpa_oncology_approvals.tsv",
                     "report/msi_cohort.tsv"]
            for p in paths:
                fp = td / p; fp.parent.mkdir(parents=True, exist_ok=True); fp.write_text("x\n")
                inputs.append(fp)
            ins = [str(tools / "clinical_interpret.py")] + [str(x) for x in inputs]
            outs = [str(td / "report/clinical/Pt01.biomarkers.tsv"),
                    str(td / "report/clinical/Pt01.therapies.tsv")]
            for tb in ("", "/data/exome.bed"):
                args_log = td / "args.json"
                cfg = {
                    "input[0]": ins[0], "input[1]": ins[1], "input[2]": ins[2],
                    "input[3]": ins[3], "input[4]": ins[4], "input[5]": ins[5],
                    "input[6]": ins[6], "input[7]": ins[7], "input[8]": ins[8],
                    "output[0]": outs[0], "output[1]": outs[1],
                    "pair_id": "Pt01", "config.venus_tools": str(tools),
                    "config.pon": "/ref/1000g_pon.vcf.gz",
                    "config.target_bed": tb,
                    "config.cohort_tumor_type": "colorectal",
                    "config.clinical_kb_tag": "CIViC_test",
                }
                proc = run_bash(render("clinical_biomarkers_paired", cfg), td,
                                {"STUB_ARGS_LOG": str(args_log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = json.loads(args_log.read_text())
                self.assertIn("--pon", args)
                self.assertEqual(args[args.index("--pon") + 1],
                                 "/ref/1000g_pon.vcf.gz")
                self.assertEqual(args[args.index("--msi-mode") + 1],
                                 "wes" if tb else "wgs")


if __name__ == "__main__":
    unittest.main(verbosity=2)
