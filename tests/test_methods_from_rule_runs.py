#!/usr/bin/env python3
"""Offline tests for methods_from_rule_runs (issue #33 N9).

Covers the pieces of real logic in the methods-section generator that a
silent regression would corrupt in a clinical deliverable:

  * load_manifest [[include]] resolution — absolute paths pass through,
    relative paths resolve against the workflow file's OWN directory, and
    a missing/unparsable include is warned-and-skipped rather than fatal;
  * load_manifest legacy fallback — no usable [[include]] list -> scan
    rules_dir/*.oxoflow (the fix #5 case);
  * attribute_rule_runs longest-first attribution so a per-instance
    ``<rule>_<instance>`` key is never mis-attributed to a prefix sibling;
  * tool_name / citation_for through a pixi ``bash -c`` wrapper (unwrap +
    TOOL_META), including the real ``-c 'set -euo pipefail\\n<cmd>'`` prelude
    (the engine separates the prelude from the command with a NEWLINE, not a
    semicolon — confirmed from a live checkpoint);
  * TOOL_META attribution never hijacked by a data/script filename: the
    3-char key ``msi`` must not match ``msi_cohort.tsv`` or
    ``msi_frameshift_join.py`` (20261211 audit — seven rules were
    mislabelled MSIsensor-pro in the generated methods table);
  * shorten_cmd whitespace collapse and width truncation;
  * main() FATAL: an empty manifest returns 2 and writes no output file.

Run: python3 tests/test_methods_from_rule_runs.py   (stdlib only)
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import methods_from_rule_runs as mfr  # noqa: E402


def _write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


RULE_A = '[[rules]]\nname = "qc_fastp"\nshell = "fastp -i a -o b"\n'
RULE_B = '[[rules]]\nname = "align_bwa"\nshell = "bwa-mem2 mem ref r1 r2"\n'


class LoadManifest(unittest.TestCase):
    def test_relative_include_resolves_against_workflow_dir(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            _write(wd / "rules" / "align.oxoflow", RULE_B)
            wf = _write(
                wd / "venus.oxoflow",
                '[[include]]\npath = "rules/qc.oxoflow"\n'
                '[[include]]\npath = "rules/align.oxoflow"\n')
            # rules_dir deliberately elsewhere: relative includes must NOT
            # be reinterpreted as rules_dir/<basename> (the fix #5 bug).
            man = mfr.load_manifest(wd / "nonexistent-rules-dir", wf)
            self.assertEqual(list(man), ["qc", "align"])
            self.assertEqual(man["qc"][0]["name"], "qc_fastp")
            self.assertEqual(man["align"][0]["name"], "align_bwa")

    def test_absolute_include_passes_through(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            abs_rule = _write(wd / "shared" / "somatic.oxoflow", RULE_A)
            wf = _write(wd / "workflows" / "venus.oxoflow",
                        f'[[include]]\npath = "{abs_rule}"\n')
            man = mfr.load_manifest(wd / "no-rules", wf)
            self.assertEqual(list(man), ["somatic"])
            self.assertEqual(man["somatic"][0]["name"], "qc_fastp")

    def test_missing_include_warned_and_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            wf = _write(
                wd / "venus.oxoflow",
                '[[include]]\npath = "rules/qc.oxoflow"\n'
                '[[include]]\npath = "rules/gone.oxoflow"\n')
            err = _capture_stderr(lambda: mfr.load_manifest(wd / "rules", wf))
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual(list(man), ["qc"])
            self.assertIn("gone.oxoflow", err)

    def test_unparsable_include_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            _write(wd / "rules" / "broken.oxoflow", "[[rules]\nname =\n")
            wf = _write(
                wd / "venus.oxoflow",
                '[[include]]\npath = "rules/qc.oxoflow"\n'
                '[[include]]\npath = "rules/broken.oxoflow"\n')
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual(list(man), ["qc"])

    def test_legacy_fallback_scans_rules_dir(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "b_second.oxoflow", RULE_B)
            _write(wd / "rules" / "a_first.oxoflow", RULE_A)
            # Workflow with no [[include]] at all -> fallback scan, sorted.
            wf = _write(wd / "venus.oxoflow", 'project = "x"\n')
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual(list(man), ["a_first", "b_second"])

    def test_no_workflow_file_falls_back(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "a_first.oxoflow", RULE_A)
            man = mfr.load_manifest(wd / "rules", wd / "does-not-exist.oxoflow")
            self.assertEqual(list(man), ["a_first"])

    def test_multiple_rules_keep_file_order(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "both.oxoflow",
                   '[[rules]]\nname = "one"\n\n[[rules]]\nname = "two"\n')
            wf = _write(wd / "venus.oxoflow",
                        '[[include]]\npath = "rules/both.oxoflow"\n')
            man = mfr.load_manifest(wd / "rules", wf)
            self.assertEqual([r["name"] for r in man["both"]], ["one", "two"])


class Attribution(unittest.TestCase):
    def _manifest(self, names):
        man = {}
        man["m"] = [{"name": n} for n in names]
        return man

    def test_instance_key_attributed_not_prefix_sibling(self):
        man = self._manifest(["ascat_cohort", "ascat_cohort_tumoronly"])
        runs = {
            "ascat_cohort_tumoronly_GC01": {"exit_code": 0},
            "ascat_cohort_Pt01": {"exit_code": 0},
        }
        att = mfr.attribute_rule_runs(runs, man)
        self.assertEqual(set(att["ascat_cohort_tumoronly"]),
                         {"ascat_cohort_tumoronly_GC01"})
        self.assertEqual(set(att["ascat_cohort"]), {"ascat_cohort_Pt01"})

    def test_bare_singleton_key(self):
        man = self._manifest(["qc_fastp"])
        att = mfr.attribute_rule_runs({"qc_fastp": {"exit_code": 0}}, man)
        self.assertEqual(set(att["qc_fastp"]), {"qc_fastp"})

    def test_unmatched_key_dropped(self):
        man = self._manifest(["qc_fastp"])
        att = mfr.attribute_rule_runs({"orphan_thing": {"exit_code": 0}}, man)
        self.assertEqual(att, {})

    def test_non_dict_records_ignored(self):
        man = self._manifest(["qc_fastp"])
        att = mfr.attribute_rule_runs(
            {"qc_fastp": {"exit_code": 0}, "meta": "not-a-dict"}, man)
        self.assertEqual(set(att["qc_fastp"]), {"qc_fastp"})

    def test_multiple_instances_collected(self):
        man = self._manifest(["ampliconsuite"])
        runs = {"ampliconsuite_GC01": {"exit_code": 0},
                "ampliconsuite_GC02": {"exit_code": 1},
                "ampliconsuite_GC03": {"exit_code": 0}}
        att = mfr.attribute_rule_runs(runs, man)
        self.assertEqual(set(att["ampliconsuite"]),
                         {"ampliconsuite_GC01", "ampliconsuite_GC02",
                          "ampliconsuite_GC03"})


class ToolIdentity(unittest.TestCase):
    # Real engine shape: prelude separated from the command by a NEWLINE.
    PIXI = ("pixi run --manifest-path /e/pixi.toml bash -c "
            "'set -euo pipefail\nbwa-mem2 mem -t 8 ref r1 r2'")

    def test_unwrap_strips_prelude(self):
        inner = mfr.unwrap_bash_c(self.PIXI)
        self.assertIsNotNone(inner)
        self.assertFalse(inner.lstrip().startswith("set"))
        self.assertTrue(inner.lstrip().startswith("bwa-mem2"))

    def test_unwrap_strips_semicolon_prelude_too(self):
        # Tolerate the semicolon form as well (defensive).
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail; samtools sort a.bam'")
        inner = mfr.unwrap_bash_c(cmd)
        self.assertTrue(inner.lstrip().startswith("samtools"))

    def test_unwrap_no_wrapper_returns_none(self):
        self.assertIsNone(mfr.unwrap_bash_c("samtools sort a.bam"))

    def test_tool_name_through_pixi_wrapper(self):
        self.assertEqual(mfr.tool_name(self.PIXI), "BWA-MEM2")

    def test_citation_through_pixi_wrapper(self):
        self.assertIn("Vasimuddin", mfr.citation_for(self.PIXI))

    def test_tool_name_msisensor_pro_matches(self):
        # The tool itself must still resolve through the ``msi`` key and be
        # attributed to MSIsensor-pro (Jia et al. 2020), not the distinct
        # original MSIsensor (Niu et al. 2014).
        cmd = "msisensor-pro scan a b"
        self.assertEqual(mfr.tool_name(cmd), "MSIsensor-pro")
        cit = mfr.citation_for(cmd)
        self.assertIn("Jia", cit)
        self.assertIn("2020", cit)
        self.assertNotIn("Niu", cit)
        self.assertNotIn("Sci Rep", cit)

    def test_tool_name_direct_binary(self):
        self.assertEqual(mfr.tool_name("fastp -i a -o b"), "fastp")

    def test_tool_name_python_script_identity(self):
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "python3 /repo/scripts/msi_frameshift_join.py --out x'")
        self.assertEqual(mfr.tool_name(cmd), "msi_frameshift_join.py")

    def test_data_filename_does_not_hijack_tool(self):
        # 20261211 audit: an msi_*.tsv data arg must not attribute the rule
        # to MSIsensor-pro — the analytical identity is the script.
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "python3 /repo/scripts/collect_msi.py "
               "--out report/msi_cohort.tsv'")
        self.assertEqual(mfr.tool_name(cmd), "collect_msi.py")
        self.assertEqual(mfr.citation_for(cmd), "")

    def test_python_interpreter_base_not_hijacked(self):
        # Bare interpreter + python script: base is python3, script wins.
        cmd = "python3 scripts/msi_frameshift_join.py --out y"
        self.assertEqual(mfr.tool_name(cmd), "msi_frameshift_join.py")

    def test_tool_name_unmapped_falls_back_to_base(self):
        self.assertEqual(mfr.tool_name("mysterytool --flag"), "mysterytool")

    def test_citation_empty_when_unmapped(self):
        self.assertEqual(mfr.citation_for("mysterytool --flag"), "")

    def test_key_hit_semantics(self):
        # exact, non-underscore continuation -> hit; underscore -> miss.
        self.assertTrue(mfr._key_hit("msi", "msi"))
        self.assertTrue(mfr._key_hit("msisensor-pro", "msi"))
        self.assertFalse(mfr._key_hit("msi_cohort.tsv", "msi"))
        self.assertFalse(mfr._key_hit("msi_frameshift_join.py", "msi"))
        self.assertFalse(mfr._key_hit("", "msi"))
        # dot-joined key still matches by identity; a dot continuation is
        # allowed (sibling build artifacts are not seen in real commands).
        self.assertTrue(mfr._key_hit("cnvkit.py", "cnvkit.py"))
        self.assertTrue(mfr._key_hit("cnvkit.py.something", "cnvkit.py"))

    def test_housekeeping_only_rule_has_no_tool(self):
        # A rule whose whole command stages files or emits a constant table has
        # no analytical tool: the first token is mkdir only by execution order.
        # Naming it would print a shell builtin in a clinical methods table.
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "mkdir -p '\''report'\''\n"
               "mkdir -p report logs && printf '\''a\tb\n'\'' > report/x.tsv'")
        self.assertEqual(mfr.tool_name(cmd), "")

    def test_no_tool_meta_key_hijacks_snake_case_artifact(self):
        # General guard (20261211 audit coverage gap): no TOOL_META key may
        # match this pipeline's own snake_case scripts/tables. The real
        # collision was the 3-char key ``msi``; this catches any future key
        # that is a prefix of a ``<key>_*.py`` / ``<key>_*.tsv`` artifact.
        for key in mfr.TOOL_META:
            self.assertFalse(
                mfr._key_hit(f"{key}_cohort.py", key), f"{key} hijacked a script")
            self.assertFalse(
                mfr._key_hit(f"{key}_cohort.tsv", key), f"{key} hijacked a table")

    def test_no_tool_meta_key_shadows_another(self):
        # General guard (20261211 audit): _key_hit accepts a non-underscore
        # continuation, so a short key shadows any longer key it prefixes.
        # No TOOL_META key may prefix another, or dict order decides the
        # attribution silently.
        keys = list(mfr.TOOL_META)
        for a in keys:
            for b in keys:
                if a != b:
                    self.assertFalse(mfr._key_hit(b, a), (a, b))

    def test_mosdepth_resolves_not_to_mkdir(self):
        # wgs_mosdepth's command opens with `mkdir -p ... && cd ... && mosdepth`.
        # mosdepth must win over the housekeeping prefix (20261211 audit).
        cmd = ("pixi run --manifest-path /e/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "mkdir -p '\''qc/alignqc'\''\n"
               "mkdir -p qc/alignqc logs && cd qc/alignqc && "
               "mosdepth --by 1000000 --no-per-base s.bam'")
        self.assertEqual(mfr.tool_name(cmd), "mosdepth")
        self.assertIn("Pedersen", mfr.citation_for(cmd))


class CommandIdentityScan(unittest.TestCase):
    def test_multiqc_not_hijacked_by_data_arg(self):
        cmd = ('pixi run --manifest-path e/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "multiqc qc/trim qc/fastqc scrna/fastqc --outdir qc/multiqc "
               "--force'")
        self.assertEqual(mfr.tool_name(cmd), 'MultiQC')
        self.assertIn('Ewels', mfr.citation_for(cmd))

    def test_sbs96_fit_script_identity_not_signature_dir(self):
        cmd = ('pixi run --manifest-path envs/signature/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "mkdir -p '\''report/signatures'\''\n"
               "mkdir -p report/signatures logs && python "
               "/repo/scripts/sbs96_fit.py --maf deliver/GC01.maf "
               "--signatures resources/cosmic_v3.1_sbs96_grch38.txt "
               "--counts-out report/signatures/GC01.sbs96.counts.tsv'")
        self.assertEqual(mfr.tool_name(cmd), 'sbs96_fit.py')

    def test_vep_perl_plugins_resolve_to_ensembl_perl(self):
        cmd = ('pixi run --manifest-path envs/vep_perl/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "vep --input_file a.vcf.gz --offline --cache "
               "--dir_cache /ref/vep_cache_perl "
               "--dir_plugins /ref/vep_plugins "
               "--plugin Wildtype --plugin Frameshift'")
        self.assertEqual(mfr.tool_name(cmd), 'Ensembl VEP (Perl)')
        self.assertIn('McLaren', mfr.citation_for(cmd))

    def test_vep_rs_resolves_to_vep_rs(self):
        cmd = ('pixi run --manifest-path envs/varcall/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "/ref/vep-rs/vep-0.3.1-x86_64-unknown-linux-gnu/"
               "vep --input_file a.vcf.gz --json_cache "
               "/ref/vep_cache --assembly GRCh38'")
        self.assertEqual(mfr.tool_name(cmd), 'vep-rs')

    def test_pvacseq_resolves_to_pvactools_not_helper_script(self):
        cmd = ('pixi run --manifest-path envs/pvac/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "mkdir -p neoantigen/GC01\n"
               "python /repo/scripts/pvac_alleles.py --alleles-tsv "
               "hla/GC01-TD.alleles.tsv --out neoantigen/GC01/alleles.txt "
               "&& ALLELES=$(cat neoantigen/GC01/alleles.txt) "
               "&& pvacseq run neoantigen/GC01/vep_plugins.vcf.gz GC01-TD "
               "\"$ALLELES\" MHCflurry MixMHCpred PRIME BigMHC_EL BigMHC_IM "
               "neoantigen/GC01/run --binding-threshold 500'")
        self.assertEqual(mfr.tool_name(cmd), 'pVACtools (pVACseq)')
        self.assertIn('Hurt', mfr.citation_for(cmd))

    def test_pvacfuse_resolves_to_pvactools_not_helper_script(self):
        cmd = ('pixi run --manifest-path envs/pvac/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "python /repo/scripts/manta_to_arriba.py --vcf in.vcf.gz "
               "--output f.tsv 2> logs/x.log && python "
               "/repo/scripts/pvac_alleles.py --out alleles.txt && "
               "pvacfuse run f.tsv GC01 \"$ALLELES\" MHCflurry MixMHCpred "
               "PRIME BigMHC_EL BigMHC_IM fuse_run --binding-threshold 500'")
        self.assertEqual(mfr.tool_name(cmd), 'pVACtools (pVACfuse)')
        self.assertIn('Hurt', mfr.citation_for(cmd))

    def test_predictor_option_values_do_not_hijack_report(self):
        cmd = ('pixi run --manifest-path envs/pvac/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "python /repo/scripts/neoantigen_report.py "
               "--candidates neoantigen/GC01/run/MHC_I.all_epitopes.tsv "
               "--predictors '\''MHCflurry MixMHCpred PRIME BigMHC_EL "
               "BigMHC_IM'\'' --out report/neoantigen.tsv'")
        self.assertEqual(mfr.tool_name(cmd), 'neoantigen_report.py')

    def test_ascat_rscript_still_resolves(self):
        cmd = ('pixi run --manifest-path envs/ascat/pixi.toml bash -c '
               "'set -euo pipefail\n"
               "Rscript /repo/scripts/run_ascat.R --tumor t.bam --out a.tsv'")
        self.assertEqual(mfr.tool_name(cmd), 'ASCAT')

    def test_command_identities_basics(self):
        ids = mfr.command_identities(
            'export FOO=1 && cd x && python3 /a/b.py --x y '
            '&& java -jar /z/picard.jar T')
        self.assertEqual(ids, ['export', 'cd', 'python3', 'b.py',
                               'java', 'picard.jar'])


class SkippedWhenStatus(unittest.TestCase):
    def _run(self, rules_text, checkpoint):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / 'rules' / 'mod.oxoflow', rules_text)
            wf = _write(wd / 'venus.oxoflow',
                        '[[include]]\npath = "rules/mod.oxoflow"\n')
            cp = _write(wd / 'checkpoint.json', json.dumps(checkpoint))
            out = wd / 'methods.md'
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, 'scripts', 'methods_from_rule_runs.py'),
                 '--checkpoint', str(cp),
                 '--rules-dir', str(wd / 'rules'),
                 '--workflow', str(wf),
                 '--output', str(out)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            return out.read_text()

    def _row(self, text, rule):
        for line in text.splitlines():
            if line.startswith(f'| `{rule}` |'):
                return line
        self.fail(f'row {rule} not found')

    def test_gated_off_stale_failed_rr_is_skipped(self):
        rules = ('[[rules]]\nname = "ascat_cohort"\n'
                 'when = "config.x == \'\'"\nshell = "Rscript run_ascat.R"\n')
        cp = {
            'rule_runs': {'ascat_cohort': {'exit_code': 1,
                                           'command': 'Rscript run_ascat.R'}},
            'when_verdicts': {'ascat_cohort': False},
            'completed_rules': [],
        }
        row = self._row(self._run(rules, cp), 'ascat_cohort')
        self.assertIn('skipped (when condition false', row)
        self.assertNotIn('exit 1', row)

    def test_gated_off_stale_success_rr_is_skipped(self):
        rules = ('[[rules]]\nname = "clinical_oncokb_skip"\n'
                 'when = "config.t == \'\'"\nshell = "mkdir -p logs && cp a b"\n')
        cp = {
            'rule_runs': {'clinical_oncokb_skip': {
                'exit_code': 0, 'command': 'mkdir -p logs && cp a b'}},
            'when_verdicts': {'clinical_oncokb_skip': False},
            'completed_rules': [],
        }
        row = self._row(self._run(rules, cp), 'clinical_oncokb_skip')
        self.assertIn('skipped (when condition false', row)
        self.assertNotIn('success', row)

    def test_gated_off_no_rr_is_skipped_not_missing(self):
        rules = ('[[rules]]\nname = "hla_loh_cohort"\n'
                 'when = "config.y == \'\'"\nshell = "python hla_loh_join.py"\n')
        cp = {
            'rule_runs': {},
            'when_verdicts': {'hla_loh_cohort': False},
            'completed_rules': [],
        }
        row = self._row(self._run(rules, cp), 'hla_loh_cohort')
        self.assertIn('skipped (when condition false', row)
        self.assertNotIn('no checkpoint record', row)

    def test_stale_false_but_completed_rule_stays_success(self):
        rules = ('[[rules]]\nname = "icb_linkage_page"\n'
                 'shell = "python icb_linkage_page.py"\n')
        cp = {
            'rule_runs': {'icb_linkage_page': {
                'exit_code': 0, 'command': 'python icb_linkage_page.py'}},
            'when_verdicts': {'icb_linkage_page': False},
            'completed_rules': ['icb_linkage_page'],
        }
        row = self._row(self._run(rules, cp), 'icb_linkage_page')
        self.assertIn('✓ success', row)
        self.assertNotIn('skipped', row)

    def test_mixed_instances_active_and_skipped(self):
        rules = ('[[rules]]\nname = "pvacseq_run"\n'
                 'when = "config.z != \'\'"\n'
                 'shell = "pvacseq run a b"\n')
        cp = {
            'rule_runs': {
                'pvacseq_run_GC01': {'exit_code': 0,
                                     'command': 'pvacseq run a b'},
                'pvacseq_run_GC02': {'exit_code': 0,
                                     'command': 'pvacseq run a b'},
            },
            'when_verdicts': {'pvacseq_run_GC01': True,
                              'pvacseq_run_GC02': False},
            'completed_rules': ['pvacseq_run_GC01'],
        }
        row = self._row(self._run(rules, cp), 'pvacseq_run')
        self.assertIn('✓ success (1 instance(s))', row)
        self.assertIn('1 skipped (when false)', row)

    def test_stale_cancelled_rr_on_completed_rule_is_success(self):
        # Regression (2026-12-20): an earlier aborted invocation left a
        # cancelled rule_runs record; a later run settled the rule via an
        # outputs-up-to-date skip (checkpoint now lists it in
        # completed_rules, no --provenance so no command was recorded).
        rules = ('[[rules]]\nname = "msisensor_scan"\n'
                 'shell = "msisensor-pro scan -d a -o b"\n')
        cp = {
            'rule_runs': {'msisensor_scan': {
                'status': 'cancelled',
                'skip_reason': "run aborted before this rule finished"}},
            'when_verdicts': {},
            'completed_rules': ['msisensor_scan'],
            'skipped_attempts': {'msisensor_scan': 'outputs up-to-date'},
        }
        row = self._row(self._run(rules, cp), 'msisensor_scan')
        self.assertIn('\u2713 success (1 instance(s))', row)
        self.assertNotIn('cancelled', row)
        # The tool is still attributed from the workflow template.
        self.assertIn('MSIsensor-pro', row)
        self.assertIn('Jia et al. 2020', row)

    def test_cancelled_rr_not_completed_stays_cancelled(self):
        rules = ('[[rules]]\nname = "msisensor_scan"\n'
                 'shell = "msisensor-pro scan -d a -o b"\n')
        cp = {
            'rule_runs': {'msisensor_scan': {
                'status': 'cancelled',
                'skip_reason': "run aborted before this rule finished"}},
            'when_verdicts': {},
            'completed_rules': [],
            'skipped_attempts': {},
        }
        row = self._row(self._run(rules, cp), 'msisensor_scan')
        self.assertIn('cancelled (1/1 instance(s)', row)

    def test_no_verdict_no_rr_stays_no_checkpoint_record(self):
        rules = ('[[rules]]\nname = "qc_fastp"\n'
                 'shell = "fastp -i a -o b"\n')
        cp = {'rule_runs': {}, 'when_verdicts': {}, 'completed_rules': []}
        row = self._row(self._run(rules, cp), 'qc_fastp')
        self.assertIn('no checkpoint record', row)


class Audit20261216Fixes(unittest.TestCase):
    def test_bound_expand_rule_rejects_stale_suffix(self):
        manifest = {"m": [
            {"name": "neoantigen_cohort", "expand_inputs": {
                "pattern": "neoantigen/{pair_id}.summary.tsv",
                "variables": {"pair_id": "config.pairs_list"}},
             "output": ["report/neoantigen_cohort.tsv"],
             "shell": "python collect_neoantigen.py"},
            {"name": "neoantigen_cohort_paired", "shell": "echo x"},
        ]}
        got = mfr._attribute_keys(
            ["neoantigen_cohort", "neoantigen_cohort_paired"], manifest)
        self.assertEqual(got.get("neoantigen_cohort"),
                         ["neoantigen_cohort"])
        self.assertEqual(got.get("neoantigen_cohort_paired"),
                         ["neoantigen_cohort_paired"])
        # a truly instantiated rule still accepts its instance suffix
        manifest["m"].append({
            "name": "gather_chr_vcfs",
            "expand_inputs": {
                "pattern": "vcf.raw/{pair_id}/{chrom}.vcf.gz",
                "variables": {"chrom": "config.chromosomes"}},
            "output": ["vcf.raw/{pair_id}.vcf.gz"],
            "shell": "bcftools concat {input}"})
        got2 = mfr._attribute_keys(
            ["neoantigen_cohort", "neoantigen_cohort_paired",
             "gather_chr_vcfs_GC01"], manifest)
        self.assertEqual(got2.get("gather_chr_vcfs"),
                         ["gather_chr_vcfs_GC01"])

    def test_probe_substitutes_input_and_config(self):
        rule = {"name": "ascat_paired",
                "input": ["{config.venus_tools}/a.py", "b", "/x/run_ascat.R"],
                "shell": "Rscript {input[2]} --in {config.pon}"}
        probe = mfr._probe_cmd(rule, {"pon": "/ref/pon.vcf"})
        self.assertIn("/x/run_ascat.R", probe)
        self.assertNotIn("{input[2]}", probe)
        self.assertIn("/ref/pon.vcf", probe)
        self.assertEqual(mfr.tool_name(probe), "ASCAT")

    def test_cancelled_record_not_counted_failed(self):
        self.assertEqual(mfr._rec_state(
            {"status": "cancelled", "skip_reason": "aborted"}), "cancelled")
        self.assertEqual(mfr._rec_state({"exit_code": 0}), "success")
        self.assertEqual(mfr._rec_state({"exit_code": 1}), "failed")

    def test_vep_perl_requires_option_not_substring(self):
        rs = ("vep --input_file a.vcf --json_cache /c --output_file "
              "/logs/vep_cache_perl.out")
        self.assertEqual(mfr.tool_name(rs), "vep-rs")
        perl = ("perl /opt/vep/vep --dir_cache /ref/vep_cache_perl "
                "--dir_plugins /ref/vep_plugins --input_file a.vcf")
        self.assertEqual(mfr.tool_name(perl), "Ensembl VEP (Perl)")
        rs2 = ("vep --dir_cache /ref/vep_cache --json_cache /ref/jc "
               "--dir_plugins_like_name /x")
        self.assertEqual(mfr.tool_name(rs2), "vep-rs")

    def test_interp_skips_option_values_and_quotes(self):
        ids = mfr.command_identities(
            "python3 -W ignore /a/s.py --x 'a && b' && echo done")
        self.assertEqual(ids, ["python3", "s.py", "echo"])
        self.assertEqual(
            mfr.tool_name("python3 -W ignore /a/msi_frameshift_join.py --o y"),
            "msi_frameshift_join.py")
        # quoted separator does not split
        self.assertEqual(
            mfr.command_identities("echo 'a; b' && fastp -i a -o b"),
            ["echo", "fastp"])

    def test_pixi_wrapped_quoted_escape_restored(self):
        # Real engine checkpoint shape: outer bash -c single-quoted with
        # POSIX '\'' escapes around inner quoted paths.
        cmd = ("pixi run --manifest-path envs/qc/pixi.toml bash -c "
               "'set -euo pipefail\n"
               "mkdir -p '\\''qc/trim'\\''\n"
               "mkdir -p qc/trim logs/fastp && fastp --in1 a --in2 b "
               "--out1 c --out2 d 2> logs/fastp/fastp.log'")
        inner = mfr.unwrap_bash_c(cmd)
        self.assertIn("mkdir -p 'qc/trim'", inner)
        self.assertEqual(mfr.tool_name(cmd), "fastp")
        self.assertEqual(
            mfr.command_identities(inner), ["mkdir", "mkdir", "fastp"])


class VersionsTable(unittest.TestCase):
    def test_predictor_versions_present(self):
        names = {t for t, _, _ in mfr.VERIFIED_VERSIONS}
        for t in ('PRIME', 'MixMHCpred', 'MixMHC2pred', 'BigMHC',
                  'MHCnuggetsII'):
            self.assertIn(t, names)

    def test_version_citations_resolve(self):
        cited = {meta[0]: meta[1] for meta in mfr.TOOL_META.values()}
        cited.update(mfr.VERSION_CITATIONS)
        self.assertIn('McLaren', cited.get('Ensembl VEP (Perl)', ''))
        self.assertIn('Hurt', cited.get('pvactools', ''))
        self.assertIn('Luo', cited.get('SpecHLA', ''))
        self.assertIn('CIViC', cited.get('CIViC', ''))
        self.assertIn('Gfeller', cited.get('PRIME', ''))
        self.assertIn('Tadros', cited.get('MixMHCpred', ''))
        self.assertIn('Albert', cited.get('BigMHC', ''))
        self.assertIn('Jia', cited.get('MSIsensor-pro', ''))

    def test_msisensor_pro_version_row_cited(self):
        # The version table must name the tool MSIsensor-pro and inherit the
        # Jia et al. 2020 citation from TOOL_META.
        names = {t for t, _, _ in mfr.VERIFIED_VERSIONS}
        self.assertIn('MSIsensor-pro', names)
        self.assertNotIn('MSIsensor', names)

    def test_no_stdout_mined_bogus_version_rows(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / 'rules' / 'mod.oxoflow',
                   '[[rules]]\nname = "ampliconsuite"\n'
                   'shell = "AmpliconSuite-pipeline.py -s x"\n')
            wf = _write(wd / 'venus.oxoflow',
                        '[[include]]\npath = "rules/mod.oxoflow"\n')
            cp = _write(wd / 'checkpoint.json', json.dumps({
                'rule_runs': {'ampliconsuite_GC01': {
                    'exit_code': 0,
                    'command': 'AmpliconSuite-pipeline.py -s x',
                    'stdout_tail': 'AmpliconArchitect version 1.6.r1\n'
                                   'Python version 3.12.15\n'}},
                'when_verdicts': {},
                'completed_rules': ['ampliconsuite_GC01'],
            }))
            out = wd / 'methods.md'
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, 'scripts', 'methods_from_rule_runs.py'),
                 '--checkpoint', str(cp),
                 '--rules-dir', str(wd / 'rules'),
                 '--workflow', str(wf),
                 '--output', str(out)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = out.read_text()
            self.assertNotIn('1.6.r1', text)
            self.assertNotIn('3.12.15', text)
            self.assertNotIn('captured from run stdout', text)


class ShortenCmd(unittest.TestCase):
    def test_whitespace_collapsed(self):
        self.assertEqual(mfr.shorten_cmd("a   b\n\tc"), "a b c")

    def test_short_command_unchanged(self):
        self.assertEqual(mfr.shorten_cmd("samtools sort a", width=240),
                         "samtools sort a")

    def test_width_truncation(self):
        out = mfr.shorten_cmd("x" * 100, width=20)
        self.assertEqual(len(out), 20)
        self.assertTrue(out.endswith("..."))


class MainFatal(unittest.TestCase):
    def test_empty_manifest_returns_2_and_writes_nothing(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            # workflow present but points at a nonexistent include ->
            # manifest resolves to 0 rules.
            wf = _write(wd / "venus.oxoflow",
                        '[[include]]\npath = "rules/missing.oxoflow"\n')
            cp = _write(wd / "checkpoint.json",
                        json.dumps({"rule_runs": {}}))
            out = wd / "methods.md"
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "methods_from_rule_runs.py"),
                 "--checkpoint", str(cp),
                 "--rules-dir", str(wd / "rules"),
                 "--workflow", str(wf),
                 "--output", str(out)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 2)
            self.assertIn("FATAL", proc.stderr)
            self.assertFalse(out.exists())

    def test_success_writes_methods(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            _write(wd / "rules" / "qc.oxoflow", RULE_A)
            wf = _write(wd / "venus.oxoflow",
                        '[[include]]\npath = "rules/qc.oxoflow"\n')
            cp = _write(wd / "checkpoint.json", json.dumps({
                "rule_runs": {"qc_fastp": {"exit_code": 0,
                                           "command": "fastp -i a -o b"}}}))
            out = wd / "methods.md"
            proc = subprocess.run(
                [sys.executable,
                 os.path.join(REPO, "scripts", "methods_from_rule_runs.py"),
                 "--checkpoint", str(cp),
                 "--rules-dir", str(wd / "rules"),
                 "--workflow", str(wf),
                 "--output", str(out)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = out.read_text()
            self.assertIn("qc_fastp", text)
            self.assertIn("Methods (generated from actual pipeline execution)",
                          text)


def _capture_stderr(fn):
    import io
    import contextlib
    buf = io.StringIO()
    with contextlib.redirect_stderr(buf):
        fn()
    return buf.getvalue()


if __name__ == "__main__":
    unittest.main(verbosity=2)
