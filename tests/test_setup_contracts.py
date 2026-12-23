#!/usr/bin/env python3
"""Regression guards for the fresh-clone setup path and portable docs/scripts.

Covers the usability-review follow-ups: README cohort-sheet examples are
uniform TSV, documented executable scripts carry executable bits and valid
shebangs, the portable reference-preparation scripts work with relative paths
from a fresh checkout, the BigMHC shim exists and pins its resource flags, and
stale provenance/doc claims stay fixed.

Run: python3 tests/test_setup_contracts.py   (stdlib only)
"""
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import tomllib
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
_SYSTEM_PATH = os.pathsep.join(["/usr/bin", "/bin"])


def _write_exec(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    os.chmod(path, 0o755)


def _isolated_env(sandbox, stubs, extra=None, path=None):
    home = sandbox / "home"
    tmp = sandbox / "tmp"
    home.mkdir(exist_ok=True)
    tmp.mkdir(exist_ok=True)
    env = {
        "HOME": str(home),
        "TMPDIR": str(tmp),
        # Controlled PATH: test stubs + standard POSIX utilities only. Never
        # append the host PATH, so host-installed tools (e.g. bigmhc_predict,
        # mhcflurry-downloads) cannot leak into offline sandbox tests.
        "PATH": path if path is not None else str(stubs) + os.pathsep + _SYSTEM_PATH,
        "LC_ALL": "C",
    }
    if extra:
        env.update(extra)
    return env


def _core_bin(sandbox, names=("bash", "dirname")):
    """Create a minimal PATH directory with only the named system utilities."""
    core = sandbox / "corebin"
    core.mkdir(exist_ok=True)
    for name in names:
        target = shutil.which(name, path=_SYSTEM_PATH)
        if target is None:
            raise unittest.SkipTest(f"required system utility missing: {name}")
        link = core / name
        if not link.exists():
            os.symlink(target, link)
    return core


class ReadmeExamples(unittest.TestCase):
    def test_tsv_examples_are_uniform_and_tumor_only_keeps_empty_field(self):
        text = (REPO / "README.md").read_text()
        blocks = re.findall(r"^```tsv\n(.*?)^```$", text, re.S | re.M)
        self.assertGreaterEqual(len(blocks), 3)
        pair_blocks = []
        for block in blocks:
            rows = block.splitlines()
            self.assertTrue(rows, "empty tsv example")
            widths = {len(row.split("\t")) for row in rows}
            self.assertEqual(len(widths), 1,
                             f"non-uniform TSV example: {rows!r}")
            if rows[0].split("\t")[:3] == ["pair_id", "experiment", "control"]:
                self.assertEqual(widths, {3}, rows)
                pair_blocks.append(rows)
        self.assertGreaterEqual(len(pair_blocks), 2,
                                "paired and tumor-only pair examples must be separate")
        for rows in pair_blocks:
            body = rows[1:]
            controls = [row.split("\t")[2] for row in body]
            paired = [c for c in controls if c]
            tumor_only = [c for c in controls if not c]
            # Each example is homogeneous: no mixing paired + tumor-only rows.
            self.assertTrue(paired == controls or tumor_only == controls, rows)
            for row, control in zip(body, controls):
                if control == "":
                    self.assertTrue(row.endswith("\t"),
                                    f"empty control field lacks trailing tab: {row!r}")
        # At least one example must actually show a tumor-only row.
        self.assertTrue(any(
            any(row.split("\t")[2] == "" for row in rows[1:])
            for rows in pair_blocks))

    def test_shipped_cohort_sheets_are_uniform_three_column_tsv(self):
        for name, cols in (("pairs.tsv", ["pair_id", "experiment", "control"]),
                           ("groups.tsv", ["name", "samples", "assay"])):
            rows = (REPO / "config" / name).read_text().splitlines()
            self.assertEqual(rows[0].split("\t"), cols, name)
            for row in rows[1:]:
                self.assertEqual(len(row.split("\t")), 3, f"{name}: {row!r}")


class DocumentedScripts(unittest.TestCase):
    def _documented_scripts(self):
        refs = set()
        docs = [REPO / "README.md"] + sorted((REPO / "docs").glob("*.md"))
        for p in docs:
            for m in re.findall(
                    r"scripts/[A-Za-z0-9_./-]+\.[A-Za-z0-9]+", p.read_text()):
                refs.add(m)
        return sorted(refs)

    def test_documented_and_all_shell_scripts_are_executable(self):
        scripts = set(self._documented_scripts())
        scripts.update(f"scripts/{p.name}" for p in (REPO / "scripts").glob("*.sh"))
        for required in ("scripts/annotate_cnv_reference.py",
                         "scripts/bootstrap_envs.sh",
                         "scripts/prepare_clinical_kb.sh",
                         "scripts/prepare_trust4_ref.sh",
                         "scripts/prepare_neoantigen_ref.sh",
                         "scripts/prepare_bigmhc_shim.sh"):
            self.assertIn(required, scripts)
        for rel in sorted(scripts):
            path = REPO / rel
            self.assertTrue(path.is_file(), f"documented script missing: {rel}")
            mode = path.stat().st_mode
            self.assertTrue(mode & stat.S_IXUSR, f"{rel} is not executable")
            first = path.read_text().splitlines()[0]
            if path.suffix == ".py":
                self.assertIn("python3", first,
                              f"{rel} shebang must use python3, got {first!r}")
            elif path.suffix == ".sh":
                self.assertRegex(first, r"^#!.*\b(?:ba)?sh\b",
                                 f"{rel} has no shell shebang: {first!r}")
        if (REPO / ".git").exists() and shutil.which("git"):
            for rel in sorted(scripts):
                out = subprocess.run(
                    ["git", "ls-files", "-s", "--", rel], cwd=REPO,
                    capture_output=True, text=True, check=True).stdout.strip()
                if out:
                    self.assertTrue(out.startswith("100755 "),
                                    f"git mode is not 100755 for {rel}: {out[:6]}")

    def test_annotate_cnv_reference_runs_directly_via_python3(self):
        with tempfile.TemporaryDirectory(prefix="venus-annot-") as td:
            td = Path(td)
            sandbox = td / "sb"
            stubs = sandbox / "bin"
            sandbox.mkdir(parents=True)
            stubs.mkdir()
            args_log = td / "python.args"
            _write_exec(stubs / "python3", (
                "#!/bin/sh\n"
                "printf '%s\\n' \"$@\" > \"$PY_ARGS_LOG\"\n"
            ))
            env = _isolated_env(sandbox, stubs, {"PY_ARGS_LOG": str(args_log)})
            script = REPO / "scripts" / "annotate_cnv_reference.py"
            p = subprocess.run([str(script), "ref.cnn", "genes.bed"],
                               env=env, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertEqual(args_log.read_text().splitlines(),
                             [str(script), "ref.cnn", "genes.bed"])

    def test_pvacview_command_uses_manifest_path(self):
        readme = (REPO / "README.md").read_text()
        self.assertIn(
            "pixi run --manifest-path envs/pvac/pixi.toml -- pvacview", readme)
        self.assertNotIn("pixi run -e envs/pvac", readme)

    def test_bigmhc_shim_is_documented(self):
        for rel in ("README.md", "docs/refdata.md"):
            text = (REPO / rel).read_text()
            self.assertIn("scripts/prepare_bigmhc_shim.sh", text, rel)


class BootstrapEnvScript(unittest.TestCase):
    def test_direct_invocation_and_pvac_opt_in_gate(self):
        with tempfile.TemporaryDirectory(prefix="venus-boot-") as td:
            td = Path(td)
            sandbox = td / "sb"
            stubs = sandbox / "bin"
            sandbox.mkdir(parents=True)
            stubs.mkdir()
            _write_exec(stubs / "pixi", (
                "#!/bin/sh\n"
                "printf '%s\\n' \"$*\" >> \"$PIXI_LOG\"\n"
            ))
            repo = td / "repo"
            (repo / "scripts").mkdir(parents=True)
            shutil.copy2(REPO / "scripts" / "bootstrap_envs.sh",
                         repo / "scripts" / "bootstrap_envs.sh")
            os.chmod(repo / "scripts" / "bootstrap_envs.sh", 0o755)
            for mod in ("amplicon", "pvac"):
                d = repo / "envs" / mod
                d.mkdir(parents=True)
                (d / "pixi.toml").write_text("[workspace]\nname = \"%s\"\n" % mod)
            log = td / "pixi.log"
            env = _isolated_env(sandbox, stubs, {"PIXI_LOG": str(log)})

            p = subprocess.run([str(repo / "scripts" / "bootstrap_envs.sh")],
                               cwd=repo, env=env, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn("pvac: skipped", p.stdout)
            calls = log.read_text().splitlines()
            self.assertEqual(len(calls), 1)
            self.assertIn("envs/amplicon/pixi.toml", calls[0])

            p = subprocess.run([str(repo / "scripts" / "bootstrap_envs.sh"), "pvac"],
                               cwd=repo, env=env, capture_output=True, text=True)
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("bigmhc_src is missing", p.stderr)

            (repo / "envs" / "pvac" / "refdata" / "bigmhc_src").mkdir(parents=True)
            p = subprocess.run([str(repo / "scripts" / "bootstrap_envs.sh"), "pvac"],
                               cwd=repo, env=env, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn("envs/pvac/pixi.toml", log.read_text().splitlines()[-1])


class ClinicalKbPrep(unittest.TestCase):
    def test_relative_default_parses_json_and_reports_canonical_path(self):
        with tempfile.TemporaryDirectory(prefix="venus-kb-") as td:
            td = Path(td)
            sandbox = td / "sb"
            stubs = sandbox / "bin"
            sandbox.mkdir(parents=True)
            stubs.mkdir()
            _write_exec(stubs / "python3", (
                "#!/bin/sh\n"
                f"exec \"{sys.executable}\" \"$@\"\n"
            ))
            log = td / "curl.log"
            _write_exec(stubs / "curl", (
                "#!/bin/sh\n"
                "printf '%s\\n' \"$*\" >> \"$CURL_LOG\"\n"
                "next=0; out=\"\"\n"
                "for a in \"$@\"; do\n"
                "  if [ \"$next\" = 1 ]; then out=\"$a\"; next=0; continue; fi\n"
                "  case \"$a\" in -o) next=1;; esac\n"
                "done\n"
                "if [ -n \"$out\" ]; then\n"
                "  d=$(dirname \"$out\")\n"
                "  [ -d \"$d\" ] || { echo \"curl: (23) Failed writing body: no dir $d\" >&2; exit 23; }\n"
                "  printf 'dummy\\n' > \"$out\"\n"
                "else\n"
                "  printf '%s\\n' '{\"data\":{\"dataReleases\":["
                "{\"name\":\"nightly\",\"variantTsv\":{\"path\":\"/x/n1.tsv\"},"
                "\"acceptedEvidenceTsv\":{\"path\":\"/x/n2.tsv\"},"
                "\"acceptedAssertionTsv\":{\"path\":\"/x/n3.tsv\"}},"
                "{\"name\":\"REL-2026-10\","
                "\"variantTsv\":{\"path\":\"/files/REL-2026-10-VariantSummaries.tsv\"},"
                "\"acceptedEvidenceTsv\":{\"path\":\"/files/REL-2026-10-AcceptedClinicalEvidenceSummaries.tsv\"},"
                "\"acceptedAssertionTsv\":{\"path\":\"/files/REL-2026-10-AcceptedAssertionSummaries.tsv\"}}"
                "]}}'\n"
                "fi\n"
            ))
            _write_exec(stubs / "bcftools", (
                "#!/bin/sh\n"
                "out=\"\"; prev=\"\"; last=\"\"\n"
                "for a in \"$@\"; do\n"
                "  if [ \"$prev\" = \"-o\" ]; then out=\"$a\"; fi\n"
                "  prev=\"$a\"; last=\"$a\"\n"
                "done\n"
                "if [ -n \"$out\" ]; then printf 'dummy\\n' > \"$out\"; "
                "else printf 'dummy\\n' > \"$last.tbi\"; fi\n"
            ))
            wd = td / "repo"
            (wd / "scripts").mkdir(parents=True)
            shutil.copy2(REPO / "scripts" / "prepare_clinical_kb.sh",
                         wd / "scripts" / "prepare_clinical_kb.sh")
            os.chmod(wd / "scripts" / "prepare_clinical_kb.sh", 0o755)
            env = _isolated_env(sandbox, stubs, {"CURL_LOG": str(log)})

            script = wd / "scripts" / "prepare_clinical_kb.sh"
            p = subprocess.run([str(script)], cwd=wd, env=env,
                               capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            kb = (wd / "refdata" / "clinical_kb").resolve()
            for name in ("REL-2026-10-VariantSummaries.tsv",
                         "REL-2026-10-AcceptedClinicalEvidenceSummaries.tsv",
                         "REL-2026-10-AcceptedAssertionSummaries.tsv",
                         "clinvar.vcf.gz", "clinvar.chr.vcf.gz",
                         "clinvar.chr.vcf.gz.tbi", ".civic_tag"):
                self.assertTrue((kb / name).is_file(), name)
            self.assertEqual((kb / ".civic_tag").read_text(), "REL-2026-10")
            self.assertIn(f'civic_variant_tsv   = "{kb}/REL-2026-10-VariantSummaries.tsv"',
                          p.stdout)
            self.assertIn(f'clinvar_vcf         = "{kb}/clinvar.chr.vcf.gz"',
                          p.stdout)
            self.assertIn("Update venus.oxoflow [config]", p.stdout)
            # Shared /tmp map file must not be left behind; TMPDIR stays clean.
            self.assertEqual(list((sandbox / "tmp").iterdir()), [])
            script_text = (REPO / "scripts" /
                           "prepare_clinical_kb.sh").read_text()
            self.assertNotIn("/tmp/clinvar_chr_map.txt", script_text)
            self.assertIn("mktemp", script_text)

            # Fast path: second run is a no-op (no curl calls).
            log.unlink()
            p2 = subprocess.run([str(script)], cwd=wd, env=env,
                                capture_output=True, text=True)
            self.assertEqual(p2.returncode, 0, p2.stderr)
            self.assertIn("KB already complete for tag REL-2026-10", p2.stdout)
            self.assertFalse(log.exists(), "fast path unexpectedly called curl")

            # Missing clinvar.vcf.gz.tbi must NOT pass the fast path as
            # "complete": the run must re-download the index (fail-closed
            # rebuild) instead of reporting KB complete. Regression for the
            # fast path that only checked the .vcf.gz files.
            log.unlink(missing_ok=True)
            (kb / "clinvar.vcf.gz.tbi").unlink()
            p3 = subprocess.run([str(script)], cwd=wd, env=env,
                                capture_output=True, text=True)
            self.assertEqual(p3.returncode, 0, p3.stderr)
            self.assertNotIn("KB already complete", p3.stdout,
                             "fast path accepted a KB with a missing .tbi")
            self.assertTrue((kb / "clinvar.vcf.gz.tbi").is_file(),
                            "deleted clinvar.vcf.gz.tbi was not restored")
            downloads = log.read_text()
            self.assertIn("-o clinvar.vcf.gz.tbi", downloads,
                          "index not re-downloaded via curl")

            # Missing clinvar.chr.vcf.gz.tbi must be rebuilt too: the
            # workflow requires {config.clinvar_vcf}.tbi.
            log.unlink()
            (kb / "clinvar.chr.vcf.gz.tbi").unlink()
            p4 = subprocess.run([str(script)], cwd=wd, env=env,
                                capture_output=True, text=True)
            self.assertEqual(p4.returncode, 0, p4.stderr)
            self.assertNotIn("KB already complete", p4.stdout)
            self.assertTrue((kb / "clinvar.chr.vcf.gz.tbi").is_file(),
                            "deleted clinvar.chr.vcf.gz.tbi was not rebuilt")
            self.assertIn("rebuilding clinvar.chr.vcf.gz.tbi", p4.stdout)
            # TMPDIR stays clean across all runs (map file cleanup trap).
            self.assertEqual(list((sandbox / "tmp").iterdir()), [])

            # Both indexes present again: fast path is restored.
            p5 = subprocess.run([str(script)], cwd=wd, env=env,
                                capture_output=True, text=True)
            self.assertEqual(p5.returncode, 0, p5.stderr)
            self.assertIn("KB already complete for tag REL-2026-10", p5.stdout)


class Trust4RefPrep(unittest.TestCase):
    def test_relative_paths_survive_cd_into_pixi_env(self):
        with tempfile.TemporaryDirectory(prefix="venus-t4-") as td:
            td = Path(td)
            sandbox = td / "sb"
            stubs = sandbox / "bin"
            sandbox.mkdir(parents=True)
            stubs.mkdir()
            _write_exec(stubs / "curl", (
                "#!/bin/sh\n"
                "next=0; out=\"\"\n"
                "for a in \"$@\"; do\n"
                "  if [ \"$next\" = 1 ]; then out=\"$a\"; next=0; continue; fi\n"
                "  case \"$a\" in -o) next=1;; esac\n"
                "done\n"
                "[ -n \"$out\" ] || { echo 'curl: no output' >&2; exit 2; }\n"
                "d=$(dirname \"$out\")\n"
                "[ -d \"$d\" ] || { echo \"curl: (23) Failed writing body: no dir $d\" >&2; exit 23; }\n"
                "printf '>HLA-A*01:01\\nACGT\\n' > \"$out\"\n"
            ))
            _write_exec(stubs / "perl", (
                "#!/bin/sh\n"
                "printf '%s\\n' \"$@\" > \"$PERL_ARGS_LOG\"\n"
                "pwd -P > \"$PERL_CWD_LOG\"\n"
                "printf '>HLA-A*01:01\\nACGT\\n'\n"
            ))
            wd = td / "repo"
            (wd / "scripts").mkdir(parents=True)
            (wd / "refdata").mkdir(parents=True)
            shutil.copy2(REPO / "scripts" / "prepare_trust4_ref.sh",
                         wd / "scripts" / "prepare_trust4_ref.sh")
            os.chmod(wd / "scripts" / "prepare_trust4_ref.sh", 0o755)
            (wd / "refdata" / "GRCh38.d1.vd1.fa").write_text(">chr1\nA\n")
            (wd / "refdata" / "gencode.v47.primary_assembly.annotation.gtf").write_text(
                'chr1\tsrc\tgene\t1\t1\t.\t+\t.\tgene_id "g";\n')
            pixi = td / "pixi_env"
            pixi.mkdir()
            (pixi / "BuildDatabaseFa.pl").write_text("stub\n")
            args_log = td / "perl.args"
            cwd_log = td / "perl.cwd"
            env = _isolated_env(sandbox, stubs, {
                "PERL_ARGS_LOG": str(args_log),
                "PERL_CWD_LOG": str(cwd_log),
                "TRUST_REF_DIR": "refdata/trust4",
                "PIXI_TRUST4": str(pixi),
            })
            p = subprocess.run([
                str(wd / "scripts" / "prepare_trust4_ref.sh"),
                "refdata/GRCh38.d1.vd1.fa",
                "refdata/gencode.v47.primary_assembly.annotation.gtf",
            ], cwd=wd, env=env, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            outdir = (wd / "refdata" / "trust4").resolve()
            for name in ("human_IMGT+C.fa", "bcr_tcr_gene_name.txt", "bcrtcr.fa"):
                self.assertTrue((outdir / name).is_file(), name)
            args = args_log.read_text().splitlines()
            self.assertEqual(args[0], "BuildDatabaseFa.pl")
            self.assertEqual(args[1], str((wd / "refdata" / "GRCh38.d1.vd1.fa").resolve()))
            self.assertEqual(args[2], str((wd / "refdata" /
                                           "gencode.v47.primary_assembly.annotation.gtf").resolve()))
            self.assertEqual(args[3], str(outdir / "bcr_tcr_gene_name.txt"))
            self.assertEqual(cwd_log.read_text().strip(), str(pixi.resolve()))
            # Nothing written into the pixi env directory (old relative-cd bug).
            self.assertEqual(sorted(x.name for x in pixi.iterdir()),
                             ["BuildDatabaseFa.pl"])


class NeoantigenRefPrep(unittest.TestCase):
    def test_printed_config_matches_shipped_defaults_and_uses_private_tmp(self):
        with open(REPO / "venus.oxoflow", "rb") as fh:
            venus = tomllib.load(fh)
        cfg = venus["config"]
        with tempfile.TemporaryDirectory(prefix="venus-neo-") as td:
            td = Path(td)
            sandbox = td / "sb"
            stubs = sandbox / "bin"
            sandbox.mkdir(parents=True)
            stubs.mkdir()
            _write_exec(stubs / "spechla", "#!/bin/sh\nexit 0\n")
            mhcflurry_log = td / "mhcflurry.log"
            _write_exec(stubs / "mhcflurry-downloads", (
                "#!/bin/sh\n"
                "printf '%s|%s\\n' \"$*\" \"$MHCFLURRY_DATA_DIR\" "
                ">> \"$MHCFLURRY_LOG\"\n"
                "printf 'stub mhcflurry-downloads %s\\n' \"$*\"\n"
            ))
            wd = td / "repo"
            (wd / "scripts").mkdir(parents=True)
            shutil.copy2(REPO / "scripts" / "prepare_neoantigen_ref.sh",
                         wd / "scripts" / "prepare_neoantigen_ref.sh")
            os.chmod(wd / "scripts" / "prepare_neoantigen_ref.sh", 0o755)
            env = _isolated_env(sandbox, stubs,
                                {"MHCFLURRY_LOG": str(mhcflurry_log)})
            p = subprocess.run([str(wd / "scripts" / "prepare_neoantigen_ref.sh")],
                               cwd=wd, env=env, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            printed = {}
            for line in p.stdout.splitlines():
                m = re.match(r'^([a-z0-9_]+) = "?(.*?)"?$', line)
                if m:
                    printed[m.group(1)] = m.group(2)
            for key in ("neo_predictors", "neo_predictors_seq",
                        "neo_class_ii_epitope_len", "neo_binding_nm",
                        "neo_min_alleles", "neo_tumor_purity",
                        "mhcflurry_data_dir", "vep_plugins_dir",
                        "bigmhc_shim_dir"):
                self.assertIn(key, printed, key)
                self.assertEqual(printed[key], str(cfg[key]), key)
            self.assertNotIn('neo_predictors = "MHCflurry"\n', p.stdout)
            self.assertIn("PREPARE_NEOANTIGEN_DONE", p.stdout)
            self.assertEqual(mhcflurry_log.read_text().splitlines(), [
                "fetch models|refdata/mhcflurry_data",
                "info|refdata/mhcflurry_data",
            ])
            self.assertEqual(list((sandbox / "tmp").iterdir()), [],
                             "shared scratch was not cleaned up")
            script_text = (REPO / "scripts" / "prepare_neoantigen_ref.sh").read_text()
            self.assertNotIn("/tmp/neo_tool_status.tsv", script_text)


class BigMhcShim(unittest.TestCase):
    def test_shim_creation_forwards_with_pinned_flags_and_fails_closed(self):
        with tempfile.TemporaryDirectory(prefix="venus-shim-") as td:
            td = Path(td)
            sandbox = td / "sb"
            stubs = sandbox / "bin"
            sandbox.mkdir(parents=True)
            stubs.mkdir()
            real_bin = td / "pvac_bin"
            real_bin.mkdir()
            args_log = td / "real.args"
            _write_exec(real_bin / "bigmhc_predict", (
                "#!/bin/sh\n"
                "printf '%s\\n' \"$@\" > \"$REAL_ARGS_LOG\"\n"
            ))
            wd = td / "repo"
            (wd / "scripts").mkdir(parents=True)
            shutil.copy2(REPO / "scripts" / "prepare_bigmhc_shim.sh",
                         wd / "scripts" / "prepare_bigmhc_shim.sh")
            os.chmod(wd / "scripts" / "prepare_bigmhc_shim.sh", 0o755)
            env = _isolated_env(sandbox, stubs, {"REAL_ARGS_LOG": str(args_log)})
            p = subprocess.run([str(wd / "scripts" / "prepare_bigmhc_shim.sh")],
                               cwd=wd, env=env, capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            shim = wd / "refdata" / "bin" / "bigmhc_predict"
            self.assertTrue(shim.is_file())
            self.assertTrue(os.access(shim, os.X_OK))
            corebin = _core_bin(sandbox, ("bash", "dirname"))
            env2 = dict(env)
            env2["PATH"] = os.pathsep.join(
                [str(shim.parent), str(real_bin), str(corebin)])
            q = subprocess.run([str(shim), "-m", "EL", "--input", "pep.tsv"],
                               env=env2, capture_output=True, text=True)
            self.assertEqual(q.returncode, 0, q.stderr)
            self.assertEqual(args_log.read_text().splitlines(),
                             ["-m", "EL", "--input", "pep.tsv", "-j", "4", "-b", "2048"])
            # Fail-closed PATH contains only the shim dir + core utilities:
            # no host PATH, so a host bigmhc_predict cannot satisfy the lookup.
            env3 = dict(env)
            env3["PATH"] = os.pathsep.join([str(shim.parent), str(corebin)])
            r = subprocess.run([str(shim), "-m", "EL"], env=env3,
                               capture_output=True, text=True)
            self.assertEqual(r.returncode, 127)
            self.assertIn("no real bigmhc_predict", r.stderr)


class DocsProvenance(unittest.TestCase):
    def test_star_gtf_filename_matches_config_default(self):
        refdata = (REPO / "docs" / "refdata.md").read_text()
        self.assertIn(
            "--sjdbGTFfile refdata/gencode.v47.primary_assembly.annotation.gtf",
            refdata)
        self.assertNotIn("gencode_v47.primary_assembly.annotation.gtf", refdata)

    def test_stale_internal_names_and_disk_guard_claims_are_gone(self):
        files = [REPO / "README.md", REPO / "CHANGELOG.md"] + \
            sorted((REPO / "docs").glob("*.md"))
        for p in files:
            text = p.read_text()
            self.assertNotIn("processed-wsx", text, str(p))
            self.assertNotIn("not yet in a release tag", text, str(p))
        refdata = (REPO / "docs" / "refdata.md").read_text()
        self.assertNotIn("VerifyBamID.linux.x86_64", refdata)
        self.assertIn("extract the binary named `VerifyBamID`", refdata)
        self.assertIn("save it under", refdata)
        self.assertIn("refdata/GRCh38.d1.vd1.fa", refdata)

    def test_requirements_cover_default_on_references(self):
        readme = (REPO / "README.md").read_text()
        for term in ("ASCAT G1000", "AmpliconSuite ecDNA", "CIViC + ClinVar",
                     "VerifyBamID2"):
            self.assertIn(term, readme)
        meta = (REPO / "metadata.json").read_text()
        for term in ("ASCAT G1000", "aa_data_repo", "CIViC + ClinVar",
                     "VerifyBamID2"):
            self.assertIn(term, meta)

    def test_gated_contract_docstring_matches_defaults(self):
        text = (REPO / "tests" / "test_gated_contract.py").read_text()
        self.assertIn('run_neoantigen defaults to "false"', text)
        self.assertNotIn('default to "true" (unchanged production plan)', text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
