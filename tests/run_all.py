#!/usr/bin/env python3
"""Run every offline test file (tests/test_*.py), one subprocess each.

A hard crash (segfault / SystemExit) in one file never masks the others.
Files whose third-party imports are absent are reported SKIP, not FAIL: the
pandas/numpy/scipy/pysam-dependent suites are optional locally but present in CI.

Per-test unittest skips inside a file (e.g. ScrnaCorroborationTest without h5py)
are surfaced with their skip reasons and counted, and also counted in the final
summary, instead of being hidden behind a bare "OK" summary line.

Exit 0 when every file passed or was skipped; 1 on any failure, or with
--strict-skips (CI) on any skipped file or skipped test.

Run: python3 tests/run_all.py [--strict-skips]
"""
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent

# Test file -> third-party imports it needs (skip cleanly if absent).
# test_neoantigen needs only stdlib at import time (it imports h5py lazily inside
# ScrnaCorroborationTest and self-skips its h5ad fixtures via unittest.SkipTest if
# h5py is absent), so it runs its stdlib-only tests everywhere. CI installs h5py
# and runs with --strict-skips so a silent h5py skip fails instead of passing.
OPTIONAL_DEPS = {
    "test_clinical_interpret.py": ["pandas"],
    "test_clinical_cnv.py": ["pandas"],
    "test_clinical_sv.py": ["pandas", "pysam"],
    "test_clinical_tier.py": ["pandas", "pysam"],
    # The subprocess test drives scripts/clinical_tier.py, which imports pandas
    # and pysam; without them the child exits ModuleNotFoundError.
    "test_clinical_tier_tumor_id.py": ["pandas", "pysam"],
    "test_sbs96_fit.py": ["numpy", "scipy"],
}


def _missing(mods):
    out = []
    for m in mods:
        try:
            __import__(m)
        except ImportError:
            out.append(m)
    return out


# Verbose unittest emits e.g. "test_x (mod.C) ... skipped 'reason'".
SKIP_LINE_RE = re.compile(r"^(?P<test>\S+)\s+\([^)]*\) \.\.\. skipped (?P<reason>.*)$")


def _skipped_info(stderr):
    """Return (skip_count, [(test, reason), ...]) reported by unittest on stderr."""
    reasons = []
    for line in stderr.splitlines():
        m = SKIP_LINE_RE.match(line.strip())
        if m:
            reasons.append((m.group("test"), m.group("reason")))
    reported = re.findall(r"\(skipped=(\d+)\)", stderr)
    count = max([int(n) for n in reported] + [len(reasons)])
    return count, reasons


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    strict_skips = "--strict-skips" in argv
    failed = []
    skipped_files = []
    total = 0
    total_skipped_tests = 0
    for f in sorted(HERE.glob("test_*.py")):
        if f.name == "run_all.py":
            continue
        total += 1
        missing = _missing(OPTIONAL_DEPS.get(f.name, []))
        if missing:
            print(f"SKIP {f.name}: missing {', '.join(missing)}")
            skipped_files.append(f.name)
            continue
        proc = subprocess.run(
            [sys.executable, str(f)], capture_output=True, text=True, cwd=REPO)
        tail = proc.stderr.strip().splitlines()
        summary = tail[-1] if tail else ""
        skip_count, reasons = _skipped_info(proc.stderr)
        total_skipped_tests += skip_count
        for test, reason in reasons:
            print(f"  TEST-SKIP {f.name}: {test} -> {reason}")
        skip_suffix = "" if f"skipped={skip_count}" in summary else f" (skipped={skip_count})"
        if proc.returncode == 0 and not (strict_skips and skip_count):
            print(f"PASS {f.name}: {summary}{skip_suffix}")
        elif proc.returncode == 0:
            print(f"SKIP-FAIL {f.name}: {summary}{skip_suffix} not allowed by --strict-skips")
            sys.stdout.write(proc.stdout)
            sys.stdout.write(proc.stderr)
            failed.append(f.name)
        else:
            print(f"FAIL {f.name}: {summary} (skipped={skip_count})")
            sys.stdout.write(proc.stdout)
            sys.stdout.write(proc.stderr)
            failed.append(f.name)
    clean = total - len(failed)
    print(f"\n{clean}/{total} file(s) clean; skipped_files={len(skipped_files)} "
          f"skipped_tests={total_skipped_tests}")
    if skipped_files:
        print("Skipped files: " + ", ".join(skipped_files))
    if failed and strict_skips:
        print("Failed files: " + ", ".join(failed))
    if strict_skips and (failed or skipped_files or total_skipped_tests):
        return 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
