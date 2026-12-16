#!/usr/bin/env python3
"""Run every offline test file (tests/test_*.py), one subprocess each.

A hard crash (segfault / SystemExit) in one file never masks the others.
Files whose third-party imports are absent are reported SKIP, not FAIL: the
pandas/numpy/scipy-dependent suites are optional locally but present in CI.

Exit 0 when every file passed or was skipped; 1 on any failure.

Run: python3 tests/run_all.py
"""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent

# Test file -> third-party imports it needs (skip cleanly if absent).
# test_neoantigen self-skips its h5ad fixtures via unittest.SkipTest, so it
# needs no entry here and runs its stdlib-only tests everywhere.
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


def main():
    failed = []
    total = 0
    for f in sorted(HERE.glob("test_*.py")):
        if f.name == "run_all.py":
            continue
        total += 1
        missing = _missing(OPTIONAL_DEPS.get(f.name, []))
        if missing:
            print(f"SKIP {f.name}: missing {', '.join(missing)}")
            continue
        proc = subprocess.run(
            [sys.executable, str(f)], capture_output=True, text=True, cwd=REPO)
        tail = proc.stderr.strip().splitlines()
        summary = tail[-1] if tail else ""
        if proc.returncode == 0:
            print(f"PASS {f.name}: {summary}")
        else:
            print(f"FAIL {f.name}: {summary}")
            sys.stdout.write(proc.stdout)
            sys.stdout.write(proc.stderr)
            failed.append(f.name)
    print(f"\n{total - len(failed)}/{total} file(s) clean")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
