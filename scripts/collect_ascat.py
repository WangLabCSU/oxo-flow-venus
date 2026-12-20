#!/usr/bin/env python3
"""Concatenate per-pair ASCAT purity/ploidy tables into one cohort table.

Reads the expanded ascat_paired outputs (ascat/<pair>/purity_ploidy.tsv) and
writes a single header-once TSV so downstream cohort_tables.py /
clinical_report.py consume one file.  Files with the same columns in a
different order are realigned to the first header; files whose column SET
differs fail loudly (never append misaligned values under the wrong header).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", nargs="+", required=True,
                    help="per-pair purity_ploidy.tsv files")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    header: list[str] | None = None
    rows: list[str] = []
    for path in args.inputs:
        lines = Path(path).read_text().splitlines()
        if not lines:
            print(f"[collect_ascat] WARNING empty input {path}", file=sys.stderr)
            continue
        cols = lines[0].split("\t")
        if header is None:
            header = cols
        elif cols != header:
            if set(cols) != set(header):
                print(
                    f"[collect_ascat] ERROR header mismatch in {path}: "
                    f"columns {cols} != expected {header}",
                    file=sys.stderr)
                return 1
            idx = {c: i for i, c in enumerate(cols)}
            print(f"[collect_ascat] realigning column order in {path} to "
                  f"{header}", file=sys.stderr)
            for ln, line in enumerate(lines[1:], 2):
                f = line.split("\t")
                if len(f) != len(cols):
                    print(f"[collect_ascat] ERROR malformed row {ln} in "
                          f"{path}", file=sys.stderr)
                    return 1
                rows.append("\t".join(f[idx[c]] for c in header))
            continue
        for ln, line in enumerate(lines[1:], 2):
            f = line.split("\t")
            if len(f) != len(cols):
                print(f"[collect_ascat] ERROR malformed row {ln} in {path}",
                      file=sys.stderr)
                return 1
            rows.append(line)

    if header is None:
        print("[collect_ascat] no input rows", file=sys.stderr)
        return 1
    Path(args.output).write_text("\n".join(["\t".join(header), *rows]) + "\n")
    print(f"[collect_ascat] {len(rows)} pairs -> {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
