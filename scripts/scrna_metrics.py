#!/usr/bin/env python3
"""Collect per-sample single-cell metrics into a cohort table.

Two input shapes are supported:

1. Rule invocation (preferred): `--inputs <paths...>` where each path is
   routed by basename —
     * `metrics_summary.xls` in `scrna/count/<sample>/outs/` -> dnbc4tools
       per-sample metrics; sample name taken from the path
       (`.../count/<sample>/outs/metrics_summary.xls`).
     * `<sample>.doublet_ambient.tsv` -> N13 QC summary written by
       scripts/scrna_qc_doublet.R (scDblFinder + DecontX).
2. Explicit form: `--metrics <xls...> --samples <names...>` plus optional
   `--qc <summary tsv...>`; `--samples` entries may be comma-joined because
   oxo-flow interpolates config lists as one comma-joined string.

N13 (audit 20261104): dnbc4tools 3.0 itself has NO ambient-RNA or doublet
fields. When an N13 QC summary is present we report real measurements:
  doublet_pct  = scDblFinder doublet rate (%)
  ambient_pct  = 100 x DecontX median per-cell contamination
  ambient_pct_method = decontx_median_contamination
  ambient_identifiable = "true" only when cosine(ambient profile, mean cell
      profile) < 0.90; "false" when the cosine is >= 0.90 (homogeneous
      sample: ambient profile nearly collinear with the cell profile, so the
      DecontX contamination level is weakly identifiable), and
      "not_assessed(no_cosine)" when the cosine is missing/non-numeric.
Without a QC summary all four columns stay explicit not_assessed markers
(never blank, never zero) so report consumers can tell "never measured"
apart from "measured 0". Every other QC_PROMOTE column for a measured
sample is promoted only when its value is present and finite; a source
NA/NaN covariate stays blank by design (see tests/test_scrna_metrics.py).

Edge cases: `--metrics` without matching `--samples` is an error (exit 1);
values "NA"/"NaN" in the QC summary are treated as missing (not promoted);
an unrecognised basename under `--inputs` is reported and skipped (it does
not abort the cohort table).
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import sys

KEY_ALIASES = {
    "sample": "sample",
    "samplename": "sample",
    "cells": "estimated_cells",
    "estimated_cells": "estimated_cells",
    "estimated_number_of_cell": "estimated_cells",
    "mean_reads_per_cell": "mean_reads_per_cell",
    "mean_umi_counts_per_cell": "mean_umi_per_cell",
    "median_umi_per_cell": "median_umi_per_cell",
    "median_umi_counts_per_cell": "median_umi_per_cell",
    "median_genes_per_cell": "median_genes_per_cell",
    "mean_genes_per_cell": "mean_genes_per_cell",
    "total_genes_detected": "total_genes_detected",
    "sequencing_saturation": "sequencing_saturation",
    "saturation": "sequencing_saturation",
    "fraction_reads_in_cell": "fraction_reads_in_cell",
    "valid_barcodes": "valid_barcodes_pct",
    "valid_barcodes_pct": "valid_barcodes_pct",
    "cdna_valid_barcodes": "valid_barcodes_pct",
    "species": "species",
    "total_reads": "total_reads",
    # N13: future dnbc4tools versions might emit doublet/ambient fields.
    "doublet_pct": "doublet_pct",
    "doublet_rate": "doublet_pct",
    "doublet_fraction": "doublet_pct",
    "predicted_doublets": "doublet_pct",
    "doublet_score": "doublet_score",
    "ambient_pct": "ambient_pct",
    "ambient_rate": "ambient_pct",
    "ambient_fraction": "ambient_pct",
    "ambient_rna_fraction": "ambient_pct",
}

NOT_ASSESSED_DEFAULTS = {
    "doublet_pct": "not_assessed(tool_lacks)",
    "ambient_pct": "not_assessed(tool_lacks)",
    "ambient_pct_method": "not_assessed(tool_lacks)",
    "ambient_identifiable": "not_assessed(no_cosine)",
}

QC_SUFFIX = ".doublet_ambient.tsv"

# N13 QC summary columns promoted into the cohort table (first-seen order
# defines output column order). ambient_pct is derived from
# decontx_contamination_median; the rest are reported verbatim as covariates.
# n_cluster_matched / n_cluster_unmatched expose the cluster.csv coverage of
# the filter barcodes (cluster cosines are computed only on matched cells).
QC_PROMOTE = [
    "n_cells",
    "n_singlet",
    "n_doublet",
    "decontx_contamination_median",
    "decontx_contamination_mean",
    "decontx_contamination_q25",
    "decontx_contamination_q75",
    "n_clusters",
    "n_cluster_matched",
    "n_cluster_unmatched",
    "n_empty_barcodes",
    "n_empty_nonzero",
    "ambient_cell_cosine",
    "ambient_cluster_cosine_median",
    "ambient_cluster_cosine_min",
    "seed",
]

# cosine(ambient, mean cell profile) at/above this is effectively collinear:
# the ambient component is not separable from the cell profile (homogeneous
# sample), so DecontX median contamination is not identifiable.
AMBIENT_IDENTIFIABLE_MAX_COSINE = 0.90

# "7,390" / "1,234.5" / "83.76%" — commas used purely as thousands separators
NUMERIC_RE = re.compile(r"^-?\d{1,3}(,\d{3})+(\.\d+)?%?$")

# Tokens an R writer emits for missing numbers; never promoted as values.
MISSING_TOKENS = {"", "na", "nan", "null", "none"}


def clean_value(v: str | None) -> str:
    v = (v or "").strip()
    if NUMERIC_RE.match(v):
        v = v.replace(",", "")
    return v


def is_present(v: str | None) -> bool:
    v = clean_value(v)
    return v.lower() not in MISSING_TOKENS


def as_finite_float(v: str | None) -> float | None:
    """Float value of v, or None when missing/non-numeric/non-finite."""
    v = clean_value(v)
    if v.lower() in MISSING_TOKENS:
        return None
    try:
        f = float(v)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def read_table(path: str) -> list[dict[str, str]]:
    opener = open
    if path.endswith(".gz"):
        import gzip
        opener = gzip.open
    with opener(path, "rt") as fh:
        sample_lines = [ln for ln in fh if not ln.startswith("#")]
    if not sample_lines:
        return []
    try:
        reader = csv.DictReader(sample_lines, delimiter="\t")
        return [dict(r) for r in reader]
    except Exception:
        return []


def split_samples(entries: list[str]) -> list[str]:
    samples: list[str] = []
    for entry in entries or []:
        samples.extend(p.strip() for p in entry.split(",") if p.strip())
    return samples


def sample_from_metrics_path(path: str) -> str:
    """.../count/<sample>/outs/metrics_summary.xls -> <sample>."""
    parts = path.replace("\\", "/").split("/")
    if len(parts) >= 3 and parts[-2] == "outs":
        return parts[-3]
    return os.path.basename(os.path.dirname(os.path.dirname(path))) or path


def load_qc(paths: list[str]) -> dict[str, dict[str, str]]:
    """Map sample -> QC summary row from N13 summary TSVs."""
    by_sample: dict[str, dict[str, str]] = {}
    for p in paths or []:
        if not os.path.exists(p):
            print(f"[scrna_metrics] QC summary missing, treating as not assessed: {p}",
                  file=sys.stderr)
            continue
        for rec in read_table(p):
            s = (rec.get("sample") or "").strip()
            if not s:
                base = os.path.basename(p)
                if base.endswith(QC_SUFFIX):
                    s = base[: -len(QC_SUFFIX)]
            if s:
                by_sample[s] = {k: clean_value(v) for k, v in rec.items()}
    return by_sample


def resolve_inputs(args: argparse.Namespace):
    """Return (sample -> xls path, qc_by_sample) or (None, None)."""
    metrics: dict[str, str] = {}
    qc_paths: list[str] = []
    if args.inputs:
        for p in args.inputs:
            base = os.path.basename(p)
            if base.endswith(QC_SUFFIX):
                qc_paths.append(p)
            elif base.endswith("metrics_summary.xls") or base.endswith(".xls"):
                metrics[sample_from_metrics_path(p)] = p
            else:
                print(f"[scrna_metrics] skipping unrecognized input basename: {p}",
                      file=sys.stderr)
        if args.metrics:
            samples = split_samples(args.samples)
            if len(args.metrics) != len(samples):
                print(f"[scrna_metrics] --metrics ({len(args.metrics)}) needs the same "
                      f"number of --samples ({len(samples)})", file=sys.stderr)
                return None, None
            for path, sample in zip(args.metrics, samples):
                metrics[sample] = path
    else:
        if not args.metrics:
            print("[scrna_metrics] need --inputs or --metrics", file=sys.stderr)
            return None, None
        samples = split_samples(args.samples)
        if len(args.metrics) != len(samples):
            print(f"[scrna_metrics] --metrics ({len(args.metrics)}) and --samples "
                  f"({len(samples)}) must have equal length", file=sys.stderr)
            return None, None
        for path, sample in zip(args.metrics, samples):
            metrics[sample] = path
        qc_paths = list(args.qc or [])
    return metrics, load_qc(qc_paths)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", nargs="*", default=[],
                    help="mixed rule inputs: metrics_summary.xls and *.doublet_ambient.tsv")
    ap.add_argument("--none", action="store_true",
                    help="write a header-only table for a no-scRNA cohort")
    ap.add_argument("--metrics", nargs="*", default=None,
                    help="explicit metrics_summary.xls paths")
    ap.add_argument("--samples", nargs="*", default=None,
                    help="sample names paired with --metrics (comma-joined allowed)")
    ap.add_argument("--qc", nargs="*", default=[],
                    help="optional N13 doublet_ambient summary TSVs")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    if args.none:
        metrics, qc_by_sample = {}, {}
    else:
        metrics, qc_by_sample = resolve_inputs(args)
        if metrics is None:
            return 1
    samples = list(metrics.keys())

    all_keys: list[str] = ["sample"]
    seen: set[str] = set()

    def add_key(k: str) -> None:
        if k not in seen:
            seen.add(k)
            all_keys.append(k)

    if args.none:
        for col in NOT_ASSESSED_DEFAULTS:
            add_key(col)

    rows: list[dict[str, str]] = []
    n_qc = 0
    for sample in samples:
        path = metrics[sample]
        recs = read_table(path)
        row: dict[str, str] = {"sample": sample}
        for rec in recs:
            for k, v in rec.items():
                norm = KEY_ALIASES.get((k or "").strip().lower().replace(" ", "_"))
                if not norm:
                    norm = "raw_" + (k or "col").strip().lower().replace(" ", "_")
                if norm == "sample":
                    continue
                if not is_present(v):
                    continue
                row[norm] = clean_value(v)
                add_key(norm)

        qc = qc_by_sample.get(sample)
        if qc is not None:
            n_qc += 1
            if is_present(qc.get("doublet_pct")):
                row["doublet_pct"] = qc["doublet_pct"]
            med = as_finite_float(qc.get("decontx_contamination_median"))
            if med is not None:
                row["ambient_pct"] = f"{100 * med:.4g}"
                row["ambient_pct_method"] = "decontx_median_contamination"
            cos = as_finite_float(qc.get("ambient_cell_cosine"))
            if cos is None:
                row["ambient_identifiable"] = "not_assessed(no_cosine)"
            else:
                ident = cos < AMBIENT_IDENTIFIABLE_MAX_COSINE
                row["ambient_identifiable"] = "true" if ident else "false"
            for col in ("doublet_pct", "ambient_pct", "ambient_pct_method",
                        "ambient_identifiable"):
                add_key(col)
            for k in QC_PROMOTE:
                if is_present(qc.get(k)):
                    row[k] = qc[k]
                    add_key(k)

        # N13: unmeasured columns stay explicit markers (never blank, never 0).
        for col, marker in NOT_ASSESSED_DEFAULTS.items():
            if not row.get(col):
                row[col] = marker
                add_key(col)
        rows.append(row)

    with open(args.output, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=all_keys, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"[scrna_metrics] {len(rows)} samples, {len(all_keys)} metrics -> {args.output}",
          file=sys.stderr)
    print(f"[scrna_metrics] N13 doublet/ambient QC: {n_qc}/{len(samples)} samples have "
          "scDblFinder/DecontX summaries; unmeasured samples keep not_assessed markers",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
