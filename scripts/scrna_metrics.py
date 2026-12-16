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
  ambient_identifiable = "true" only when cosine(ambient profile, mean cell
      profile) < 0.90. A homogeneous sample (ambient profile ~ cell profile)
      makes the DecontX contamination level weakly identifiable, so the
      number must be read with its cosine covariates.
Without a QC summary the columns stay explicit not_assessed markers (never
blank, never zero) so report consumers can tell "never measured" apart from
"measured 0".
"""
from __future__ import annotations

import argparse
import csv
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
}

QC_SUFFIX = ".doublet_ambient.tsv"

# N13 QC summary columns promoted into the cohort table (first-seen order
# defines output column order). ambient_pct is derived from
# decontx_contamination_median; the rest are reported verbatim as covariates.
QC_PROMOTE = [
    "n_cells",
    "n_singlet",
    "n_doublet",
    "decontx_contamination_median",
    "decontx_contamination_mean",
    "decontx_contamination_q25",
    "decontx_contamination_q75",
    "n_clusters",
    "n_empty_barcodes",
    "n_empty_nonzero",
    "ambient_cell_cosine",
    "ambient_cluster_cosine_median",
    "ambient_cluster_cosine_min",
    "seed",
]

# cosine(ambient, cell-profile) at/above this is effectively collinear: the
# ambient component is not separable from the cell profile (homogeneous
# sample), so DecontX median contamination is not identifiable.
AMBIENT_IDENTIFIABLE_MAX_COSINE = 0.90

# "7,390" / "1,234.5" / "83.76%" — commas used purely as thousands separators
NUMERIC_RE = re.compile(r"^-?\d{1,3}(,\d{3})+(\.\d+)?%?$")


def clean_value(v: str | None) -> str:
    v = (v or "").strip()
    if NUMERIC_RE.match(v):
        v = v.replace(",", "")
    return v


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
    for entry in entries:
        samples.extend(p.strip() for p in entry.split(",") if p.strip())
    return samples


def sample_from_metrics_path(path: str) -> str:
    """.../count/<sample>/outs/metrics_summary.xls -> <sample>."""
    parts = path.replace("\\", "/").split("/")
    if len(parts) >= 4 and parts[-2] == "outs":
        return parts[-3]
    return os.path.basename(os.path.dirname(os.path.dirname(path))) or path


def load_qc(paths: list[str]) -> dict[str, dict[str, str]]:
    """Map sample -> QC summary row from N13 summary TSVs."""
    by_sample: dict[str, dict[str, str]] = {}
    for p in paths or []:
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
    """Return (sample -> xls path, sample -> qc summary path)."""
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
                print(f"[scrna_metrics] unrecognized input basename: {p}", file=sys.stderr)
                return None, None
        if args.metrics:
            # explicit list supplements/augments --inputs
            for path, sample in zip(args.metrics, split_samples(args.samples)):
                metrics[sample] = path
    else:
        if not args.metrics:
            print("[scrna_metrics] need --inputs or --metrics", file=sys.stderr)
            return None, None
        samples = split_samples(args.samples)
        if len(args.metrics) != len(samples):
            print(f"[scrna_metrics] --metrics ({len(args.metrics)}) and --samples ({len(samples)}) "
                  "must have equal length", file=sys.stderr)
            return None, None
        for path, sample in zip(args.metrics, samples):
            metrics[sample] = path
        qc_paths = list(args.qc or [])
    return metrics, load_qc(qc_paths)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", nargs="*", default=[],
                    help="mixed rule inputs: metrics_summary.xls and *.doublet_ambient.tsv")
    ap.add_argument("--metrics", nargs="*", default=None,
                    help="explicit metrics_summary.xls paths")
    ap.add_argument("--samples", nargs="*", default=None,
                    help="sample names paired with --metrics (comma-joined allowed)")
    ap.add_argument("--qc", nargs="*", default=[],
                    help="optional N13 doublet_ambient summary TSVs")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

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
                row[norm] = clean_value(v)
                add_key(norm)

        qc = qc_by_sample.get(sample)
        if qc is not None:
            n_qc += 1
            if qc.get("doublet_pct"):
                row["doublet_pct"] = qc["doublet_pct"]
            if qc.get("decontx_contamination_median"):
                try:
                    med = float(qc["decontx_contamination_median"])
                    row["ambient_pct"] = f"{100 * med:.4g}"
                    row["ambient_pct_method"] = "decontx_median_contamination"
                except ValueError:
                    pass
            cos = qc.get("ambient_cell_cosine", "")
            try:
                ident = float(cos) < AMBIENT_IDENTIFIABLE_MAX_COSINE
                row["ambient_identifiable"] = "true" if ident else "false"
            except ValueError:
                row["ambient_identifiable"] = "not_assessed(no_cosine)"
            add_key("doublet_pct")
            add_key("ambient_pct")
            add_key("ambient_pct_method")
            add_key("ambient_identifiable")
            for k in QC_PROMOTE:
                if k in qc and qc[k] != "":
                    row[k] = qc[k]
                    add_key(k)

        # N13: ambient/doublet remain explicit markers only if still unmeasured.
        for col, marker in NOT_ASSESSED_DEFAULTS.items():
            if not row.get(col):
                row[col] = marker
                add_key(col)
        rows.append(row)

    with open(args.output, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=all_keys, delimiter="\t", extrasaction="ignore")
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
