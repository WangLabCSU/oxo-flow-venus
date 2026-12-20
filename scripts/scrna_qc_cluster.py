#!/usr/bin/env python3
"""Per-sample single-cell QC + clustering summary from dnbc4tools outputs.

Reads outs/analysis/cluster.csv and outs/analysis/marker.csv and emits a
compact TSV: cells per cluster, cluster fraction, and top marker genes per
cluster. Deliberately dependency-light (no scanpy import). The other files
dnbc4tools leaves in outs/analysis/ (QC_Cluster.h5ad) are terminal per-cell
results this script does not consume — archive them, do not treat them as
scratch.
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cluster", required=True, help="outs/analysis/cluster.csv")
    ap.add_argument("--markers", required=True, help="outs/analysis/marker.csv")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    # cluster.csv: usually barcode,cluster.  Only recognized cluster column
    # names are accepted: never fall back to the last column (dnbc4tools'
    # last column is often "Predicted cell type", not a cluster label).
    with open(args.cluster) as fh:
        reader = csv.reader(fh)
        header = next(reader)
        lower = [h.strip().lower() for h in header]
        col_c = next((i for i, h in enumerate(lower)
                      if h in ("cluster", "louvain", "leiden", "seurat_clusters")), None)
        if col_c is None:
            sys.exit(
                f"[scrna_qc_cluster] {args.cluster}: no recognized cluster "
                f"column (cluster/louvain/leiden/seurat_clusters); columns: "
                f"{header}")
        col_b = next((i for i, h in enumerate(lower)
                      if h in ("barcode", "cell", "cell_id", "cell_barcode")), 0)
        counts: Counter[str] = Counter()
        seen_barcodes: set[str] = set()
        for ln, row in enumerate(reader, 2):
            if len(row) <= col_c:
                sys.exit(f"[scrna_qc_cluster] {args.cluster}: short row {ln}")
            bc = row[col_b].strip() if len(row) > col_b else ""
            if bc:
                if bc in seen_barcodes:
                    sys.exit(
                        f"[scrna_qc_cluster] {args.cluster}: duplicate barcode "
                        f"{bc!r} at row {ln} (would double-count cells)")
                seen_barcodes.add(bc)
            cl = row[col_c].strip()
            if not cl:
                sys.exit(f"[scrna_qc_cluster] {args.cluster}: empty cluster "
                         f"label at row {ln}")
            counts[cl] += 1

    total = sum(counts.values()) or 1

    # markers: rows are (cluster, gene, score, ...) — take top 5 per cluster
    top_markers: dict[str, list[str]] = {}
    with open(args.markers) as fh:
        reader = csv.reader(fh)
        header = next(reader)
        cols = {h.lower(): i for i, h in enumerate(header)}
        c_cluster = cols.get("cluster", 0)
        c_gene = cols.get("gene", cols.get("gene_short_name", 1))
        c_score = cols.get("score", cols.get("avg_diff", 2))
        for row in reader:
            if len(row) <= max(c_cluster, c_gene, c_score):
                continue
            cl = row[c_cluster]
            try:
                score = float(row[c_score])
            except ValueError:
                score = 0.0
            top_markers.setdefault(cl, []).append((score, row[c_gene]))
    for cl in top_markers:
        top_markers[cl] = [g for _, g in sorted(top_markers[cl], reverse=True)[:5]]

    with open(args.output, "w") as out:
        out.write("sample\tcluster\tn_cells\tfraction\ttop_markers\n")
        for cl in sorted(counts, key=lambda c: -counts[c]):
            markers = ",".join(top_markers.get(cl, []))
            out.write(f"{args.sample}\t{cl}\t{counts[cl]}\t{counts[cl] / total:.3f}\t{markers}\n")
    print(f"[scrna_qc_cluster] {len(counts)} clusters for {args.sample} -> {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
