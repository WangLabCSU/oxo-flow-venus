#!/usr/bin/env python3
"""Collect per-sample neoantigen summary metrics into one cohort table.

Reads the long-format ``neoantigen/{pair}.summary.tsv`` files written by
neoantigen_report (venus#31) and pivots the metric rows into one wide row
per sample, so the clinical report can render a cohort-level neoantigen
burden table (2026-11-05: the final4 numbers previously lived only in the
per-sample files and never reached venus_clinical_report.md).

Missing metric rows become honest empty cells (never silently dropped);
the ``predictors`` / ``predictors_note`` rows carry the MHC-I/MHC-II
predictor provenance (MHC-II = MHCnuggetsII + MixMHC2pred, both free/open;
absent/not_produced rows stay explicit, never blank).

Usage:
  collect_neoantigen.py --inputs neoantigen/GC01.summary.tsv ... \
      --output report/neoantigen_cohort.tsv
"""
import argparse
import csv
import os
import sys

COLUMNS = [
    "sample",
    "hla_alleles_typed",
    "hla_alleles_predictor_usable",
    "candidates_reported",
    "unique_candidates",
    "burden_strong_500nM",
    "burden_highaff_100nM",
    "expr_tpm_pass",
    "frameshift_neoantigens",
    "class2_hla_chains_typed",
    "class2_candidates_reported",
    "class2_unique_candidates",
    "class2_burden_strong_500nM",
    "class2_burden_highaff_100nM",
    "class2_frameshift_neoantigens",
    # compute-all / annotate-only layered metrics (2026-12-02 redesign):
    # appended, existing columns keep exact names/semantics.
    "all_epitopes_rows",
    "pass_all_count",
    "flag_binder_count",
    "flag_strong_count",
    "flag_percentile_count",
    "flag_expr_count",
    "flag_frameshift_count",
    "flag_not_germline_count",
    "flag_agretopicity_count",
    "flag_immunogenic_count",
    # P0-1 immunogenicity layer metrics (additive; empty when a predictor
    # was not run for that sample, never silently dropped).
    "immuno_predictor_count",
    "prime_im_score_count",
    "bigmhc_im_score_count",
    "bigmhc_el_score_count",
    "mixmhcpred_score_count",
    # non-destructive parallel immunogenicity views (2026-12-03): the legacy
    # flag_immunogenic_count above is the PRIME percentile view; these add the
    # percentile-free BigMHC_IM view and the either-hit consensus.
    "flag_immuno_bigmhc_count",
    "flag_immuno_consensus_count",
    "class2_pass_all_count",
    "predictors",
    "predictors_note",
]


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def sample_name(path):
    """Strip only the known summary-file suffix; sample IDs may contain dots
    (e.g. Pt.01.summary.tsv -> Pt.01), so never split at the first dot."""
    name = os.path.basename(path)
    for suffix in (".summary.tsv", ".tsv", ".txt"):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


def collect_row(path):
    row = {col: "" for col in COLUMNS}
    row["sample"] = sample_name(path)
    for line in read_tsv(path):
        metric = (line.get("metric") or "").strip()
        value = (line.get("value") or "").strip()
        if metric == "predictors":
            row["predictors"] = value
            row["predictors_note"] = (line.get("detail") or "").strip()
        elif metric in row:
            row[metric] = value
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", nargs="*", default=[],
                    help="neoantigen/{pair}.summary.tsv files "
                         "(empty -> header-only cohort table)")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    rows = [collect_row(p) for p in sorted(args.inputs)]
    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"[collect_neoantigen] wrote {len(rows)} sample(s) -> {args.output}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
