#!/usr/bin/env python3
"""Collect per-pair HLA-LOH calls into a patient-level cohort table (venus#31 P1).

Reads the tidy LOH tables produced by scripts/hla_loh.py / the `hla_loh` rule
(hla_loh/{pair_id}.loh.tsv; one row per HLA locus, columns
pair/Sample/HLA/.../LOH/note, LOH == "Y" iff spechla-loh called loss of
heterozygosity at that locus) and pivots them to one row per PATIENT with the
class-I and class-II loss calls kept SEPARATE:

  class I  = HLA-A, -B, -C   -- the ICB-relevant axis: class-I LOH removes the
                                tumor's ability to present neoantigen to CD8+
                                T cells and is a recognised immune-escape /
                                checkpoint-resistance mechanism (Shukla 2015;
                                McGranahan 2017), so a class-I loss is shown on
                                its own, never diluted by a class-II call.
  class II = HLA-DPA1, -DPB1, -DQA1, -DQB1, -DRB1

Per patient:
  hla_loh_class1_status  LOH_detected | no_LOH | not_available
  hla_loh_class1_loci    comma-joined loci with LOH=Y (or "none")
  hla_loh_class2_status  LOH_detected | no_LOH | not_available
  hla_loh_class2_loci    comma-joined loci with LOH=Y (or "none")
  note                   homogeneous-tagged loci (zero-frequency allele; the
                         tool calls LOH=N by definition and we do not
                         re-interpret it), for transparency

Header-only output when no per-pair LOH tables are supplied (tumor-only
cohorts have no matched normal, so run_hla_loh never fires): the consuming page
then renders the honest not_available sentinel rather than a silent blank.
Sample keys are normalized to patient level (trailing -TD/-B/-TR by default)
exactly as cohort_tables.py / icb_linkage.py do. Non-destructive: this only
ADDS a cohort table; it never touches the LOH calls themselves.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys

CLASS1 = ["A", "B", "C"]
CLASS2 = ["DPA1", "DPB1", "DQA1", "DQB1", "DRB1"]
FIELDS = [
    "sample",
    "hla_loh_class1_status",
    "hla_loh_class1_loci",
    "hla_loh_class2_status",
    "hla_loh_class2_loci",
    "note",
]
NOT_AVAILABLE = "not_available"


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _status(lost_loci):
    return "LOH_detected" if lost_loci else "no_LOH"


def _loci_field(order, lost_set):
    names = [g for g in order if g in lost_set]
    return ",".join(names) if names else "none"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", nargs="+", default=[],
                    help="hla_loh/{pair_id}.loh.tsv files (may be empty)")
    ap.add_argument("--suffixes", default="TD,B,TR",
                    help="assay suffixes stripped from sample ids to get the"
                         " patient key (default: TD,B,TR; mirrors cohort_tables)")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    suffix_re = re.compile(r"-(" + "|".join(args.suffixes.split(",")) + r")$")
    by_patient = {}
    for path in args.inputs:
        for row in read_rows(path):
            sample = (row.get("Sample") or row.get("pair") or "").strip()
            if not sample:
                continue
            patient = suffix_re.sub("", sample)
            rec = by_patient.setdefault(patient, {"lost": set(), "hom": set()})
            locus = (row.get("HLA") or "").strip()
            if (row.get("LOH") or "").strip() == "Y":
                rec["lost"].add(locus)
            if (row.get("LossHLA") or "").startswith("homogeneous"):
                rec["hom"].add(locus)

    out = []
    for patient in sorted(by_patient):
        rec = by_patient[patient]
        lost = rec["lost"]
        c1 = sorted(lost & set(CLASS1), key=CLASS1.index)
        c2 = sorted(lost & set(CLASS2), key=CLASS2.index)
        note = ("homogeneous (zero-frequency, LOH=N by tool): "
                + ",".join(sorted(rec["hom"]))) if rec["hom"] else ""
        out.append({
            "sample": patient,
            "hla_loh_class1_status": _status(c1),
            "hla_loh_class1_loci": _loci_field(CLASS1, lost),
            "hla_loh_class2_status": _status(c2),
            "hla_loh_class2_loci": _loci_field(CLASS2, lost),
            "note": note,
        })

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    n_c1 = sum(1 for r in out if r["hla_loh_class1_status"] == "LOH_detected")
    sys.stderr.write(
        f"[collect_hla_loh] {len(out)} patient(s) from {len(args.inputs)} "
        f"pair table(s); {n_c1} class-I LOH -> {args.output}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
