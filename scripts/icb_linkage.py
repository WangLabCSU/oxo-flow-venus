#!/usr/bin/env python3
"""ICB-relevant linkage page: TMB x MSI x neoantigen burden x clinical ICB.

Joins the independently-computed immunotherapy biomarker tables into one
patient-level cross-evidence page:

  report/cohort_summary.tsv   - patient-level summary (cohort_tables.py);
                                the TMB side reads the tmb_tmb_mut_per_mb
                                (coding, mut/Mb) and tmb_all_somatic_mut_per_mb
                                columns produced from per-pair tmb_from_maf
                                tables
  report/msi_cohort.tsv       - per-pair MSI calls (collect_msi.py;
                                BH-corrected unstable-site fraction with
                                msi_status_wgs at the 3.5% Niu et al. 2014
                                WGS cutoff and msi_status_wes at the 15%
                                WES/panel convention; header-only for
                                tumor-only cohorts)
  report/neoantigen_cohort.tsv - per-sample neoantigen burden pivot
                                (collect_neoantigen.py; populated in both tumor-only
                                and paired cohorts, see rules/report.oxoflow)
  report/clinical_therapies_cohort.tsv - curated therapy matches
                                (clinical_cohort.py). Its ICB rows (immune
                                checkpoint inhibitor, PD-1/PD-L1/CTLA-4 agents,
                                TMB-H / MSI-H / dMMR biomarkers) are folded in
                                as a fourth, additive side so the ICB channel
                                is shown next to the TMB / MSI / neoantigen
                                evidence rather than only in the clinical report.

Status flags reuse the exact conventions already rendered by
clinical_report.py -- TMB-H at the FDA label threshold (>= 13 mut/Mb
coding) with 10-<13 kept as legacy high-TMB context, never upgraded to a
label -- and both MSI conventions side by side, never collapsed.

Sample keys are normalized to a patient id (trailing -TD/-B/-TR by
default, --suffixes) so the patient-level TMB table joins the pair-level
MSI / neoantigen / therapy tables. Every joined cell is either a real
value or the explicit sentinel "not_available" -- never a silent blank.
The page is descriptive cross-evidence for review; it is not an ICB
response prediction.

Usage:
  icb_linkage.py \
      --cohort-summary report/cohort_summary.tsv \
      --msi-cohort report/msi_cohort.tsv \
      --neoantigen-cohort report/neoantigen_cohort.tsv \
      --therapies-cohort report/clinical_therapies_cohort.tsv \
      --out-tsv report/icb_linkage_cohort.tsv \
      --out-md report/icb_linkage_cohort.md
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys

NOT_AVAILABLE = "not_available"

TSV_FIELDS = [
    "sample",
    "tmb_coding_mut_per_mb",
    "tmb_all_somatic_mut_per_mb",
    "tmb_status",
    "msi_status_wgs",
    "msi_status_wes",
    "msi_bh_pct",
    "neo_burden_strong_500nM",
    "neo_burden_highaff_100nM",
    "neo_frameshift_neoantigens",
    "hla_loh_class1_status",
    "hla_loh_class1_loci",
    "hla_loh_class2_status",
    "clinical_icb_therapies",
    "clinical_icb_approval",
    "note",
]

TMB_COL_CODING = "tmb_tmb_mut_per_mb"
TMB_COL_ALL = "tmb_all_somatic_mut_per_mb"
# Same wording split as clinical_report.py interpretation_markdown: the FDA
# label threshold vs the legacy 10-<13 context that must not read as a label.
TMB_STATUS_H = "TMB-H (FDA >=13 mut/Mb coding)"
TMB_STATUS_LEGACY = "TMB 10-<13 (legacy high-TMB context, not FDA label)"
TMB_STATUS_NOT_HIGH = "not_high"

# Immune-checkpoint markers for the additive clinical leg. Matched
# case-insensitively after stripping every non-alphanumeric character
# (see _norm), so anti-PD-1 / anti-PD1 / anti-PDL1 / anti-CTLA-4 all
# collapse to one form. The bare pd1 / pdl1 / ctla4 tokens already
# cover the anti-* and hyphen-less spellings ("pd1" is a substring of
# "antipd1"), so there is deliberately no "anti-pd" entry -- it would
# also match anti-PDGFR and the like. The NMPA-approved Chinese
# PD-1/PD-L1 agents and the LAG-3 agent relatlimab are listed
# explicitly because their names share no stem with the Western ones.
ICB_THERAPY_MARKERS = (
    "immune checkpoint inhibitor", "checkpoint inhibitor",
    "pembrolizumab", "nivolumab", "cemiplimab", "dostarlimab",
    "atezolizumab", "durvalumab", "avelumab", "ipilimumab",
    "tremelimumab", "retifanlimab", "zimberelimab", "balstilimab",
    "toripalimab", "sintilimab", "camrelizumab", "tislelizumab",
    "serplulimab", "adebrelimab", "sugemalimab", "penpulimab",
    "envafolimab", "relatlimab", "pd-1", "pd-l1", "ctla-4",
    "lag-3",
)
# dMMR is the ICB-relevant state; the proficient wording (pMMR /
# "mismatch repair proficient") is the ABSENCE of the signal, so the
# bare "mismatch repair" substring is deliberately NOT a marker -- it
# would false-positive every pMMR row as ICB-matched.
ICB_BIOMARKER_MARKERS = (
    "tmb-h", "msi-h", "dmmr", "mmr deficien",
    "mismatch repair deficien", "deficient mismatch repair",
    "deficient mmr",
)


def read_rows(path: str) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cell(row: dict | None, key: str) -> str | None:
    """Whitespace-stripped cell value; None when absent or empty."""
    if not row:
        return None
    value = (row.get(key) or "").strip()
    return value or None


def _norm(text: str) -> str:
    """Lowercase and drop every non-alphanumeric so that anti-PD-1,
    anti-PD1, anti-PDL1 and anti-CTLA-4 all collapse to one form."""
    return re.sub(r"[^a-z0-9]", "", text.lower())


_ICB_THERAPY_MARKERS_NORM = tuple(_norm(m) for m in ICB_THERAPY_MARKERS)
_ICB_BIOMARKER_MARKERS_NORM = tuple(
    _norm(m) for m in ICB_BIOMARKER_MARKERS)


def tmb_status_of(tmb: str | None) -> str | None:
    """FDA-label vs legacy wording, identical to clinical_report.py."""
    if tmb is None:
        return None
    try:
        value = float(tmb)
    except ValueError:
        return None
    if value >= 13:
        return TMB_STATUS_H
    if value >= 10:
        return TMB_STATUS_LEGACY
    return TMB_STATUS_NOT_HIGH


def msi_flagged(status: str | None) -> bool:
    return status is not None and "MSI-H" in status


def _is_icb_row(row: dict) -> bool:
    # Normalize each field on its own and match markers against each
    # field separately: concatenating fields first could splice two
    # unrelated values into a marker token (e.g. biomarker "TMB" +
    # target "H" -> "tmbh" matching "tmb-h").
    fields = [_norm(row.get(k) or "") for k in
              ("therapy", "biomarker", "target_or_context")]
    return any(
        m in f for f in fields for m in _ICB_THERAPY_MARKERS_NORM) or \
        any(m in f for f in fields for m in _ICB_BIOMARKER_MARKERS_NORM)


def collect_icb(therapy_rows: list[dict], suffixes: str) -> dict[str, dict]:
    """Per-patient ICB therapy names + approval contexts from the therapy table.

    Additive leg (venus#31 data flow: clinical module ICB matching -> icb_linkage).
    Never drops anything from the other three sides; an absent patient simply
    has no ICB row and renders the not_available sentinel.
    """
    suffix_re = re.compile(r"-(" + "|".join(suffixes.split(",")) + r")$")
    icb: dict[str, dict] = {}
    for row in therapy_rows:
        if not _is_icb_row(row):
            continue
        sample = (row.get("pair_id") or row.get("sample") or "").strip()
        if not sample:
            continue
        patient = suffix_re.sub("", sample)
        rec = icb.setdefault(patient, {"therapies": [], "approval": []})
        therapy = (row.get("therapy") or "").strip()
        if therapy and therapy not in rec["therapies"]:
            rec["therapies"].append(therapy)
        approval = (row.get("region_or_approval") or "").strip()
        if approval and approval not in rec["approval"]:
            rec["approval"].append(approval)
    out = {}
    for patient, rec in icb.items():
        out[patient] = {
            "therapies": "; ".join(rec["therapies"]),
            "approval": "; ".join(rec["approval"]),
        }
    return out


def collect_hla_loh(loh_rows, suffixes):
    """Per-patient HLA-LOH status from report/hla_loh_cohort.tsv.

    Fifth additive side (venus#31 P1: the HLA-LOH gate the neoantigen/ICB
    chain was missing). Class-I loss (HLA-A/-B/-C) is the ICB-relevant axis
    -- it removes the tumor's ability to present neoantigen to CD8+ T cells
    (Shukla 2015; McGranahan 2017) -- so it is surfaced on its own; class-II
    status is shown alongside, never collapsed into it. Non-destructive: the
    LOH calls are untouched; an absent patient (tumor-only cohort has no
    matched normal, so the hla_loh rule never fires) renders not_available.
    """
    suffix_re = re.compile(r"-(" + "|".join(suffixes.split(",")) + r")$")
    out = {}
    for row in loh_rows:
        sample = (row.get("sample") or row.get("pair") or "").strip()
        if not sample:
            continue
        patient = suffix_re.sub("", sample)
        out.setdefault(patient, {
            "class1_status": (row.get("hla_loh_class1_status") or "").strip(),
            "class1_loci": (row.get("hla_loh_class1_loci") or "").strip(),
            "class2_status": (row.get("hla_loh_class2_status") or "").strip(),
        })
    return out


def join(cohort_rows: list[dict], msi_rows: list[dict],
         neo_rows: list[dict], icb_by_patient: dict[str, dict],
         loh_by_patient: dict[str, dict],
         suffixes: str, cohort_has_tmb_col: bool) -> list[dict]:
    suffix_re = re.compile(r"-(" + "|".join(suffixes.split(",")) + r")$")

    def patient_of(sample: str) -> str:
        return suffix_re.sub("", sample)

    # First-wins on duplicate patients everywhere, matching
    # cohort_tables.py patients.setdefault: a repeated id is a data bug,
    # and keeping the first row is deterministic, unlike last-wins.
    cohort: dict[str, dict] = {}
    for row in cohort_rows:
        sample = (row.get("tmb_sample_id") or row.get("sample") or "").strip()
        if sample:
            cohort.setdefault(patient_of(sample), row)
    msi: dict[str, dict] = {}
    for row in msi_rows:
        sample = (row.get("sample") or "").strip()
        if sample:
            msi.setdefault(patient_of(sample), row)
    neo: dict[str, dict] = {}
    for row in neo_rows:
        sample = (row.get("sample") or "").strip()
        if sample:
            neo.setdefault(patient_of(sample), row)

    out = []
    for patient in sorted(set(cohort) | set(msi) | set(neo)
                          | set(icb_by_patient) | set(loh_by_patient)):
        c, m, n = cohort.get(patient), msi.get(patient), neo.get(patient)
        icb = icb_by_patient.get(patient)
        loh = loh_by_patient.get(patient)
        tmb = cell(c, TMB_COL_CODING)
        tmb_all = cell(c, TMB_COL_ALL)
        status = tmb_status_of(tmb)
        swgs = cell(m, "msi_status_wgs")
        swes = cell(m, "msi_status_wes")
        bpct = cell(m, "bh_pct")
        burden = cell(n, "burden_strong_500nM")
        burden_ha = cell(n, "burden_highaff_100nM")
        fs = cell(n, "frameshift_neoantigens")
        notes = []
        if c is None:
            # Patient absent from the cohort summary entirely.
            notes.append("tmb_not_available")
        elif not cohort_has_tmb_col:
            # Present but the summary table carries no TMB column at
            # all -- a schema-level gap, decided from the header.
            notes.append("tmb_column_missing")
        elif tmb is None:
            # Column present but this cell is empty: a per-cell gap
            # (e.g. low callable territory), not a schema fault.
            notes.append("tmb_not_available")
        if m is None:
            notes.append("msi_not_available")
        if n is None:
            notes.append("neoantigen_not_available")
        if icb is None:
            notes.append("clinical_icb_not_available")
        if loh is None:
            notes.append("hla_loh_not_available")
        out.append({
            "sample": patient,
            "tmb_coding_mut_per_mb": tmb or NOT_AVAILABLE,
            "tmb_all_somatic_mut_per_mb": tmb_all or NOT_AVAILABLE,
            "tmb_status": status or NOT_AVAILABLE,
            "msi_status_wgs": swgs or NOT_AVAILABLE,
            "msi_status_wes": swes or NOT_AVAILABLE,
            "msi_bh_pct": bpct or NOT_AVAILABLE,
            "neo_burden_strong_500nM": burden or NOT_AVAILABLE,
            "neo_burden_highaff_100nM": burden_ha or NOT_AVAILABLE,
            "neo_frameshift_neoantigens": fs or NOT_AVAILABLE,
            "hla_loh_class1_status": (loh or {}).get("class1_status")
            or NOT_AVAILABLE,
            "hla_loh_class1_loci": (loh or {}).get("class1_loci")
            or NOT_AVAILABLE,
            "hla_loh_class2_status": (loh or {}).get("class2_status")
            or NOT_AVAILABLE,
            "clinical_icb_therapies": (icb or {}).get("therapies")
            or NOT_AVAILABLE,
            "clinical_icb_approval": (icb or {}).get("approval")
            or NOT_AVAILABLE,
            "note": "; ".join(notes),
        })
    # ICB-flagged rows first (TMB-H or MSI-H under either convention, or a
    # clinical ICB match), then rows carrying more available sides, then
    # sample order.
    def sides(r: dict) -> int:
        return sum(1 for f in ("tmb_coding_mut_per_mb", "msi_status_wgs",
                               "neo_burden_strong_500nM",
                               "hla_loh_class1_status")
                   if r[f] != NOT_AVAILABLE)

    out.sort(key=lambda r: (
        0 if (r["tmb_status"] == TMB_STATUS_H
              or msi_flagged(r["msi_status_wgs"])
              or msi_flagged(r["msi_status_wes"])
              or r["clinical_icb_therapies"] != NOT_AVAILABLE) else 1,
        -sides(r),
        r["sample"],
    ))
    return out


def write_tsv(path: str, rows: list[dict]) -> None:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TSV_FIELDS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_md(path: str, rows: list[dict], suffixes: str,
             cohort_has_tmb_col: bool, msi_header_only: bool,
             neo_header_only: bool, therapies_provided: bool,
             loh_header_only: bool) -> None:
    n_tmb = sum(1 for r in rows
                if r["tmb_coding_mut_per_mb"] != NOT_AVAILABLE)
    n_msi = sum(1 for r in rows if r["msi_status_wgs"] != NOT_AVAILABLE)
    n_neo = sum(1 for r in rows
                if r["neo_burden_strong_500nM"] != NOT_AVAILABLE)
    n_icb = sum(1 for r in rows
                if r["clinical_icb_therapies"] != NOT_AVAILABLE)
    n_tmbh = sum(1 for r in rows if r["tmb_status"] == TMB_STATUS_H)
    n_msih = sum(1 for r in rows
                 if msi_flagged(r["msi_status_wgs"])
                 or msi_flagged(r["msi_status_wes"]))
    n_loh = sum(1 for r in rows
                if r["hla_loh_class1_status"] != NOT_AVAILABLE)
    n_loh_c1 = sum(1 for r in rows
                   if r["hla_loh_class1_status"] == "LOH_detected")
    lines = [
        "# ICB-relevant linkage: TMB x MSI x neoantigen burden x clinical ICB",
        "",
        "Generated by `scripts/icb_linkage.py` (venus#31) from"
        " `report/cohort_summary.tsv`, `report/msi_cohort.tsv`,"
        " `report/neoantigen_cohort.tsv` and (when present)"
        " `report/clinical_therapies_cohort.tsv`.",
        "",
        "## Method",
        "",
        f"- TMB side: `tmb_tmb_mut_per_mb` (coding mut/Mb) and"
        f" `tmb_all_somatic_mut_per_mb` from the patient-level cohort"
        f" summary; TMB-H flag applies the FDA label threshold"
        f" (>= 13 mut/Mb coding), 10-<13 is legacy high-TMB context and"
        f" never shown as a label (same wording as the clinical report).",
        "- MSI side: `msi_status_wgs` applies the 3.5% BH-corrected"
        " unstable-site cutoff (Niu et al. 2014, WGS); `msi_status_wes`"
        " the 15% WES/panel convention. Both are shown, never collapsed.",
        "- Neoantigen side: pVACseq candidates at the strong (500 nM)"
        " and high-affinity (100 nM) binding thresholds, pivoted"
        " cohort-wide by `collect_neoantigen.py`.",
        "- HLA-LOH side (venus#31 P1): per-patient HLA loss of"
        " heterozygosity from SpecHLA's `spechla-loh` caller, pivoted by"
        " `collect_hla_loh.py`. Class-I loss (HLA-A/-B/-C) is the"
        " ICB-relevant axis -- it removes the tumor's ability to present"
        " neoantigen to CD8+ T cells and is a recognised immune-escape /"
        " checkpoint-resistance mechanism (Shukla 2015; McGranahan 2017)"
        " -- and is shown on its own; class-II status is kept alongside,"
        " never collapsed into it.",
        "- Clinical ICB side: immune-checkpoint therapy matches"
        " (anti-PD-1/PD-L1/CTLA-4 agents, or a TMB-H / MSI-H / dMMR"
        " biomarker) folded in from `clinical_therapies_cohort.tsv`"
        " (clinical module ICB matching); the therapy names and approval"
        " contexts are shown verbatim, additively.",
        f"- Sample keys are normalized to patient level (trailing"
        f" -{suffixes.replace(',', '/-')} stripped) so the patient-level"
        " TMB table joins the pair-level MSI / neoantigen / therapy"
        " tables.",
        f"- Missing values are the explicit sentinel `{NOT_AVAILABLE}` --"
        " never a silent blank.",
        "",
        "## Data availability",
        "",
    ]
    if not cohort_has_tmb_col:
        lines += [
            "- TMB: `report/cohort_summary.tsv` carries no"
            f" `{TMB_COL_CODING}` column; every TMB cell below is honestly"
            f" `{NOT_AVAILABLE}`.",
        ]
    elif n_tmb == 0:
        lines += [
            "- TMB: no cohort-summary row matched a sample in the MSI or"
            " neoantigen tables.",
        ]
    else:
        lines += [f"- TMB: {n_tmb} patient(s) with coding TMB;"
                  f" {n_tmbh} flagged TMB-H (FDA >=13)."]
    if msi_header_only:
        lines += [
            "- MSI: header-only `report/msi_cohort.tsv` (MSIsensor-pro"
            " needs a matched normal; tumor-only cohort), so every MSI"
            f" cell below is honestly `{NOT_AVAILABLE}`.",
        ]
    elif n_msi == 0:
        lines += [
            "- MSI: `report/msi_cohort.tsv` has rows but none matched a"
            " patient in the other tables.",
        ]
    else:
        lines += [
            f"- MSI: {n_msi} sample(s) with status"
            " (BH-corrected, paired-normal MSIsensor-pro);"
            f" {n_msih} flagged MSI-H under either convention.",
        ]
    if neo_header_only:
        lines += [
            "- Neoantigen burden: header-only"
            " `report/neoantigen_cohort.tsv`, so every neoantigen"
            f" cell below is honestly `{NOT_AVAILABLE}`.",
        ]
    elif n_neo == 0:
        lines += [
            "- Neoantigen burden: no sample in"
            " `report/neoantigen_cohort.tsv` matched a patient here.",
        ]
    else:
        lines += [f"- Neoantigen burden: {n_neo} patient(s) with the"
                  " strong-binder burden metric."]
    if loh_header_only:
        lines += [
            "- HLA-LOH: header-only `report/hla_loh_cohort.tsv` (HLA-LOH"
            " disabled via run_hla_loh/run_ascat/run_neoantigen=false, or no"
            " matched-normal pairs), so every HLA-LOH cell below is honestly"
            f" `{NOT_AVAILABLE}`.",
        ]
    elif n_loh == 0:
        lines += [
            "- HLA-LOH: no sample in `report/hla_loh_cohort.tsv` matched a"
            " patient here.",
        ]
    else:
        lines += [
            f"- HLA-LOH: {n_loh} patient(s) with an HLA-LOH call;"
            f" {n_loh_c1} with class-I (HLA-A/-B/-C) loss detected.",
        ]
    if not therapies_provided:
        lines += [
            "- Clinical ICB: `report/clinical_therapies_cohort.tsv` was"
            " not provided to this run, so every ICB cell below is"
            f" honestly `{NOT_AVAILABLE}`.",
        ]
    elif n_icb == 0:
        lines += [
            "- Clinical ICB: the therapy table carried no ICB match for"
            " any patient in this cohort.",
        ]
    else:
        lines += [f"- Clinical ICB: {n_icb} patient(s) with a matched"
                  " immune-checkpoint therapy or TMB-H/MSI-H/dMMR"
                  " biomarker row."]
    lines += [
        "",
        "## Cohort table",
        "",
        "| " + " | ".join(TSV_FIELDS) + " |",
        "|" + "|".join(["---"] * len(TSV_FIELDS)) + "|",
    ]
    for r in rows:
        lines.append("| " + " | ".join(r[f] for f in TSV_FIELDS) + " |")
    lines += ["", "## Interpretation caveats", "",
              "- This page is descriptive cross-evidence for manual"
              " review, not an ICB response prediction: TMB, MSI,"
              " neoantigen burden and clinical ICB match are correlated"
              " but partially independent axes, and response depends on"
              " additional factors (HLA presentation breadth, tumor"
              " microenvironment, prior therapy).",
              "- The TMB-H threshold applies to coding mut/Mb over the"
              " cohort's callable territory (panel or WGS); values are"
              " not directly comparable across capture designs.",
              "- `msi_status_wgs` (3.5%) and `msi_status_wes` (15%) can"
              " disagree for cohorts whose BH-corrected unstable-site"
              " fraction falls between the two cutoffs; both are shown,"
              " never collapsed.",
              "- HLA-LOH is the LOH-caller's verdict at the given tumor"
              " purity/ploidy and heterozygous-SNP cutoff, not an"
              " independent measure; a class-I LOH is an immune-escape"
              " flag, so a high neoantigen burden with class-I LOH is"
              " presentation-limited and must be read together, never"
              " as a sum.",
              "- A high neoantigen burden with no ICB flag is expected in"
              " MSS/low-TMB samples; burden alone does not imply"
              " immunogenicity (binding prediction only, expression not"
              " required for the burden columns).",
              "- The clinical ICB column reflects the curated therapy"
              " knowledge base's approval context for this cohort; it is"
              " not a per-patient treatment recommendation.",
              ""]
    with open(path, "w") as fh:
        fh.write("\n".join(lines))


def main_with_args(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort-summary", required=True,
                    help="report/cohort_summary.tsv (cohort_tables)")
    ap.add_argument("--msi-cohort", required=True,
                    help="report/msi_cohort.tsv (collect_msi or the"
                         " header-only tumor-only companion)")
    ap.add_argument("--neoantigen-cohort", required=True,
                    help="report/neoantigen_cohort.tsv (collect_neoantigen"
                         " or the header-only paired companion)")
    ap.add_argument("--hla-loh-cohort", default="",
                    help="report/hla_loh_cohort.tsv (collect_hla_loh or the"
                         " header-only tumor-only companion); its per-patient"
                         " class-I/class-II HLA-LOH calls are folded in"
                         " additively. Optional: when empty or missing the"
                         " HLA-LOH cells are the not_available sentinel.")
    ap.add_argument("--therapies-cohort", default="",
                    help="report/clinical_therapies_cohort.tsv"
                         " (clinical_cohort); its ICB rows are folded in"
                         " additively. Optional: when empty or missing the"
                         " ICB cells are the not_available sentinel.")
    ap.add_argument("--suffixes", default="TD,B,TR",
                    help="comma-separated assay suffixes stripped from"
                         " sample ids to get the patient key"
                         " (default: TD,B,TR; mirrors cohort_tables)")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-md", required=True)
    args = ap.parse_args(argv)

    cohort_rows = read_rows(args.cohort_summary)
    msi_rows = read_rows(args.msi_cohort)
    neo_rows = read_rows(args.neoantigen_cohort)
    therapies_provided = bool(args.therapies_cohort) and \
        os.path.exists(args.therapies_cohort)
    therapy_rows = read_rows(args.therapies_cohort) if therapies_provided \
        else []
    icb_by_patient = collect_icb(therapy_rows, args.suffixes)
    loh_provided = bool(args.hla_loh_cohort) and \
        os.path.exists(args.hla_loh_cohort)
    loh_rows = read_rows(args.hla_loh_cohort) if loh_provided else []
    loh_by_patient = collect_hla_loh(loh_rows, args.suffixes)
    # Column presence must come from the header line, not the rows: a
    # header-only table yields no DictReader rows at all.
    with open(args.cohort_summary, newline="") as fh:
        header = next(csv.reader(fh, delimiter="\t"), [])
    cohort_has_tmb_col = TMB_COL_CODING in header
    joined = join(cohort_rows, msi_rows, neo_rows, icb_by_patient,
                  loh_by_patient, args.suffixes,
                  cohort_has_tmb_col=cohort_has_tmb_col)
    write_tsv(args.out_tsv, joined)
    write_md(args.out_md, joined, str(args.suffixes),
             cohort_has_tmb_col=cohort_has_tmb_col,
             msi_header_only=not msi_rows,
             neo_header_only=not neo_rows,
             therapies_provided=therapies_provided,
             loh_header_only=not loh_rows)
    print(f"[icb_linkage] {len(joined)} patient(s) -> {args.out_tsv}",
          file=sys.stderr)
    return 0


def main() -> int:
    return main_with_args(sys.argv[1:])


if __name__ == "__main__":
    sys.exit(main())
