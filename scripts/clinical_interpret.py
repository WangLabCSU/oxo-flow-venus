#!/usr/bin/env python3
"""Per-patient clinical interpretation: merge evidence streams for venus.

Combines SNV tiering (clinical_tier.py), CNV gene calls (clinical_cnv.py),
fusion candidates (clinical_sv.py), and cohort-level biomarkers (TMB, MSI,
signatures) into:
  {pair_id}.biomarkers.tsv  — actionable biomarker list, AMP tier sorted
  {pair_id}.therapies.tsv   — therapy options per biomarker, with provenance

Therapy matching is BIOMARKER-KEYED, not gene-keyed: the curated NMPA/CSCO
table (resources/clinical/nmpa_oncology_approvals.tsv) carries a
`biomarker_key` (allele/fusion/amp + required confirmation modality) and a
`requires` column that is surfaced on every therapy row. Guard rails:
  - allele-specific keys (KRAS G12C, BRAF V600E, PIK3CA hotspots) match only
    the named protein change, never other variants in the same gene
  - MSI/TMB therapies attach only to the POSITIVE status (never MSS / not-H)
  - fusion therapies require a RESOLVED two-gene call of two DISTINCT genes;
    single-breakpoint/intragenic tumorSV hits are "screening signals"
    (un-tiered, no therapy mapping)
  - ERBB2 amplification carries an IHC/FISH-concordance requirement
  - context_only rows (trial-only / historical-threshold) are emitted with
    context_only=true and never as Tier I/II evidence
  - tumor-type scoping: the table carries a tumor_scope column; a cohort
    declaring --tumor-type suppresses rows whose indication is another
    tumor type (pan_cancer rows always survive); empty --tumor-type disables
    scoping and reproduces the pre-scope behaviour

All tumor-only outputs carry the putative-somatic caveat. Missing inputs
(e.g. MSI in tumor-only cohorts) degrade to honest not_run rows.
"""
import argparse
import os
import re
import sys

import pandas as pd

TIER_ORDER = {"I": 0, "II": 1, "III": 2, "IV": 3, "": 4}
# Canonical per-sample biomarker schema: every emitted row dict carries these
# keys except the not_run/no-call sentinels, which omit nmpa_key. Reindexing to
# this list guarantees the column is present (possibly all-empty) so the cohort
# roll-up schema never varies between samples. Non-destructive (empty only).
BM_COLS = ["class", "biomarker", "amp_tier", "detail", "evidence",
           "therapies_civic", "clinvar_sig", "caveat", "civic_diseases",
           "evidence_types", "nmpa_key",
           "oncokb_level", "oncokb_treatment", "oncokb_mutation_effect",
           "oncokb_oncogenic", "oncokb_fda_level", "oncokb_tumor_type",
           "oncokb_data_version"]
TMB_HIGH_FDA = 13.0        # FDA label since 2026-10-16 traditional approval
TMB_HIGH_LEGACY = 10.0     # historical AMP/ASCO/CAP context (no longer label)
VAF_REPORT_FLOOR = 0.05
DP_REPORT_FLOOR = 20
ALLELE_NMPA_KEYS = {
    ("KRAS", "G12C"): "KRAS G12C snv",
    ("BRAF", "V600E"): "BRAF V600E snv",
    ("PIK3CA", "E545K"): "PIK3CA hotspot snv",
    ("PIK3CA", "H1047R"): "PIK3CA hotspot snv",
}


def msi_status_from_cohort(path, patient):
    t = read_tsv(path)
    if t.empty or "sample" not in t.columns:
        return "", ""
    row = t[t["sample"].astype(str) == str(patient)]
    if row.empty:
        return "", ""
    r = row.iloc[0]
    return (str(r.get("msi_status_wgs", "") or ""),
            str(r.get("msi_status_wes", "") or ""))


def read_tsv_state(path):
    """Return (DataFrame, state) with state in {"missing", "ok", "error"}.

    A present header-only table is state "ok" with an empty DataFrame, which
    is materially different from a missing/unreadable input (zero calls vs
    not_run).  Unreadable present files fail closed at call sites."""
    if not path or not os.path.exists(path):
        return pd.DataFrame(), "missing"
    try:
        return pd.read_csv(path, sep="\t", dtype=str).fillna(""), "ok"
    except Exception as exc:
        sys.stderr.write(f"[clinical_interpret] WARN unreadable {path}: {exc}\n")
        return pd.DataFrame(), "error"


def read_tsv(path):
    return read_tsv_state(path)[0]


def classify_clinvar_sig(sig):
    """Token-aware ClinVar CLNSIG classification.

    Returns one of pathogenic / likely_pathogenic / conflicting / benign /
    other.  Conflicting interpretations (including the substring
    'pathogenicity') are never counted as pathogenic; likely pathogenic is
    reported separately from pathogenic."""
    raw = str(sig or "").strip()
    if not raw:
        return "other"
    tokens = [re.sub(r"[_.,]+", " ", t).strip()
              for t in re.split(r"[|;/,]", raw.lower())]
    tokens = [t for t in tokens if t]
    if any(t.startswith("conflicting") for t in tokens):
        return "conflicting"
    pathogenic = likely = benign = False
    for t in tokens:
        words = t.split()
        if "pathogenic" in words:
            if "likely" in words:
                likely = True
            else:
                pathogenic = True
        if "benign" in words:
            benign = True
    if pathogenic:
        return "pathogenic"
    if likely:
        return "likely_pathogenic"
    if benign:
        return "benign"
    return "other"


def _num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


# Tumor-type scoping (P1): the curated NMPA/CSCO table carries a tumor_scope
# column (gastric_gej / colorectal / pan_cancer / ...). A cohort declares its
# own type via --tumor-type; rows whose indication does not match the cohort
# are eligible for suppression. "pan_cancer" rows (tissue-agnostic approvals:
# MSI-H, TMB-H, NTRK, RET, ...) always survive every cohort. An EMPTY
# --tumor-type (the default) disables scoping entirely and reproduces the
# pre-scope behaviour (every row emitted) — so existing runs are unchanged
# until a cohort opts in.
PAN_CANCER_SCOPE = "pan_cancer"


def filter_nmpa_scope(nmpa, tumor_type):
    """Drop NMPA rows whose tumor_scope does not match the cohort.

    A row survives when (a) no tumor-type was declared, (b) the table has no
    tumor_scope column (older table), (c) the row is pan_cancer, or (d) the
    row's scope is one of the cohort's declared types (comma-separated
    --tumor-type values are OR-ed). Suppression is non-destructive at the
    row level only: it never changes tiers, and a suppressed row simply never
    reaches the therapy table (it was context-only where applicable).
    """
    if nmpa.empty or "tumor_scope" not in nmpa.columns or not tumor_type:
        return nmpa
    wanted = {t.strip().lower() for t in str(tumor_type).split(",") if t.strip()}
    if not wanted:
        return nmpa
    scope = nmpa["tumor_scope"].astype(str).str.strip().str.lower()
    keep = scope.isin(wanted) | (scope == PAN_CANCER_SCOPE)
    return nmpa[keep]


def nmpa_match(key, nmpa):
    if not key:
        return pd.DataFrame()
    return nmpa[nmpa["biomarker_key"] == key]


def fusion_nmpa_key(gene):
    """Resolved-partner gene -> NMPA therapy key (audit M3): the curated
    table folds NTRK1/2/3 under one tissue-agnostic row."""
    return ("NTRK fusion resolved" if str(gene).upper().startswith("NTRK")
            else f"{gene} fusion resolved")


def emit_therapies(rows_out, biomarker, civic_therapies, nmpa, nmpa_key,
                   kb_tag, klass):
    for t in str(civic_therapies or "").split(";"):
        t = t.strip()
        if t:
            rows_out.append({
                "biomarker": biomarker, "therapy": t, "target_or_context": klass,
                "region_or_approval": "CIViC evidence", "line_or_level": "",
                "requires": "", "source": "CIViC", "kb_tag": kb_tag})
    if nmpa_key:
        for _, n in nmpa_match(nmpa_key, nmpa).iterrows():
            if str(n.get("context_only", "")).lower() == "true":
                region = f"{n['approval_region']} [context only]"
            else:
                region = n["approval_region"]
            rows_out.append({
                "biomarker": biomarker, "therapy": n["therapy"],
                "target_or_context": n["biomarker_key"],
                "region_or_approval": region,
                "line_or_level": f"{n['line']}; {n['guideline_context']}",
                "requires": n.get("requires", ""),
                "source": f"NMPA/CSCO curated ({n.get('as_of', '')})",
                "kb_tag": kb_tag})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--patient", required=True)
    ap.add_argument("--snv-evidence", required=True)
    ap.add_argument("--cnv-evidence", required=True)
    ap.add_argument("--sv-evidence", required=True)
    ap.add_argument("--tmb", default="")
    ap.add_argument("--msi", default="")
    ap.add_argument("--msi-cohort", default="",
                    help="report/msi_cohort.tsv (BH-corrected MSI statuses); "
                         "authoritative over the raw --msi summary")
    ap.add_argument("--signatures", default="")
    ap.add_argument("--nmpa", required=True)
    ap.add_argument("--tumor-type", default="",
                    help="cohort tumor type(s), comma-separated (e.g. "
                         "gastric_gej or colorectal); gates NMPA rows whose "
                         "tumor_scope does not match. Empty (default) = no "
                         "scoping, every row emitted (pre-scope behaviour).")
    ap.add_argument("--cohort-mode", default="tumor_only", choices=["tumor_only", "paired"],
                    help="affects somatic-quality caveats (audit m1)")
    ap.add_argument("--pon", default="",
                    help="configured panel-of-normals path used by Mutect2 "
                         "(reported in the TMB provenance detail)")
    ap.add_argument("--msi-mode", default="wgs", choices=["wgs", "wes"],
                    help="assay mode for the raw MSI fallback cutoff "
                         "(WGS 3.5%%, WES 15%%)")
    ap.add_argument("--kb-tag", default="")
    ap.add_argument("--out-biomarkers", required=True)
    ap.add_argument("--out-therapies", required=True)
    args = ap.parse_args()

    snv, snv_state = read_tsv_state(args.snv_evidence)
    if snv_state == "error":
        raise SystemExit(f"[clinical_interpret] SNV evidence table is unreadable: {args.snv_evidence}")
    cnv = read_tsv(args.cnv_evidence)
    sv = read_tsv(args.sv_evidence)
    nmpa = read_tsv(args.nmpa)
    nmpa = filter_nmpa_scope(nmpa, args.tumor_type)

    biomarkers = []
    therapies = []

    # --- SNV/indel evidence ---
    n_snv = n_matched = 0
    if snv_state == "missing":
        biomarkers.append({"class": "SNV/indel", "biomarker": "not_run",
                           "amp_tier": "", "detail": "no SNV evidence table",
                           "evidence": "", "therapies_civic": "",
                           "clinvar_sig": "", "caveat": "",
                           "civic_diseases": "", "evidence_types": ""})
    elif snv.empty:
        # Present header-only table = zero PASS protein-altering calls, NOT
        # a missing/not_run input.  Keep an explicit zero-call row.
        biomarkers.append({
            "class": "SNV/indel",
            "biomarker": "zero calls (0 tiered, 0 CIViC-matched)",
            "amp_tier": "", "detail": "0 SNV/indel calls in evidence table",
            "evidence": "", "therapies_civic": "", "clinvar_sig": "",
            "caveat": ("putative somatic (tumor-only)" if args.cohort_mode == "tumor_only"
                       else "somatic (matched-normal filtered)"),
            "civic_diseases": "", "evidence_types": ""})
    else:
        for _, r in snv.iterrows():
            n_snv += 1
            if r.get("civic_variant_id"):
                n_matched += 1
        # Retain a Tier III row too when it carries an allele-specific NMPA key
        # (KRAS G12C / BRAF V600E / PIK3CA E545K,H1047R): the NMPA/CSCO source
        # is independent of CIViC, so an actionable allele that the CIViC dump
        # happens not to cover must still reach emit_therapies. Non-destructive:
        # only widens the keep set, never removes a previously kept row. (audit:
        # latent gap — Tier III `no_kb_match` allele-keyed variants were dropped
        # before the L206 allele-key lookup could attach the NMPA row.)
        allele_mask = pd.Series(
            list(zip(snv["gene"], snv["hgvsp"])), index=snv.index).isin(ALLELE_NMPA_KEYS)
        if "oncokb_level" in snv.columns:
            oncokb_mask = snv["oncokb_level"].astype(str).str.strip().ne("")
        else:
            oncokb_mask = pd.Series(False, index=snv.index)
        keep = snv[snv["amp_tier"].isin(["I", "II", "IV"])
                   | snv["civic_variant_id"].astype(bool) | allele_mask
                   | oncokb_mask]
        for _, r in keep.iterrows():
            detail = (f"VAF={r['tumor_vaf']} DP={r['tumor_dp']} "
                      f"gnomAD_AF={r['gnomad_af']} cons={r['consequence']}")
            if r["clinvar_sig"]:
                caveat = f"germline context: {r['clinvar_sig']}"
            else:
                caveat = ("putative somatic (tumor-only)" if args.cohort_mode == "tumor_only"
                          else "somatic (matched-normal filtered)")
            vaf, dp = _num(r["tumor_vaf"]), _num(r["tumor_dp"])
            if (vaf == vaf and vaf < VAF_REPORT_FLOOR) or (dp == dp and dp < DP_REPORT_FLOOR):
                caveat += (f" [below common reporting floor VAF>={VAF_REPORT_FLOOR}, "
                           f"DP>={DP_REPORT_FLOOR}]")
            allele_key = ALLELE_NMPA_KEYS.get((r["gene"], r["hgvsp"]), "")
            biomarkers.append({
                "class": "SNV/indel",
                "biomarker": f"{r['gene']} {r['hgvsp'] or r['alt']} "
                             f"({r['chrom']}:{r['pos']}{r['ref']}>{r['alt']})",
                "amp_tier": r["amp_tier"], "detail": detail,
                "evidence": r["evidence_source"],
                "therapies_civic": r["civic_therapies"],
                "clinvar_sig": r["clinvar_sig"],
                "caveat": caveat,
                "civic_diseases": r.get("civic_diseases", ""),
                "evidence_types": r.get("civic_evidence_types", ""),
                "nmpa_key": allele_key,
                "oncokb_level": r.get("oncokb_level", ""),
                "oncokb_treatment": r.get("oncokb_treatment", ""),
                "oncokb_mutation_effect": r.get("oncokb_mutation_effect", ""),
                "oncokb_oncogenic": r.get("oncokb_oncogenic", ""),
                "oncokb_fda_level": r.get("oncokb_fda_level", ""),
                "oncokb_tumor_type": r.get("oncokb_tumor_type", ""),
                "oncokb_data_version": r.get("oncokb_data_version", ""),
            })
            emit_therapies(therapies, biomarkers[-1]["biomarker"],
                           r["civic_therapies"], nmpa, allele_key,
                           args.kb_tag, "SNV/indel")
        if keep.empty:
            biomarkers.append({
                "class": "SNV/indel",
                "biomarker": f"no retained calls ({n_snv} tiered, {n_matched} CIViC-matched)",
                "amp_tier": "", "detail": "no Tier I/II and no CIViC-matched variant",
                "evidence": "", "therapies_civic": "", "clinvar_sig": "",
                "caveat": "", "civic_diseases": "", "evidence_types": ""})

    # --- CNV gene calls (amplification-type rows carry "<gene> amp" keys) ---
    if cnv.empty:
        biomarkers.append({"class": "CNV", "biomarker": "no_panel_calls",
                           "amp_tier": "", "detail": "no actionable CNV gene call",
                           "evidence": "", "therapies_civic": "",
                           "clinvar_sig": "", "caveat": "",
                           "civic_diseases": "", "evidence_types": ""})
    else:
        for _, r in cnv.iterrows():
            ec = f" + ecDNA evidence" if r.get("ecDNA_evidence") == "yes" else ""
            is_amp = "amplification" in r["call"]
            is_del = "deletion" in r["call"]
            nmpa_key = f"{r['gene']} amp" if is_amp else ""
            # audit M4: BRCA1/2 biallelic loss surfaces the PARP trial-context
            # row as context only — never as germline-grade pathogenicity.
            if is_del and r["gene"] in ("BRCA1", "BRCA2"):
                nmpa_key = "BRCA1/2 loss (somatic, context)"
            caveat = ("putative somatic (tumor-only)" if args.cohort_mode == "tumor_only"
                      else "somatic (matched-normal filtered)")
            if r["gene"] == "ERBB2" and is_amp:
                caveat += "; HER2 positivity requires IHC3+/ISH+ concordance (DNA amp alone insufficient)"
            # audit M5: tier is per-gene evidence from the panel table, not a
            # blanket Tier II.
            tier = str(r.get("amp_tier", "") or "III")
            biomarkers.append({
                "class": "CNV",
                "biomarker": f"{r['gene']} {r['call']}",
                "amp_tier": tier,
                "detail": f"{r['segment']} log2={r['segment_log2']} cn={r['segment_cn']}{ec}",
                "evidence": "CNVkit+panel",
                "therapies_civic": "",
                "clinvar_sig": "", "caveat": caveat,
                "civic_diseases": "", "evidence_types": "",
                "nmpa_key": nmpa_key,
            })
            emit_therapies(therapies, biomarkers[-1]["biomarker"], "", nmpa,
                           nmpa_key, args.kb_tag, "CNV")

    # --- Fusion candidates: resolved = Tier II + therapy mapping; ---
    # unresolved single-breakpoint / intragenic tumorSV = un-tiered screening.
    if sv.empty:
        biomarkers.append({"class": "SV/fusion", "biomarker": "no_panel_candidates",
                           "amp_tier": "", "detail": "no actionable fusion candidate",
                           "evidence": "", "therapies_civic": "",
                           "clinvar_sig": "", "caveat": "",
                           "civic_diseases": "", "evidence_types": ""})
    else:
        for _, r in sv.iterrows():
            g5 = str(r.get("gene_5_call", "") or "")
            g3 = str(r.get("gene_3_call", "") or "")
            # Two distinct genes are required for a resolved fusion; an
            # intragenic BND (gene_5_call == gene_3_call) is never a
            # two-gene fusion and must not acquire Tier II/therapy rows.
            resolved = bool(g5) and bool(g3) and g5.upper() != g3.upper()
            if resolved:
                # audit M3/M5: fold NTRK1/2/3 onto the curated NTRK row; tier
                # II only when an approved (non-context) therapy row matched.
                genes = (r["gene_5_call"], r["gene_3_call"])
                keys = sorted({fusion_nmpa_key(g) for g in genes})
                has_approved = any(
                    str(n.get("context_only", "")).lower() != "true"
                    for k in keys for _, n in nmpa_match(k, nmpa).iterrows())
                fmode = ("tumor-only; " if args.cohort_mode == "tumor_only" else "")
                biomarkers.append({
                    "class": "SV/fusion",
                    "biomarker": f"{r['fusion_candidate']} fusion",
                    "amp_tier": "II" if has_approved else "",
                    "detail": f"{r['breakpoint1']} / {r['breakpoint2']} [{r['scoring']}]",
                    "evidence": "curated fusion panel",
                    "therapies_civic": "", "clinvar_sig": "",
                    "caveat": f"{fmode}confirm by RNA/FISH",
                    "civic_diseases": "", "evidence_types": "",
                    "nmpa_key": ";".join(keys),
                })
                for k in keys:
                    emit_therapies(therapies, biomarkers[-1]["biomarker"], "",
                                   nmpa, k, args.kb_tag, "SV/fusion")
            else:
                ghit = r.get("gene_5_call") or r.get("gene_3_call")
                intragenic = bool(g5) and bool(g3) and g5.upper() == g3.upper()
                scoring = str(r.get("scoring", "") or "")
                unfused_ev = (
                    "tumorSV coordinate screen (unscored)"
                    if ("tumorSV" in scoring or args.cohort_mode == "tumor_only")
                    else f"{scoring or 'somaticSV'} coordinate screen")
                biomarkers.append({
                    "class": "SV/fusion screening",
                    "biomarker": f"{r['fusion_candidate']} (screening signal)",
                    "amp_tier": "",
                    "detail": (f"{r['breakpoint1']} / {r['breakpoint2']} "
                               f"[{r['scoring']}] — "
                               + ("intragenic rearrangement in "
                                  f"{ghit}; NOT a two-gene fusion"
                                  if intragenic else
                                  f"un-resolved single breakpoint in {ghit}; "
                                  "NOT evidence of an actionable fusion")),
                    "evidence": unfused_ev,
                    "therapies_civic": "", "clinvar_sig": "",
                    "caveat": "no therapy mapping; confirm partner by RNA/long-read",
                    "civic_diseases": "", "evidence_types": "",
                })

    # --- TMB: dual-threshold (FDA >=13 label since 2026-10-16; >=10 legacy),
    # with germline-contamination quantification from the SNV evidence table.
    n_path = n_likely = n_conflict = germline_af = 0
    if snv_state == "ok" and not snv.empty:
        sig_classes = snv["clinvar_sig"].map(classify_clinvar_sig)
        n_path = int((sig_classes == "pathogenic").sum())
        n_likely = int((sig_classes == "likely_pathogenic").sum())
        n_conflict = int((sig_classes == "conflicting").sum())
        af = pd.to_numeric(snv["gnomad_af"], errors="coerce")
        germline_af = int((af > 0.001).sum())
    tmb, tmb_state = read_tsv_state(args.tmb)
    if tmb_state == "error":
        raise SystemExit(f"[clinical_interpret] TMB table is unreadable: {args.tmb}")
    if tmb_state == "ok" and tmb.empty:
        raise SystemExit(
            f"[clinical_interpret] TMB table {args.tmb} has a header but no "
            "sample row; expected a zero-call row from tmb_from_maf.py --samples")
    if tmb_state == "missing":
        biomarkers.append({"class": "TMB", "biomarker": "not_run", "amp_tier": "",
                           "detail": "TMB table missing", "evidence": "",
                           "therapies_civic": "", "clinvar_sig": "", "caveat": "",
                           "civic_diseases": "", "evidence_types": ""})
    else:
        row = tmb.iloc[0]
        val = _num(row.get("tmb_mut_per_mb"))
        if val != val:
            biomarkers.append({"class": "TMB", "biomarker": "unreadable TMB value",
                               "amp_tier": "",
                               "detail": f"raw row: {row.to_dict()}",
                               "evidence": "", "therapies_civic": "",
                               "clinvar_sig": "", "caveat": "",
                               "civic_diseases": "", "evidence_types": ""})
        else:
            germline_note = ""
            if snv_state == "ok":
                if args.cohort_mode == "tumor_only":
                    gmode = (f"tumor-only, PoN {args.pon}" if args.pon
                             else "tumor-only, PoN not specified")
                else:
                    gmode = (f"matched-normal cohort, PoN {args.pon}" if args.pon
                             else "matched-normal cohort, PoN not specified")
                germline_note = (
                    f"; germline screen: {n_path} pathogenic + {n_likely} likely "
                    f"pathogenic + {n_conflict} conflicting (excluded) ClinVar "
                    f"significance + {germline_af} gnomAD_AF>0.001 of {n_snv} "
                    f"coding rows ({gmode})")
            if val >= TMB_HIGH_FDA:
                tier, bio = "I", f"TMB-H (FDA >=13: {val} mut/Mb coding)"
                nmpa_key = "TMB-H (FDA >=13 mut/Mb)"
            elif val >= TMB_HIGH_LEGACY:
                tier, bio = "", (f"TMB borderline (10-<13 legacy: {val} mut/Mb)")
                nmpa_key = "TMB borderline (10-<13 mut/Mb)"
            else:
                tier, bio, nmpa_key = "", f"not TMB-H ({val} mut/Mb coding)", ""
            biomarkers.append({
                "class": "TMB", "biomarker": bio, "amp_tier": tier,
                "detail": (f"coding {row.get('coding_mb', '')}Mb denominator; "
                           f"all-somatic {row.get('all_somatic_mut_per_mb', '')} "
                           f"mut/Mb (research){germline_note}"),
                "evidence": f"FDA label >=13 (2026-10-16); legacy >=10 (AMP/ASCO/CAP)",
                "therapies_civic": "immune checkpoint inhibitor context" if tier else "",
                "clinvar_sig": "",
                "caveat": ("tumor-only TMB overestimates vs paired"
                           if args.cohort_mode == "tumor_only"
                           else "matched-normal cohort TMB"),
                "civic_diseases": "", "evidence_types": "",
            })
            emit_therapies(therapies, bio,
                           "immune checkpoint inhibitor" if tier else "",
                           nmpa, nmpa_key, args.kb_tag, "TMB")

    # --- MSI ---
    # Authoritative call: the BH-corrected report/msi_cohort.tsv (collect_msi.py)
    # gives msi_status_wgs (WGS 3.5%, Niu et al. 2014, Bioinformatics) and
    # msi_status_wes (15%). The raw deliver/<pair>.msi.tsv has only
    # total/unstable/% and no status column, so
    # a dictionary-string parse of it can never yield "MSI-H" -- that was the
    # gap that starved the MSI-H NMPA row. Prefer the cohort table; fall back to
    # the raw summary only when the cohort table is unavailable.
    msi = read_tsv(args.msi)
    st_wgs, st_wes = msi_status_from_cohort(args.msi_cohort, args.patient)
    if msi.empty and not st_wgs and not st_wes:
        biomarkers.append({"class": "MSI", "biomarker": "not_run", "amp_tier": "",
                           "detail": "MSI requires paired normal (tumor-only cohort)",
                           "evidence": "", "therapies_civic": "", "clinvar_sig": "",
                           "caveat": "", "civic_diseases": "", "evidence_types": ""})
    else:
        if st_wgs or st_wes:
            is_msih = ("msi-h" in st_wgs.lower()) or ("msi-h" in st_wes.lower())
            status = f"{st_wgs or 'NA'} (WGS 3.5%) / {st_wes or 'NA'} (WES 15%)"
            src = ("report/msi_cohort.tsv (BH-corrected; "
                   "WGS 3.5% Niu et al. 2014, WES 15%)")
            raw = (f"raw {msi.iloc[0].get('Number_of_Unstable_Sites', '?')}"
                   f"/{msi.iloc[0].get('Total_Number_of_Sites', '?')} "
                   f"sites={msi.iloc[0].get('%', '?')}%"
                   if not msi.empty else "raw summary unavailable")
        else:
            # cohort table missing that sample: fall back to a raw pct parse
            # using the assay-specific cutoff (WGS 3.5%, WES/panel 15%), never
            # the WGS threshold for a WES/panel cohort.
            cutoff = 15.0 if args.msi_mode == "wes" else 3.5
            mode_lbl = "WES" if args.msi_mode == "wes" else "WGS"
            pct = _num(msi.iloc[0].get("%", "")) if not msi.empty else float("nan")
            is_msih = pct == pct and pct >= cutoff
            status = (f"{pct:.2f}% unstable (raw {mode_lbl} cutoff {cutoff:g}%; "
                      f"cohort table row absent)")
            src = "deliver/<pair>.msi.tsv (raw MSIsensor-pro)"
            raw = ""
        biomarkers.append({
            "class": "MSI", "biomarker": f"MSI status: {status}",
            "amp_tier": "I" if is_msih else "",
            "detail": f"MSIsensor-pro; {src}" + (f"; {raw}" if raw else ""),
            "evidence": "",
            "therapies_civic": "ICI (pembro/nivo±ipi/envafolimab)" if is_msih else "",
            "clinvar_sig": "", "caveat": "",
            "civic_diseases": "", "evidence_types": "",
        })
        if is_msih:
            emit_therapies(therapies, f"MSI status: {status}", "ICI", nmpa,
                           "MSI-H positive", args.kb_tag, "MSI")

    # --- SBS signature context ---
    sig = read_tsv(args.signatures)
    if not sig.empty:
        if "Signature" in sig.columns:
            frac = pd.to_numeric(sig.get("Exposure_Fraction"), errors="coerce")
            top2 = sig.assign(_f=frac.fillna(0)).sort_values("_f", ascending=False).head(2)
            detail = ", ".join(f"{r['Signature']}={r['_f']:.2f}"
                               for _, r in top2.iterrows())
        else:
            top = sig.iloc[0].to_dict()
            pairs_ = sorted(((k, v) for k, v in top.items() if v),
                            key=lambda kv: -float(kv[1] or 0))[:2]
            detail = ", ".join(f"{k}={float(v):.2f}" for k, v in pairs_)
        biomarkers.append({
            "class": "SBS signature", "biomarker": "exposure context",
            "amp_tier": "", "detail": detail, "evidence": "COSMIC v3.1 NNLS",
            "therapies_civic": "", "clinvar_sig": "",
            "caveat": "context only (e.g. SBS17 = oxidative/gastric)" if "SBS17" in detail else "",
            "civic_diseases": "", "evidence_types": "",
        })

    bm = pd.DataFrame(biomarkers)
    # Guarantee the canonical column set even when a sample only produced
    # sentinel rows (no SNV/CNV/SV calls carry nmpa_key). Without this the
    # per-sample schema varies and the cohort roll-up silently drops the
    # column for a cohort whose samples happen to be all-sentinel — which is
    # exactly the gastric_gej cohort. Additive: absent column is added empty.
    bm = bm.reindex(columns=BM_COLS).astype(object).fillna("")
    if not bm.empty:
        bm["_o"] = bm["amp_tier"].map(TIER_ORDER)
        bm = bm.sort_values(["_o", "class", "biomarker"]).drop(columns="_o")
    bm.to_csv(args.out_biomarkers, sep="\t", index=False)

    # dedupe identical therapy rows (same biomarker+therapy+region+requires)
    th = pd.DataFrame(therapies, columns=[
        "biomarker", "therapy", "target_or_context", "region_or_approval",
        "line_or_level", "requires", "source", "kb_tag"])
    if not th.empty:
        th = th.drop_duplicates()
    th.to_csv(args.out_therapies, sep="\t", index=False)
    sys.stderr.write(f"[clinical_interpret] {len(bm)} biomarkers, "
                     f"{len(th)} therapy rows -> {args.out_biomarkers}\n")


if __name__ == "__main__":
    main()
