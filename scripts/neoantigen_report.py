#!/usr/bin/env python3
"""Neoantigen report for venus (venus#31): pVACseq output -> burden + QC.

Consumes the pVACseq filtered report(s) (binding-threshold survivors) plus the
SpecHLA allele table and the pair's RNA featureCounts, and emits:
  - candidates TSV: best-scoring row per (class, gene, epitope, HLA allele),
    with gene TPM annotated (TESLA expression filter: TPM >= 1). MHC-I
    (MHCflurry) and, when --pvac-tsv-class2 is supplied, MHC-II
    (MHCnuggetsII/MixMHC2pred) candidates share the file, discriminated by
    the leading mhc_class column (I/II).
  - summary TSV (long metric/value/detail — cohort-concatenable)
  - markdown section: burden, QC, top candidates, honest caveats

Honesty rules:
  - MHC-I is MHCflurry; MHC-II is MHCnuggetsII + MixMHC2pred (both free —
    no DTU academic license). If the class-II table is absent the class-II
    rows say not_produced, never silence.
  - tumor-only mode keeps a qualitative germline-residue caveat on every
    burden number (tumor-only calling has no matched normal; germline
    polymorphisms can masquerade as somatic candidates)
  - no candidates / unparseable input -> fixed-schema rows, never an empty TSV
Column matching is alias-based against pVACtools 7.x filtered.tsv real
column names (Best MT IC50 Score / Gene Name / ...); unknown headers fail
loud with the header dump. The optional class-II table fails SOFT (a
not_produced row) because pVACtools legitimately writes no MHC_Class_II
report when no class-II allele was typed.
Stdlib only.
"""
import argparse
import csv
import gzip
import os
import sys

CAND_COLS = ["mhc_class", "gene", "variant_type", "hla_allele", "epitope",
             "aa_change", "protein_position", "mt_score_nm", "mt_percentile",
             "tumor_vaf", "gene_tpm", "expr_pass", "transcript"]
# Appended to candidates output ONLY when --scrna-corr carries rows, so the
# base schema stays stable for existing consumers.
SCRNA_CAND_COLS = ["scrna_pct_expressing", "scrna_per_cluster_pct", "scrna_note"]
SUMMARY_COLS = ["class", "metric", "value", "detail"]

CLASS_II_ALPHA = ["DMA", "DOA", "DPA1", "DQA1", "DQA2", "DRA"]
CLASS_II_BETA = ["DMB", "DOB", "DPB1", "DQB1", "DQB2",
                 "DRB1", "DRB2", "DRB3", "DRB4", "DRB5"]

ALIASES = {
    "gene": ["Gene Name", "Gene"],
    "variant_type": ["Variant Type"],
    "hla_allele": ["HLA Allele"],
    "epitope": ["MT Epitope Seq", "Mutant Peptide", "Epitope Seq"],
    "aa_change": ["Mutation", "AMINO_ACID_CHANGE", "Amino Acid Change"],
    "protein_position": ["Protein Position"],
    "mt_score_nm": ["Best MT IC50 Score", "Median MT IC50 Score", "MT Score",
                    "MHC Score", "IC50"],
    "mt_percentile": ["Best MT Percentile", "Median MT Percentile",
                      "MT Percentile", "Percentile"],
    "tumor_vaf": ["Tumor DNA VAF", "VAF"],
    "transcript": ["Transcript"],
}


def open_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    return opener(path, "rt")


def _read_table(path, required=True):
    """Parse a pVACseq filtered TSV. required=True -> fail loud on a bad
    header (the class-I contract); required=False -> return [] with a stderr
    note (the optional class-II contract, since pVACtools writes no
    MHC_Class_II report when no class-II allele was typed)."""
    with open_tsv(path) as fh:
        lines = fh.read().splitlines()
    if not lines:
        if required:
            raise SystemExit(f"[neoantigen_report] {path} is empty")
        sys.stderr.write(f"[neoantigen_report] {path} is empty — class-II "
                         f"predictions not produced\n")
        return []
    header = lines[0].split("\t")
    lower = {h.strip().lower(): h for h in header}
    colmap = {}
    for canon, aliases in ALIASES.items():
        for a in aliases:
            if a.lower() in lower:
                colmap[canon] = lower[a.lower()]
                break
    missing = [c for c in ("gene", "epitope", "hla_allele", "mt_score_nm")
               if c not in colmap]
    if missing:
        if required:
            sys.exit(f"[neoantigen_report] {path}: missing columns {missing}; "
                     f"header was: {header}")
        sys.stderr.write(f"[neoantigen_report] {path}: no class-II table "
                         f"(missing {missing}) — treating as not_produced\n")
        return []
    rows = []
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) < len(header):
            parts += [""] * (len(header) - len(parts))
        rows.append({c: parts[header.index(h)]
                     for c, h in colmap.items()})
    return rows


def read_table(path):
    return _read_table(path, required=True)


def read_tpm_map(counts_path, gene_map_path):
    """featureCounts (Ensembl gene_id) + gtf gene map -> {symbol: TPM}."""
    symbol_of = {}
    try:
        with open(gene_map_path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                symbol_of[r["gene_id"].strip()] = r["symbol"].strip()
    except (OSError, KeyError, csv.Error) as exc:
        sys.stderr.write(f"[neoantigen_report] gene map unreadable ({exc}); "
                         f"TPM annotation will be empty\n")
        return {}
    opener = gzip.open if counts_path.endswith(".gz") else open
    try:
        with opener(counts_path) as fh:
            # featureCounts emits a '# Program:...' command line BEFORE the
            # real "Geneid" header row — anchor on the Geneid line itself.
            lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
        hidx = next(i for i, ln in enumerate(lines) if ln.startswith("Geneid"))
        header = lines[hidx].split("\t")
        lines = lines[hidx:]
        i_gene = header.index("Geneid") if "Geneid" in header else 0
        i_len = header.index("Length")
        i_cnt = len(header) - 1  # last column = the single sample
        denom = 0.0
        per_gene = {}
        for ln in lines[1:]:
            p = ln.split("\t")
            if len(p) <= max(i_len, i_cnt) or p[i_gene] == "Geneid":
                continue
            try:
                cnt = float(p[i_cnt])
            except ValueError:
                continue
            rpk = cnt / float(p[i_len]) if float(p[i_len]) else 0.0
            per_gene[p[i_gene]] = rpk
            denom += rpk
        scale = 1e6 / denom if denom else 0.0
        return {symbol_of[gid]: rpk * scale
                for gid, rpk in per_gene.items() if gid in symbol_of}
    except (OSError, ValueError, IndexError) as exc:
        sys.stderr.write(f"[neoantigen_report] counts unreadable ({exc}); "
                         f"TPM annotation will be empty\n")
        return {}


def read_scrna_corr(path):
    """scrna_corroboration.py TSV -> {gene: {pct, per_cluster, note}}.

    Missing file / unreadable rows degrade to {} with a stderr warning (the
    corroboration is optional by design); a present-but-malformed HEADER
    fails loud, matching this script's other input contracts.
    """
    with open_tsv(path) as fh:
        lines = fh.read().splitlines()
    if not lines:
        sys.exit(f"[neoantigen_report] {path} is empty")
    header = lines[0].split("\t")
    expected = ["gene", "n_cells_total", "n_expressing", "pct_expressing",
                "mean_expr_positive", "per_cluster_pct", "note"]
    if header != expected:
        sys.exit(f"[neoantigen_report] {path}: unexpected header {header} — "
                 f"expected {expected} (scrna_corroboration.py output)")
    out = {}
    for ln in lines[1:]:
        p = ln.split("\t")
        if len(p) < 7 or not p[0]:
            continue
        out[p[0]] = {"pct": p[3], "per_cluster": p[5], "note": p[6]}
    return out


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("inf")


def best_per_key(rows, mhc_class):
    """Best (lowest IC50) row per (class, gene, epitope, HLA). Distinct
    variant isoforms yielding the same key collapse into the best-scoring
    row — the burden metric counts unique neoepitopes, not unique variants
    (audit m4)."""
    best = {}
    for r in rows:
        key = (r.get("gene", ""), r.get("epitope", ""), r.get("hla_allele", ""))
        cur = best.get(key)
        if cur is None or fnum(r.get("mt_score_nm")) < fnum(cur.get("mt_score_nm")):
            best[key] = r
    for r in best.values():
        r["mhc_class"] = mhc_class
    return list(best.values())


def is_frameshift(vt):
    v = (vt or "").strip().lower()
    return v == "fs" or "frameshift" in v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pvac-tsv", required=True)
    ap.add_argument("--pvac-tsv-class2", default="",
                    help="pVACseq MHC_Class_II filtered.tsv (optional) — "
                         "adds MHC-II candidates + burden rows")
    ap.add_argument("--hla-tsv", required=True)
    ap.add_argument("--usable-alleles", default="",
                    help="pvac_alleles.txt — the predictor-usable allele list")
    ap.add_argument("--counts", default="")
    ap.add_argument("--gene-map", default="")
    ap.add_argument("--scrna-corr", default="",
                    help="scrna_corroboration.py TSV (optional) — adds "
                         "scrna_* columns + a summary row")
    ap.add_argument("--patient", required=True)
    ap.add_argument("--mode", default="tumor_only",
                    choices=["tumor_only", "paired"])
    ap.add_argument("--strong-nm", type=float, default=500.0)
    ap.add_argument("--high-aff-nm", type=float, default=100.0)
    ap.add_argument("--expr-tpm", type=float, default=1.0)
    ap.add_argument("--predictors", default="MHCflurry")
    ap.add_argument("--class2-predictors", default="MHCnuggetsII MixMHC2pred")
    ap.add_argument("--top-n", type=int, default=20)
    ap.add_argument("--out-candidates", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-md", required=True)
    args = ap.parse_args()

    rows = read_table(args.pvac_tsv)
    cands1 = best_per_key(rows, "I")

    class2_rows = []
    class2_produced = False
    if args.pvac_tsv_class2 and os.path.exists(args.pvac_tsv_class2):
        class2_rows = _read_table(args.pvac_tsv_class2, required=False)
        class2_produced = bool(class2_rows)
    cands2 = best_per_key(class2_rows, "II") if class2_rows else []

    tpm = (read_tpm_map(args.counts, args.gene_map)
           if args.counts and args.gene_map else {})
    for r in cands1 + cands2:
        v = tpm.get(r.get("gene", ""))
        r["gene_tpm"] = f"{v:.2f}" if v is not None else ""
        r["expr_pass"] = ("yes" if v is not None and v >= args.expr_tpm
                          else "no")

    # scRNA corroboration (venus#31 P1 item 5): optional per-gene %positive
    # from the pair's own filter_feature.h5ad. Empty input => base schema.
    # CAVEAT travels with the data: dnbc4tools h5ad has NO malignant-cell
    # annotation, so the percentage is over ALL filtered cells — a coarse
    # signal, never tumor-cell expression prevalence.
    corr = read_scrna_corr(args.scrna_corr) if args.scrna_corr else {}
    for r in cands1 + cands2:
        c = corr.get(r.get("gene", ""))
        r["scrna_pct_expressing"] = c["pct"] if c else ""
        r["scrna_per_cluster_pct"] = c["per_cluster"] if c else ""
        r["scrna_note"] = (c["note"] if c else
                           ("no_scrna_corroboration_run" if args.scrna_corr
                            else ""))

    for r in cands1 + cands2:
        r["_s"] = fnum(r.get("mt_score_nm"))
    cands = cands1 + cands2
    cands.sort(key=lambda r: (r["mhc_class"], r["_s"]))

    n_strong = sum(1 for r in cands1 if r["_s"] <= args.strong_nm)
    n_highaff = sum(1 for r in cands1 if r["_s"] <= args.high_aff_nm)
    n_fs = sum(1 for r in cands1 if r["_s"] <= args.strong_nm
               and is_frameshift(r.get("variant_type", "")))
    strong_rows = [r for r in cands1 if r["_s"] <= args.strong_nm]
    n_tpm_pass = sum(1 for r in strong_rows if r["expr_pass"] == "yes")

    n2_reported = len(class2_rows)
    n2_strong = sum(1 for r in cands2 if r["_s"] <= args.strong_nm)
    n2_highaff = sum(1 for r in cands2 if r["_s"] <= args.high_aff_nm)
    n2_fs = sum(1 for r in cands2 if r["_s"] <= args.strong_nm
                and is_frameshift(r.get("variant_type", "")))

    typed = set()
    class2_chains = set()
    with open(args.hla_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in ("allele_1", "allele_2"):
                a = r.get(k, "").strip()
                if not a:
                    continue
                typed.add(a)
                bare = a[4:] if a.startswith("HLA-") else a
                if any(bare.startswith(p)
                       for p in CLASS_II_ALPHA + CLASS_II_BETA):
                    class2_chains.add(bare)
    usable = set()
    if args.usable_alleles and os.path.exists(args.usable_alleles):
        with open(args.usable_alleles) as fh:
            usable = {a.strip() for a in fh.read().split(",") if a.strip()}

    mode_caveat = (
        "tumor-only: putative somatic — without a matched normal, germline "
        "polymorphisms can masquerade as somatic candidates; burden numbers "
        "are screening signals, not clinical quantitation"
        if args.mode == "tumor_only" else
        "paired (matched normal filtered); still research-grade, orthogonal "
        "confirmation required")
    class2_note = (
        f"MHC-II via {args.class2_predictors} (both free/open — no DTU "
        f"academic license needed); applied to the {len(class2_chains)} "
        f"typed class-II chain(s), paired into heterodimers by pVACtools"
        if class2_produced else
        f"MHC-II ({args.class2_predictors}) table not produced for this "
        f"sample — no class-II allele typed or no class-II binding survived "
        f"the filter; this is an explicit not_produced, not an omission")

    summary = [
        {"class": "neoantigen", "metric": "hla_alleles_typed",
         "value": len(typed), "detail": ";".join(sorted(typed))},
        {"class": "neoantigen", "metric": "hla_alleles_predictor_usable",
         "value": len(usable), "detail": ";".join(sorted(usable))},
        {"class": "neoantigen", "metric": "predictors", "value": args.predictors,
         "detail": class2_note},
        {"class": "neoantigen", "metric": "candidates_reported", "value": len(rows),
         "detail": "MHC-I rows surviving pVACseq's reported filter set"},
        {"class": "neoantigen", "metric": "unique_candidates",
         "value": len(cands1),
         "detail": "MHC-I best row per (gene, epitope, HLA); counts unique "
                   "neoepitopes, not unique variants"},
        {"class": "neoantigen", "metric": "burden_strong_500nM",
         "value": n_strong,
         "detail": f"MHC-I unique epitopes MT IC50 <= {args.strong_nm:g} nM"},
        {"class": "neoantigen", "metric": "burden_highaff_100nM",
         "value": n_highaff,
         "detail": f"MHC-I IC50 <= {args.high_aff_nm:g} nM (high-affinity "
                   f"bucket; TESLA consensus model optimum was IC50<34 nM "
                   f"with tumor abundance>33 TPM and stability>1.4h — "
                   f"Wells 2020)"},
        {"class": "neoantigen", "metric": "frameshift_neoantigens",
         "value": n_fs, "detail": "frameshift-derived among MHC-I strong "
                                  "binders"},
        {"class": "neoantigen", "metric": "expr_tpm_pass",
         "value": n_tpm_pass,
         "detail": f"MHC-I strong binders with gene TPM >= {args.expr_tpm:g} "
                   f"(common-practice expression filter; {len(tpm)} gene "
                   f"symbols mapped)"},
        {"class": "neoantigen", "metric": "class2_hla_chains_typed",
         "value": len(class2_chains), "detail": ";".join(sorted(class2_chains))},
        {"class": "neoantigen", "metric": "class2_candidates_reported",
         "value": n2_reported,
         "detail": "MHC-II rows surviving pVACseq's reported filter set"},
        {"class": "neoantigen", "metric": "class2_unique_candidates",
         "value": len(cands2),
         "detail": "MHC-II best row per (gene, epitope, HLA heterodimer)"},
        {"class": "neoantigen", "metric": "class2_burden_strong_500nM",
         "value": n2_strong,
         "detail": f"MHC-II unique epitopes MHCnuggetsII MT IC50 <= "
                   f"{args.strong_nm:g} nM"},
        {"class": "neoantigen", "metric": "class2_burden_highaff_100nM",
         "value": n2_highaff,
         "detail": f"MHC-II MHCnuggetsII IC50 <= {args.high_aff_nm:g} nM"},
        {"class": "neoantigen", "metric": "class2_frameshift_neoantigens",
         "value": n2_fs, "detail": "frameshift-derived among MHC-II strong "
                                   "binders"},
        {"class": "neoantigen", "metric": "mode", "value": args.mode,
         "detail": mode_caveat},
    ]
    if corr:
        n_corr = sum(1 for r in cands if r["scrna_pct_expressing"])
        n_not_found = sum(1 for r in cands
                          if r.get("scrna_note") == "gene_not_in_scRNA_matrix")
        summary.append({
            "class": "neoantigen", "metric": "scrna_pct_expressing",
            "value": n_corr,
            "detail": f"candidate genes with scRNA corroboration from the "
                      f"pair's own filter_feature.h5ad; %positive is over "
                      f"ALL filtered cells — NO malignant-cell annotation "
                      f"exists in the h5ad, so a low pct can mean low tumor "
                      f"fraction, not absent expression; {n_not_found} gene"
                      f"s absent from the matrix (explicit note, not silent "
                      f"zero)"})
    out_cand_cols = CAND_COLS + (SCRNA_CAND_COLS if corr else [])

    with open(args.out_summary, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY_COLS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(summary)

    with open(args.out_candidates, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=out_cand_cols, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for r in cands:
            w.writerow({c: r.get(c, "") for c in out_cand_cols})

    with open(args.out_md, "w") as fh:
        fh.write(f"## Neoantigen candidates — {args.patient}\n\n")
        fh.write(f"- HLA alleles typed: **{len(typed)}** "
                 f"({', '.join(sorted(typed)) or 'none'}); predictor-usable: "
                 f"{len(usable)}\n")
        fh.write(f"- **MHC-I** unique candidates: {len(cands1)}; "
                 f"**{n_strong}** strong binders (<= {args.strong_nm:g} nM), "
                 f"{n_highaff} high-affinity (<= {args.high_aff_nm:g} nM); "
                 f"{n_fs} frameshift-derived\n")
        if class2_produced:
            fh.write(f"- **MHC-II** unique candidates: {len(cands2)}; "
                     f"**{n2_strong}** strong binders (<= {args.strong_nm:g} "
                     f"nM), {n2_highaff} high-affinity (<= "
                     f"{args.high_aff_nm:g} nM); {n2_fs} frameshift-derived; "
                     f"{len(class2_chains)} class-II chain(s) typed\n")
        else:
            fh.write(f"- **MHC-II**: not produced for this sample "
                     f"(no class-II allele typed or no class-II binding "
                     f"survived the filter)\n")
        fh.write(f"- Expression filter (TPM >= {args.expr_tpm:g}): "
                 f"{n_tpm_pass}/{len(strong_rows) or 0} MHC-I strong binders "
                 f"pass\n")
        if corr:
            n_corr = sum(1 for r in cands if r["scrna_pct_expressing"])
            fh.write(f"- scRNA corroboration: {n_corr} candidate genes "
                     f"annotated with %positive from the pair's own "
                     f"filter_feature.h5ad — **over ALL filtered cells "
                     f"(no malignant-cell annotation in the h5ad): a low "
                     f"pct can mean low tumor fraction, not absent "
                     f"expression**; per-cluster breakdown is for eyeballing "
                     f"concentration, no cluster is labeled malignant\n")
        fh.write(f"- Predictors: MHC-I {args.predictors}; MHC-II "
                 f"{args.class2_predictors} (free/open). Note: {class2_note}.\n")
        fh.write(f"- Caveat: {mode_caveat}\n\n")
        if corr:
            fh.write("| Class | Gene | HLA | Epitope | IC50(nM) | TPM | VAF | "
                     "Type | scRNA %pos | scRNA per-cluster | scRNA note |\n")
            fh.write("|---|---|---|---|---|---|---|---|---|---|---|\n")
            for r in cands[:args.top_n]:
                fh.write(f"| {r.get('mhc_class','')} | "
                         f"{r.get('gene','')} | {r.get('hla_allele','')} | "
                         f"{r.get('epitope','')} | {r.get('mt_score_nm','')} | "
                         f"{r.get('gene_tpm','')} | {r.get('tumor_vaf','')} | "
                         f"{r.get('variant_type','')} | "
                         f"{r.get('scrna_pct_expressing','')} | "
                         f"{r.get('scrna_per_cluster_pct','')} | "
                         f"{r.get('scrna_note','')} |\n")
        else:
            fh.write("| Class | Gene | HLA | Epitope | IC50(nM) | TPM | VAF | "
                     "Type |\n")
            fh.write("|---|---|---|---|---|---|---|---|\n")
            for r in cands[:args.top_n]:
                fh.write(f"| {r.get('mhc_class','')} | "
                         f"{r.get('gene','')} | {r.get('hla_allele','')} | "
                         f"{r.get('epitope','')} | {r.get('mt_score_nm','')} | "
                         f"{r.get('gene_tpm','')} | {r.get('tumor_vaf','')} | "
                         f"{r.get('variant_type','')} |\n")
    sys.stderr.write(f"[neoantigen_report] {args.patient}: MHC-I {len(cands1)} "
                     f"({n_strong} strong), MHC-II {len(cands2)} "
                     f"({n2_strong} strong) -> {args.out_summary}\n")


if __name__ == "__main__":
    main()
