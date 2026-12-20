#!/usr/bin/env python3
"""Neoantigen report for venus (venus#31): pVACseq output -> burden + QC.

COMPUTE-ALL / ANNOTATE-ONLY redesign (2026-12-02). The governing principle:
every sample's full set of possible neoantigens is computed once, and every
downstream step (binding, affinity, expression, germline, agretopicity,
immunogenicity, ...) only ADDS a flag/metric column -- it never destructively
drops rows. So this script consumes pVACseq's `all_epitopes.tsv` (every
computed epitope, fully upstream of pVACseq's own filter chain), NOT the
`filtered.tsv` survivors. Each candidate carries boolean annotation columns
plus a composite `pass_all`; nothing is removed.

Consumes the pVACseq all-epitopes report(s) plus the SpecHLA allele table and
the pair's RNA featureCounts, and emits:
  - candidates TSV: best-scoring row per (class, gene, epitope, HLA allele),
    with gene TPM annotated (TESLA expression filter: TPM >= 1) and the full
    non-destructive flag set (flag_binder/flag_strong/flag_percentile/
    flag_expr/flag_frameshift/flag_not_germline/flag_agretopicity/
    flag_immunogenic/pass_all). MHC-I (MHCflurry) and, when
    --pvac-tsv-class2 is supplied, MHC-II (MHCnuggetsII/MixMHC2pred)
    candidates share the file, discriminated by the leading mhc_class
    column (I/II).
  - summary TSV (long metric/value/detail -- cohort-concatenable)
  - markdown section: burden, QC, top candidates, honest caveats

Honesty rules:
  - MHC-I is MHCflurry; MHC-II is MHCnuggetsII + MixMHC2pred (both free --
    no DTU academic license). A missing class-II table is legitimate only
    when no class-II allele was typed; when class-II alleles were typed a
    missing/empty/malformed table is a hard failure (never a silent
    not_produced false negative).
  - the germline flag (flag_not_germline) is a FLAG, never a drop. pVACseq's
    all_epitopes stores only the derived `Normal VAF` (pVACtools reads the
    VCF FORMAT AF first -- a Dirichlet posterior mean that is nonzero even
    for a true hom-ref normal), not a raw normal AD/alt count, so the flag
    uses the conservative read-independent fallback `Normal VAF < 0.10`
    (measured max true normal VAF in this cohort: 0.091) and is `NA` when no
    normal column exists (tumor-only). This never removes a row.
  - tumor-only mode keeps a qualitative germline-residue caveat on every
    burden number (tumor-only calling has no matched normal; germline
    polymorphisms can masquerade as somatic candidates)
  - no candidates / unparseable input -> fixed-schema rows, never an empty TSV
Column matching is alias-based against pVACtools 7.x real column names (Best
MT IC50 Score / Gene Name / ...); unknown headers fail loud with the header
dump. The optional class-II table is interpreted from typed-HLA state: a
header-valid empty table or absent table with zero typed class-II alleles is
an explicit not_produced; absence/emptiness/malformed header with typed
class-II alleles fails loud.
Streaming: the class-I all-epitopes table can hold ~1.9M rows (Pt09), so it
is streamed row-by-row, never loaded whole.
Stdlib only.
"""
import argparse
import csv
import gzip
import os
import sys

# Annotation flag columns appended after the base CAND_COLS (additive; base
# consumers of candidates.tsv are none, but order is kept stable).
FLAG_COLS = ["flag_binder", "flag_strong", "flag_percentile", "flag_expr",
             "flag_frameshift", "flag_not_germline", "flag_agretopicity",
             "flag_immunogenic", "pass_all"]
CAND_COLS = ["mhc_class", "gene", "variant_type", "hla_allele", "epitope",
             "aa_change", "protein_position", "mt_score_nm", "mt_percentile",
             "tumor_vaf", "gene_tpm", "expr_pass", "transcript"]

# Appended to candidates output ONLY when --scrna-corr carries rows, so the
# base schema stays stable for existing consumers.
SCRNA_CAND_COLS = ["scrna_pct_expressing", "scrna_per_cluster_pct", "scrna_note"]
SUMMARY_COLS = ["class", "metric", "value", "detail"]

# P0-1 immunogenicity layer: per-method raw scores + the winning method label,
# appended AFTER the base CAND_COLS+FLAG_COLS so existing consumers keep their
# exact column order and names. All additive; NA when a method was not run.
#
# PARALLEL (non-destructive) immunogenicity views, chosen after the small-sample
# run exposed that pVACtools emits NO percentile for BigMHC
# (output_parser.py passes percentile_keys=None for BigMHC_EL/BigMHC_IM), so
# `Best/Median MT Immunogenicity Percentile` -- and therefore the legacy
# `flag_immunogenic` -- is PRIME-only. Rather than mutate that established
# semantic, we keep `flag_immunogenic` exactly as-is and ADD:
#   - immuno_pct      : the raw PRIME (Best MT) immunogenicity percentile (%),
#                       emitted for the first time so downstream can re-weight
#                       (it was used internally but never written to the TSV)
#   - flag_immuno_bigmhc    : BigMHC_IM raw score >= --bigmhc-im-cutoff
#   - flag_immuno_consensus : PRIME percentile OR BigMHC_IM (either hit)
# Downstream may pick any view; nothing is dropped and no existing column
# changes name or meaning.
IMMUNO_CAND_COLS = ["immuno_method", "immuno_pct", "flag_immuno_bigmhc",
                    "flag_immuno_consensus", "prime_im_score",
                    "bigmhc_im_score", "bigmhc_el_score", "mixmhcpred_score"]

# The composite pass_all ANDs only the CORE screening flags (strong binder +
# percentile + expression + germline). The remaining flags (flag_strong,
# flag_frameshift, flag_agretopicity, flag_immunogenic) are informational and
# never restrict pass_all -- so a bona fide binder is never zeroed by a
# missing orthogonal annotation.
PASS_ALL_FLAGS = ["flag_binder", "flag_percentile", "flag_expr",
                  "flag_not_germline"]

# Read-independent conservative germline fallback (see module docstring).
NORMAL_VAF_CUTOFF = 0.10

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
    # Class-I all_epitopes_extras (absent in filtered.tsv -> NA-safe).
    "wt_ic50": ["Corresponding WT IC50 Score", "Median WT IC50 Score"],
    "fold_change": ["Corresponding Fold Change", "Median Fold Change"],
    "immuno_pct": ["Best MT Immunogenicity Percentile",
                   "Median MT Immunogenicity Percentile"],
    "presentation_pct": ["Best MT Presentation Percentile",
                         "Median MT Presentation Percentile"],
    # Raw per-method scores (P0-1 immunogenicity layer). Additive; NA-safe
    # when a method was not run or pVACtools emitted NA for this row.
    "immuno_method": ["Best MT Immunogenicity Percentile Method",
                      "Median MT Immunogenicity Percentile Method"],
    "prime_im_score": ["PRIME MT Immunogenicity Score"],
    "bigmhc_im_score": ["BigMHC_IM MT Immunogenicity Score"],
    "bigmhc_el_score": ["BigMHC_EL MT Presentation Score"],
    "mixmhcpred_score": ["MixMHCpred MT Binding Score"],
    "normal_vaf": ["Normal VAF"],
    "normal_depth": ["Normal Depth"],
}

# Both class-I and class-II tables must carry the core columns; absence of a
# class-II table is handled from typed-allele state in main(), never by
# silently accepting an empty/malformed file here.
REQUIRED_COLS = ("gene", "epitope", "hla_allele", "mt_score_nm")


def open_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    return opener(path, "rt")


def _colmap_of(header):
    lower = {h.strip().lower(): h for h in header}
    colmap = {}
    for canon, aliases in ALIASES.items():
        for a in aliases:
            if a.lower() in lower:
                colmap[canon] = lower[a.lower()]
                break
    return colmap


def iter_table(path):
    """Stream row dicts from a pVACseq epitope TSV (never loads the whole
    file -- the class-I all-epitopes table can hold ~1.9M rows).  Fail loud
    on an empty file or a malformed header; a legitimate no-class-II result
    is an empty body under a valid header (or no table at all when no
    class-II allele was typed, handled by main())."""
    with open_tsv(path) as fh:
        header_line = fh.readline()
        if not header_line:
            raise SystemExit(f"[neoantigen_report] {path} is empty")
        header = header_line.rstrip("\n").split("\t")
        colmap = _colmap_of(header)
        missing = [c for c in REQUIRED_COLS if c not in colmap]
        if missing:
            raise SystemExit(
                f"[neoantigen_report] {path}: missing columns {missing}; "
                f"header was: {header}")
        idx = {canon: header.index(h) for canon, h in colmap.items()}
        ncols = len(header)
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < ncols:
                parts += [""] * (ncols - len(parts))
            yield {c: parts[i] for c, i in idx.items()}


def read_table(path):
    return list(iter_table(path))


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
            # real "Geneid" header row -- anchor on the Geneid line itself.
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

    Contract: a missing file raises FileNotFoundError (the rule DAG guarantees
    the file exists whenever --scrna-corr is passed); an empty file or a
    malformed HEADER fails loud via sys.exit, matching this script's other
    input contracts. Only individual rows with fewer than 7 fields or an
    empty gene are skipped; every other row is kept.
    """
    with open_tsv(path) as fh:
        lines = fh.read().splitlines()
    if not lines:
        sys.exit(f"[neoantigen_report] {path} is empty")
    header = lines[0].split("\t")
    expected = ["gene", "n_cells_total", "n_expressing", "pct_expressing",
                "mean_expr_positive", "per_cluster_pct", "note"]
    if header != expected:
        sys.exit(f"[neoantigen_report] {path}: unexpected header {header} -- "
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


def _isnum(x):
    try:
        float(x)
        return True
    except (TypeError, ValueError):
        return False


class BestPerKey:
    """Streaming best (lowest IC50) row per (gene, epitope, HLA). Distinct
    variant isoforms yielding the same key collapse into the best-scoring row
    -- the burden metric counts unique neoepitopes, not unique variants
    (audit m4). Holds one row per unique key, so a 1.9M-row stream stays
    bounded by the unique-epitope count."""

    def __init__(self):
        self.best = {}

    def add(self, r):
        key = (r.get("gene", ""), r.get("epitope", ""),
               r.get("hla_allele", ""))
        cur = self.best.get(key)
        if cur is None or fnum(r.get("mt_score_nm")) < fnum(cur.get("mt_score_nm")):
            self.best[key] = r

    def finalize(self, mhc_class):
        for r in self.best.values():
            r["mhc_class"] = mhc_class
        return list(self.best.values())


def _immuno_summary(cands1):
    """Cohort-concatenable rows for the immunogenicity layer (P0-1).

    Counts how many MHC-I unique candidates carry a raw score from each of
    the newly wired predictors, and how many carry any immunogenicity
    percentile. Purely additive; a predictor that was not run reports 0 with
    an explicit detail, never silence."""
    def nonna(col):
        return sum(1 for r in cands1 if _isnum(r.get(col)))

    methods = {}
    for r in cands1:
        m = (r.get("immuno_method") or "").strip()
        if m:
            methods[m] = methods.get(m, 0) + 1
    winning = (", ".join(f"{k}:{v}" for k, v in sorted(methods.items()))
               or "none")
    return [
        {"class": "neoantigen", "metric": "immuno_predictor_count",
         "value": sum(1 for r in cands1 if _isnum(r.get("immuno_pct"))),
         "detail": "MHC-I unique epitopes with a Best/Median MT Immunogenicity "
                   "Percentile. NOTE: pVACtools emits this percentile for PRIME "
                   "only (BigMHC is reported as a raw score, no percentile), so "
                   "the winning method is PRIME whenever present; the BigMHC_IM "
                   "view is flag_immuno_bigmhc. winning-method tally: "
                   f"{winning}"},
        {"class": "neoantigen", "metric": "prime_im_score_count",
         "value": nonna("prime_im_score"),
         "detail": "MHC-I unique epitopes with a PRIME MT Immunogenicity Score"},
        {"class": "neoantigen", "metric": "bigmhc_im_score_count",
         "value": nonna("bigmhc_im_score"),
         "detail": "MHC-I unique epitopes with a BigMHC_IM MT Immunogenicity "
                   "Score"},
        {"class": "neoantigen", "metric": "bigmhc_el_score_count",
         "value": nonna("bigmhc_el_score"),
         "detail": "MHC-I unique epitopes with a BigMHC_EL MT Presentation "
                   "Score"},
        {"class": "neoantigen", "metric": "mixmhcpred_score_count",
         "value": nonna("mixmhcpred_score"),
         "detail": "MHC-I unique epitopes with a MixMHCpred MT Binding Score"},
        {"class": "neoantigen", "metric": "flag_immuno_bigmhc_count",
         "value": sum(1 for r in cands1 if r.get("flag_immuno_bigmhc") == "1"),
         "detail": "MHC-I unique epitopes with BigMHC_IM raw score >= the "
                   "BigMHC_IM cutoff (the percentile-free BigMHC_IM view)"},
        {"class": "neoantigen", "metric": "flag_immuno_consensus_count",
         "value": sum(1 for r in cands1
                      if r.get("flag_immuno_consensus") == "1"),
         "detail": "MHC-I unique epitopes flagged immunogenic by PRIME "
                   "percentile OR BigMHC_IM raw score (either-hit consensus)"},
    ]


def annotate_flags(r, args):
    """Add the non-destructive annotation flags (1/0, or NA when the source
    column is absent/unparseable). Never drops a row."""
    ic50 = fnum(r.get("mt_score_nm"))
    r["flag_binder"] = "1" if ic50 <= args.strong_nm else "0"
    r["flag_strong"] = "1" if ic50 <= args.strong_cut_nm else "0"
    pct = r.get("mt_percentile")
    r["flag_percentile"] = ("NA" if not _isnum(pct)
                            else ("1" if float(pct) <= args.percentile_cutoff
                                  else "0"))
    r["flag_expr"] = "1" if r.get("expr_pass") == "yes" else "0"
    r["flag_frameshift"] = ("1" if is_frameshift(r.get("variant_type", ""))
                            else "0")
    nv = r.get("normal_vaf")
    r["flag_not_germline"] = ("NA" if not _isnum(nv)
                              else ("1" if float(nv) < NORMAL_VAF_CUTOFF
                                    else "0"))
    wt = r.get("wt_ic50")
    r["flag_agretopicity"] = ("NA" if not _isnum(wt)
                              else ("1" if ic50 < float(wt) else "0"))
    ip = r.get("immuno_pct")
    r["flag_immunogenic"] = ("NA" if not _isnum(ip)
                             else ("1" if float(ip) <= args.immuno_cutoff
                                   else "0"))
    # Parallel, non-destructive immunogenicity views (see IMMUNO_CAND_COLS).
    # BigMHC_IM is a probability-like score (higher = more immunogenic), so its
    # cutoff is a LOWER bound -- the opposite direction to the PRIME percentile.
    bi = r.get("bigmhc_im_score")
    r["flag_immuno_bigmhc"] = ("NA" if not _isnum(bi)
                               else ("1" if float(bi) >= args.bigmhc_im_cutoff
                                     else "0"))
    if r["flag_immunogenic"] == "NA" and r["flag_immuno_bigmhc"] == "NA":
        r["flag_immuno_consensus"] = "NA"
    else:
        r["flag_immuno_consensus"] = (
            "1" if "1" in (r["flag_immunogenic"],
                           r["flag_immuno_bigmhc"]) else "0")
    core = [r[f] for f in PASS_ALL_FLAGS if r.get(f) != "NA"]
    r["pass_all"] = "1" if (core and all(v == "1" for v in core)) else "0"


def is_frameshift(vt):
    v = (vt or "").strip().lower()
    return v == "fs" or "frameshift" in v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pvac-tsv", required=True,
                    help="pVACseq MHC_Class_I all_epitopes.tsv (compute-all)")
    ap.add_argument("--pvac-tsv-class2", default="",
                    help="pVACseq MHC_Class_II all_epitopes.tsv (optional) -- "
                         "adds MHC-II candidates + burden rows")
    ap.add_argument("--all-epitopes", action="store_true",
                    help="the primary input is an all_epitopes table (the "
                         "compute-all path); labels the summary detail")
    ap.add_argument("--hla-tsv", required=True)
    ap.add_argument("--usable-alleles", default="",
                    help="pvac_alleles.txt -- the predictor-usable allele list")
    ap.add_argument("--counts", default="")
    ap.add_argument("--gene-map", default="")
    ap.add_argument("--scrna-corr", default="",
                    help="scrna_corroboration.py TSV (optional) -- adds "
                         "scrna_* columns + a summary row")
    ap.add_argument("--patient", required=True)
    ap.add_argument("--mode", default="tumor_only",
                    choices=["tumor_only", "paired"])
    ap.add_argument("--strong-nm", type=float, default=500.0)
    ap.add_argument("--high-aff-nm", type=float, default=100.0)
    ap.add_argument("--strong-cut-nm", type=float, default=50.0,
                    help="flag_strong cutoff (conservative high-affinity)")
    ap.add_argument("--percentile-cutoff", type=float, default=2.0,
                    help="flag_percentile cutoff (%% rank)")
    ap.add_argument("--immuno-cutoff", type=float, default=2.0,
                    help="flag_immunogenic cutoff (immunogenicity %% rank)")
    ap.add_argument("--bigmhc-im-cutoff", type=float, default=0.5,
                    help="flag_immuno_bigmhc cutoff on the BigMHC_IM raw score "
                         "(a probability-like score: >= this value is "
                         "immunogenic; default 0.5 = the model's own decision "
                         "boundary)")
    ap.add_argument("--expr-tpm", type=float, default=1.0)
    ap.add_argument("--predictors", default="MHCflurry")
    ap.add_argument("--class2-predictors", default="MHCnuggetsII MixMHC2pred")
    ap.add_argument("--top-n", type=int, default=20)
    ap.add_argument("--out-candidates", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-md", required=True)
    args = ap.parse_args()

    # Typed HLA state is needed BEFORE interpreting class-II outputs: a
    # missing MHC_Class_II table is legitimate only when no class-II allele
    # was typed; when class-II alleles were typed a missing/empty table is a
    # predictor/output failure and must not be reported as an empty result.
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

    # Stream the class-I all-epitopes table into a bounded best-per-key map.
    n_rows = 0
    bpk = BestPerKey()
    for r in iter_table(args.pvac_tsv):
        n_rows += 1
        bpk.add(r)
    cands1 = bpk.finalize("I")

    class2_rows = []
    class2_path = args.pvac_tsv_class2
    class2_exists = bool(class2_path and os.path.exists(class2_path))
    if class2_chains:
        # A class-II allele was typed: pVACseq must have produced its
        # MHC_Class_II table.  iter_table fails loudly on missing/empty or
        # malformed headers instead of silently reporting not_produced.
        if not class2_exists:
            raise SystemExit(
                f"[neoantigen_report] class-II allele(s) typed "
                f"({';'.join(sorted(class2_chains))}) but class-II table is "
                f"missing: {class2_path!r}")
        class2_rows = list(iter_table(class2_path))
    elif class2_exists and os.path.getsize(class2_path) > 0:
        # No class-II allele typed but a real table exists (e.g. a manually
        # supplied run): consume it strictly rather than ignoring it.
        class2_rows = list(iter_table(class2_path))
    elif class2_path:
        sys.stderr.write(
            f"[neoantigen_report] no class-II allele typed; {class2_path} "
            f"empty/absent -- legitimate not_produced\n")
    class2_produced = bool(class2_rows)
    cands2 = BestPerKey()
    for r in class2_rows:
        cands2.add(r)
    cands2 = cands2.finalize("II")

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
    # annotation, so the percentage is over ALL filtered cells -- a coarse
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
        annotate_flags(r, args)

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
    n_pass_all = sum(1 for r in cands1 if r.get("pass_all") == "1")

    def fcount(flag):
        return sum(1 for r in cands1 if r.get(flag) == "1")

    n2_reported = len(class2_rows)
    n2_strong = sum(1 for r in cands2 if r["_s"] <= args.strong_nm)
    n2_highaff = sum(1 for r in cands2 if r["_s"] <= args.high_aff_nm)
    n2_fs = sum(1 for r in cands2 if r["_s"] <= args.strong_nm
                and is_frameshift(r.get("variant_type", "")))
    n2_pass_all = sum(1 for r in cands2 if r.get("pass_all") == "1")

    mode_caveat = (
        "tumor-only: putative somatic -- without a matched normal, germline "
        "polymorphisms can masquerade as somatic candidates; burden numbers "
        "are screening signals, not clinical quantitation"
        if args.mode == "tumor_only" else
        "paired (matched normal filtered); still research-grade, orthogonal "
        "confirmation required")
    if class2_produced:
        class2_note = (
            f"MHC-II via {args.class2_predictors} (both free/open -- no DTU "
            f"academic license needed); applied to the {len(class2_chains)} "
            f"typed class-II chain(s), paired into heterodimers by pVACtools")
    elif class2_chains:
        class2_note = (
            f"MHC-II via {args.class2_predictors}: {len(class2_chains)} "
            f"class-II chain(s) typed, but the MHC_Class_II table has no "
            f"binding rows for this sample -- explicit not_produced")
    else:
        class2_note = (
            f"MHC-II ({args.class2_predictors}) table not produced because "
            f"no class-II allele was typed for this sample -- explicit "
            f"not_produced, not an omission")

    all_epi_src = ("pVACseq all_epitopes (every computed epitope; no row "
                   "dropped)" if args.all_epitopes else
                   "the input pVACseq epitope table")
    flag_caveat = (
        f"non-destructive annotation flags (1/0, or NA when the source column "
        f"is absent); pass_all = AND over the core flags "
        f"{'/'.join(PASS_ALL_FLAGS)} -- never a row drop; flag_not_germline "
        f"uses the conservative read-independent fallback Normal VAF < "
        f"{NORMAL_VAF_CUTOFF:g} (pVACtools' Normal VAF reads VCF FORMAT AF "
        f"first, a posterior mean that is nonzero even for a hom-ref normal)")

    summary = [
        {"class": "neoantigen", "metric": "hla_alleles_typed",
         "value": len(typed), "detail": ";".join(sorted(typed))},
        {"class": "neoantigen", "metric": "hla_alleles_predictor_usable",
         "value": len(usable), "detail": ";".join(sorted(usable))},
        {"class": "neoantigen", "metric": "predictors", "value": args.predictors,
         "detail": class2_note},
        {"class": "neoantigen", "metric": "all_epitopes_rows", "value": n_rows,
         "detail": f"MHC-I rows in {all_epi_src}"},
        {"class": "neoantigen", "metric": "candidates_reported", "value": n_rows,
         "detail": f"MHC-I rows in {all_epi_src}"},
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
                   f"with tumor abundance>33 TPM and stability>1.4h -- "
                   f"Wells 2020)"},
        {"class": "neoantigen", "metric": "frameshift_neoantigens",
         "value": n_fs, "detail": "frameshift-derived among MHC-I strong "
                                  "binders"},
        {"class": "neoantigen", "metric": "expr_tpm_pass",
         "value": n_tpm_pass,
         "detail": f"MHC-I strong binders with gene TPM >= {args.expr_tpm:g} "
                   f"(common-practice expression filter; {len(tpm)} gene "
                   f"symbols mapped)"},
        {"class": "neoantigen", "metric": "pass_all_count",
         "value": n_pass_all,
         "detail": f"MHC-I unique epitopes passing every core flag "
                   f"({flag_caveat})"},
        {"class": "neoantigen", "metric": "flag_binder_count",
         "value": fcount("flag_binder"),
         "detail": f"MHC-I unique epitopes MT IC50 <= {args.strong_nm:g} nM"},
        {"class": "neoantigen", "metric": "flag_strong_count",
         "value": fcount("flag_strong"),
         "detail": f"MHC-I unique epitopes MT IC50 <= {args.strong_cut_nm:g} nM"},
        {"class": "neoantigen", "metric": "flag_percentile_count",
         "value": fcount("flag_percentile"),
         "detail": f"MHC-I unique epitopes MT percentile <= "
                   f"{args.percentile_cutoff:g}"},
        {"class": "neoantigen", "metric": "flag_expr_count",
         "value": fcount("flag_expr"),
         "detail": f"MHC-I unique epitopes with gene TPM >= {args.expr_tpm:g}"},
        {"class": "neoantigen", "metric": "flag_frameshift_count",
         "value": fcount("flag_frameshift"),
         "detail": "frameshift-derived MHC-I unique epitopes"},
        {"class": "neoantigen", "metric": "flag_not_germline_count",
         "value": fcount("flag_not_germline"),
         "detail": f"MHC-I unique epitopes with Normal VAF < "
                   f"{NORMAL_VAF_CUTOFF:g} (NA and excluded for tumor-only)"},
        {"class": "neoantigen", "metric": "flag_agretopicity_count",
         "value": fcount("flag_agretopicity"),
         "detail": "MHC-I unique epitopes with MT IC50 < corresponding WT "
                   "IC50 (NA when no WT score)"},
        {"class": "neoantigen", "metric": "flag_immunogenic_count",
         "value": fcount("flag_immunogenic"),
         "detail": f"MHC-I unique epitopes with immunogenicity percentile <= "
                   f"{args.immuno_cutoff:g} (NA when no immunogenicity score)"},
        {"class": "neoantigen", "metric": "class2_hla_chains_typed",
         "value": len(class2_chains), "detail": ";".join(sorted(class2_chains))},
        {"class": "neoantigen", "metric": "class2_candidates_reported",
         "value": n2_reported,
         "detail": "MHC-II rows in the input class-II epitope table"},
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
        {"class": "neoantigen", "metric": "class2_pass_all_count",
         "value": n2_pass_all,
         "detail": "MHC-II unique epitopes passing every core flag"},
    ]
    summary += _immuno_summary(cands1)
    summary += [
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
                      f"ALL filtered cells -- NO malignant-cell annotation "
                      f"exists in the h5ad, so a low pct can mean low tumor "
                      f"fraction, not absent expression; {n_not_found} gene"
                      f"s absent from the matrix (explicit note, not silent "
                      f"zero)"})
    out_cand_cols = (CAND_COLS + FLAG_COLS + IMMUNO_CAND_COLS
                     + (SCRNA_CAND_COLS if corr else []))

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
        fh.write(f"## Neoantigen candidates -- {args.patient}\n\n")
        fh.write(f"- HLA alleles typed: **{len(typed)}** "
                 f"({', '.join(sorted(typed)) or 'none'}); predictor-usable: "
                 f"{len(usable)}\n")
        fh.write(f"- Compute-all: **{n_rows}** MHC-I epitope rows annotated "
                 f"(no row dropped); **{len(cands1)}** unique neoepitopes; "
                 f"**{n_pass_all}** pass the core flags\n")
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
                     f"({class2_note})\n")
        fh.write(f"- Expression filter (TPM >= {args.expr_tpm:g}): "
                 f"{n_tpm_pass}/{len(strong_rows) or 0} MHC-I strong binders "
                 f"pass\n")
        if corr:
            n_corr = sum(1 for r in cands if r["scrna_pct_expressing"])
            fh.write(f"- scRNA corroboration: {n_corr} candidate genes "
                     f"annotated with %positive from the pair's own "
                     f"filter_feature.h5ad -- **over ALL filtered cells "
                     f"(no malignant-cell annotation in the h5ad): a low "
                     f"pct can mean low tumor fraction, not absent "
                     f"expression**; per-cluster breakdown is for eyeballing "
                     f"concentration, no cluster is labeled malignant\n")
        fh.write(f"- Annotation flags: {flag_caveat}\n")
        fh.write(f"- Immunogenicity: `flag_immunogenic` uses the PRIME (Best MT) "
                 f"immunogenicity percentile <= {args.immuno_cutoff:g} -- "
                 f"pVACtools emits that percentile for PRIME only, so this flag "
                 f"is the PRIME view. Two parallel, non-destructive views are "
                 f"also written: `flag_immuno_bigmhc` (BigMHC_IM raw score >= "
                 f"{args.bigmhc_im_cutoff:g}) and `flag_immuno_consensus` "
                 f"(either-hit); raw per-predictor scores are in the "
                 f"`*_im_score`/`*_el_score`/`mixmhcpred_score` columns.\n")
        fh.write(f"- Predictors: MHC-I {args.predictors}; MHC-II "
                 f"{args.class2_predictors} (free/open). Note: {class2_note}.\n")
        fh.write(f"- Caveat: {mode_caveat}\n\n")
        if corr:
            fh.write("| Class | Gene | HLA | Epitope | IC50(nM) | TPM | VAF | "
                     "Type | pass_all | scRNA %pos | scRNA per-cluster | "
                     "scRNA note |\n")
            fh.write("|---|---|---|---|---|---|---|---|---|---|---|---|\n")
            for r in cands[:args.top_n]:
                fh.write(f"| {r.get('mhc_class','')} | "
                         f"{r.get('gene','')} | {r.get('hla_allele','')} | "
                         f"{r.get('epitope','')} | {r.get('mt_score_nm','')} | "
                         f"{r.get('gene_tpm','')} | {r.get('tumor_vaf','')} | "
                         f"{r.get('variant_type','')} | "
                         f"{r.get('pass_all','')} | "
                         f"{r.get('scrna_pct_expressing','')} | "
                         f"{r.get('scrna_per_cluster_pct','')} | "
                         f"{r.get('scrna_note','')} |\n")
        else:
            fh.write("| Class | Gene | HLA | Epitope | IC50(nM) | TPM | VAF | "
                     "Type | pass_all |\n")
            fh.write("|---|---|---|---|---|---|---|---|---|\n")
            for r in cands[:args.top_n]:
                fh.write(f"| {r.get('mhc_class','')} | "
                         f"{r.get('gene','')} | {r.get('hla_allele','')} | "
                         f"{r.get('epitope','')} | {r.get('mt_score_nm','')} | "
                         f"{r.get('gene_tpm','')} | {r.get('tumor_vaf','')} | "
                         f"{r.get('variant_type','')} | "
                         f"{r.get('pass_all','')} |\n")
    sys.stderr.write(f"[neoantigen_report] {args.patient}: {n_rows} rows, "
                     f"MHC-I {len(cands1)} unique ({n_strong} strong, "
                     f"{n_pass_all} pass_all), MHC-II {len(cands2)} "
                     f"({n2_strong} strong) -> {args.out_summary}\n")


if __name__ == "__main__":
    main()
