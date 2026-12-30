#!/usr/bin/env python3
"""Render the cohort clinical report (Markdown + HTML) from venus outputs.

Assembles: cohort overview, per-patient variant burden (dual TMB convention),
rule-based interpretation flags, bulk RNA QC, single-cell QC, optional
cohort-specific notes, and the methods section produced by
methods_from_rule_runs.py (describing what actually executed).
"""
from __future__ import annotations

import argparse
import csv
import html
import re
import sys
from pathlib import Path


def read_tsv(path: str | None) -> list[dict[str, str]]:
    if not path or not Path(path).exists():
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _median(values: list[float]) -> float:
    v = sorted(values)
    n = len(v)
    if not v:
        return 0.0
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def _md_cell(value) -> str:
    """Escape a value for a Markdown table cell: literal pipes become
    backslash-pipe so a data field (ClinVar significance, therapy line,
    method command) can never split a row into extra cells. Newlines are
    flattened because a table row is one line."""
    return str(value).replace("|", "\\|").replace("\r", " ").replace("\n", " ")


def _split_md_row(line: str) -> list[str]:
    """Split one Markdown table row on unescaped pipes only."""
    inner = line.strip()
    if inner.startswith("|"):
        inner = inner[1:]
    if inner.endswith("|") and not inner.endswith("\\|"):
        inner = inner[:-1]
    cells, cur, i = [], [], 0
    while i < len(inner):
        if inner[i] == "\\" and i + 1 < len(inner) and inner[i + 1] == "|":
            cur.append("|")
            i += 2
        elif inner[i] == "|":
            cells.append("".join(cur).strip())
            cur = []
            i += 1
        else:
            cur.append(inner[i])
            i += 1
    cells.append("".join(cur).strip())
    return cells


def tmb_markdown(path: str | None, max_rows: int = 20, title: str = "") -> str:
    """Compact TMB table: patient + key counts + TMB, from the patient-level
    cohort summary (tmb_ columns) or a raw tmb_from_maf table."""
    rows = read_tsv(path)
    if not rows:
        return f"_{title}: no data._\n"
    cols = list(rows[0].keys())
    if "tmb_sample_id" in cols:  # patient-level summary
        show = [
            ("sample", "patient"),
            ("tmb_sample_id", "tumor"),
            ("tmb_total_pass_variants", "pass variants"),
            ("tmb_coding_non_silent", "coding non-silent"),
            ("tmb_snps", "SNPs"),
            ("tmb_indels", "indels"),
            ("tmb_coding_mb", "coding Mb"),
            ("tmb_target_mb", "target Mb"),
            ("tmb_tmb_mut_per_mb", "TMB coding (mut/Mb)"),
            ("tmb_all_somatic_mut_per_mb", "TMB all somatic (mut/Mb)"),
        ]
        show = [(c, l) for c, l in show if c in cols]
    else:
        show = [(c, c) for c in cols]
    out = []
    if title:
        out.append(f"**{title}**\n")
    out.append("| " + " | ".join(l for _, l in show) + " |")
    out.append("|" + "---|" * len(show))
    for row in rows[:max_rows]:
        out.append("| " + " | ".join(_md_cell(row.get(c, "")) for c, _ in show) + " |")
    if len(rows) > max_rows:
        out.append(f"\n_… {len(rows) - max_rows} more rows in {path}_")
    return "\n".join(out) + "\n"


def interpretation_markdown(path: str | None) -> str:
    """Rule-based cohort interpretation, computed from the data (no
    cohort-specific logic): TMB outliers under both conventions, indel
    burden (MSI hint), clinical cutoffs. Cohort-specific narrative belongs
    in the --notes fragment."""
    rows = read_tsv(path)
    if not rows:
        return "_Interpretation: no data._\n"
    cols = list(rows[0].keys())
    c_coding = "tmb_tmb_mut_per_mb" if "tmb_tmb_mut_per_mb" in cols else "tmb_mut_per_mb"
    c_all = "tmb_all_somatic_mut_per_mb" if "tmb_all_somatic_mut_per_mb" in cols else "all_somatic_mut_per_mb"
    c_indels = "tmb_indels" if "tmb_indels" in cols else "indels"
    c_total = "tmb_total_pass_variants" if "tmb_total_pass_variants" in cols else "total_pass_variants"

    def f(row: dict, col: str) -> float:
        try:
            return float(row.get(col, "") or 0)
        except ValueError:
            return 0.0

    med_coding = _median([f(r, c_coding) for r in rows])
    med_all = _median([f(r, c_all) for r in rows])

    out = [
        "### Interpretation (rule-based, computed from this cohort)\n",
        "TMB is reported under two conventions: **coding non-silent** per Mb "
        "(clinical WES/panel convention; FDA label ≥13 mut/Mb since "
        "2026-10-16, with 10–<13 legacy AMP/ASCO/CAP context) and **all "
        "somatic** per Mb (WGS literature "
        "convention — every PASS somatic variant per callable Mb). Without a "
        "per-base callable mask the denominator over-estimates territory, so "
        "both values are conservative.\n",
    ]
    flagged = []
    for r in rows:
        s = r.get("sample", "?")
        tmb, tmb_all = f(r, c_coding), f(r, c_all)
        flags = []
        if med_coding > 0 and tmb >= 5 * med_coding:
            flags.append(f"coding TMB {tmb:.3f} mut/Mb = {tmb/med_coding:.0f}× cohort median")
        if med_all > 0 and tmb_all >= 5 * med_all:
            flags.append(f"all-somatic TMB {tmb_all:.3f} mut/Mb = {tmb_all/med_all:.0f}× cohort median")
        if tmb >= 13:
            flags.append("TMB-H by FDA label (>=13 mut/Mb coding, 2026-10-16)")
        elif tmb >= 10:
            flags.append("TMB 10-<13: legacy high-TMB context only (not FDA label)")
        tot, ind = f(r, c_total), f(r, c_indels)
        if tot > 0 and ind / tot >= 0.30:
            flags.append(f"indel fraction {ind/tot:.0%} — possible MSI/MMR deficiency")
        if flags:
            flagged.append((s, flags))
    if flagged:
        out.append("**Outlier samples:**\n")
        for s, flags in flagged:
            out.append(f"- **{s}**: " + "; ".join(flags))
        out.append("")
        out.append(
            "Outlier status under BOTH conventions with a high indel fraction "
            "is the statistical signature of a hypermutator (MSI/MMR-deficient) "
            "phenotype; confirm with an orthogonal MSI assay before clinical use."
        )
    else:
        out.append("No sample exceeds 5× the cohort median TMB or the ≥13 "
                   "mut/Mb FDA label (10–<13 legacy context) thresholds; "
                   "indel fractions are within the normal range.")
    return "\n".join(out) + "\n"


def tsv_markdown(path: str | None, max_rows: int = 20, title: str = "",
                 only: list[str] | None = None) -> str:
    rows = read_tsv(path)
    if not rows:
        return f"_{title}: no data._\n"
    cols = [c for c in (only or rows[0].keys()) if c in rows[0]]
    out = []
    if title:
        out.append(f"**{title}**\n")
    out.append("| " + " | ".join(cols) + " |")
    out.append("|" + "---|" * len(cols))
    for row in rows[:max_rows]:
        out.append("| " + " | ".join(_md_cell(row.get(c, "")) for c in cols) + " |")
    if len(rows) > max_rows:
        out.append(f"\n_… {len(rows) - max_rows} more rows in {path}_")
    return "\n".join(out) + "\n"


INLINE_CODE_RE = re.compile(r"`([^`]+)`")
INLINE_BOLD_RE = re.compile(r"\*\*([^*]+)\*\*")
# Underscore italics only for spans containing a space, so snake_case paths
# and identifiers (tmb_mut_per_mb, logs/sbs96_Pt09.log) are left untouched.
INLINE_EM_RE = re.compile(r"(?<![\w])_([^_]*\s[^_]*)_(?![\w])")


def _inline(escaped: str) -> str:
    """Inline `code` / **bold** / _italic_ on already-escaped text."""
    escaped = INLINE_CODE_RE.sub(r"<code>\1</code>", escaped)
    escaped = INLINE_BOLD_RE.sub(r"<b>\1</b>", escaped)
    return INLINE_EM_RE.sub(r"<em>\1</em>", escaped)


def md_to_html(md: str) -> str:
    """Minimal Markdown -> HTML for headings, tables, code, emphasis."""
    lines = md.splitlines()
    out: list[str] = []
    in_table = False
    for line in lines:
        esc = html.escape(line)
        if line.startswith("|"):
            # audit m8: cells reach _inline unescaped otherwise (raw TSV text
            # with < / & would corrupt the HTML report). Split on unescaped
            # pipes so escaped data pipes (\|) stay inside their cell.
            cells = [html.escape(c.strip()) for c in _split_md_row(line)]
            if all(set(c) <= {"-", ":", " "} for c in cells) and cells:
                continue  # separator row
            if not in_table:
                out.append("<table>")
                in_table = True
                out.append("<tr>" + "".join(f"<th>{_inline(c)}</th>" for c in cells) + "</tr>")
            else:
                out.append("<tr>" + "".join(f"<td>{_inline(c)}</td>" for c in cells) + "</tr>")
            continue
        if in_table:
            out.append("</table>")
            in_table = False
        if line.startswith("### "):
            out.append(f"<h3>{_inline(esc[4:])}</h3>")
        elif line.startswith("## "):
            out.append(f"<h2>{_inline(esc[3:])}</h2>")
        elif line.startswith("# "):
            out.append(f"<h1>{_inline(esc[2:])}</h1>")
        elif line.startswith("- "):
            out.append(f"<li>{_inline(esc[2:])}</li>")
        elif line.strip() == "":
            out.append("")
        else:
            out.append(f"<p>{_inline(esc)}</p>")
    if in_table:
        out.append("</table>")
    return "\n".join(out)


ASCAT_METHODS = (
    "Allele-specific copy number, tumour purity and ploidy were inferred with "
    "**ASCAT 3.2.0** using its high-throughput-sequencing chain, exactly as "
    "documented by VanLoo-lab: allele counts at the G1000 hg38 SNP loci "
    "(alleleCounter 4.3.0; min base quality 20, min mapping quality 35), "
    "logR GC-content and replication-timing correction with the official "
    "G1000 references, ASPCF segmentation (penalty 70) and the purity/ploidy "
    "grid fit with gamma = 1 (the HTS value; 0.55 is the SNP-array legacy). "
    "Autosomes 1:22 only — sex chromosomes are excluded from the fit. "
    "Per-module selection rationale: `docs/method-rationale.md` in the "
    "pipeline repository.\n"
)

ASCAT_NOT_RUN = (
    "_ASCAT: not run in this cohort — the ASCAT module is disabled "
    "(run_ascat=false) or no matched-normal purity/ploidy table was produced "
    "(ASCAT is paired-only; a tumor-only cohort has no matched normal)._\n"
)

# Tumour-type-specific recurrence expectations (e.g. CRC 20q-gain/18q-loss)
# belong in the cohort notes (notes/interpretation.md), not here — this
# narrative previously hardcoded colorectal guidance into every cohort's
# report.
ASCAT_INTERP = (
    "Interpretation guidance: low-purity fits (<30%) have reduced "
    "sensitivity for subclonal events, and a goodness-of-fit below ~80% "
    "(ASCAT reports GOF on a 0–100 percentage scale; typical fits are "
    "~90–99) flags a less reliable purity/ploidy solution; arm-level recurrence "
    "expectations are tumour-type-specific and should be read against the "
    "cohort notes. Segment tables (`ascat/<pair>/segments.tsv`) and "
    "per-sample plots accompany this report.\n"
)

MSI_HEADER = (
    "Microsatellite instability was called with **MSIsensor-pro 1.3.0** "
    "(`msi` paired mode) on paired WGS. The table reports both the "
    "pipeline's own summary and a **Benjamini-Hochberg recomputation** "
    "performed by this pipeline from the raw per-site output.\n"
)

MSI_NOT_RUN = (
    "_MSI: not run in this cohort — MSIsensor-pro requires a matched-normal "
    "baseline, which a tumor-only cohort does not provide "
    "(see README \"Tumor-only cohorts\")._\n"
)


def msi_notes(rows: list[dict[str, str]]) -> str:
    """MSI narrative derived from THIS cohort's table rows (the earlier
    hardcoded Pt09/ten-pair narrative leaked another cohort's findings into
    every report, including tumor-only cohorts with no MSI data at all)."""
    sat = sorted({r.get("sample", "") for r in rows
                  if str(r.get("uint16_saturated", "")).lower() == "true"})
    parts = [
        "**Known MSIsensor-pro counting bug, corrected here:** MSIsensor-pro v1.3.0 "
        "stores each site's rank in a uint16 while computing FDR, so above "
        "65,535 sites the rank wraps and the reported unstable-site count "
        "saturates (visible as exactly 65,535 = 2^16-1). The BH "
        "recomputation shown in this table is authoritative. "
        + (
            f"Reported counts hit the saturation ceiling for: "
            f"**{', '.join(sat)}** — their BH-corrected counts supersede "
            f"the reported values.\n" if sat else
            "No sample in this cohort reached the saturation ceiling.\n"
        )
    ]
    msih = sorted({r.get("sample", "") for r in rows
                   if r.get("msi_status_wgs") == "MSI-H"
                   or r.get("msi_status_wes") == "MSI-H"})
    parts.append(
        "**Cutoffs are convention-dependent:** the 3.5% threshold is the "
        "WGS-era MSIsensor convention (Niu et al. 2014, *Bioinformatics*); "
        "WES/panel practice commonly uses ≥15% (MSIsensor-pro and clinical "
        "assays). "
        + (
            f"Samples flagged MSI-H under either convention: "
            f"**{', '.join(msih)}** (see per-sample status columns).\n"
            if msih else
            "No sample exceeds either threshold in this cohort.\n"
        )
        + "Clinical use requires orthogonal confirmation (MMR "
          "immunohistochemistry or MLH1 promoter methylation).\n"
    )
    return "\n".join(parts)

# ecDNA reconstruction: AmpliconSuite-pipeline (CNVkit seed intervals ->
# AmpliconArchitect -> AmpliconClassifier), GRCh38, --AA_solver clarabel.
# The suite takes the tumor BAM only; its internal CNVkit step is tumor-only
# against a prebuilt normal reference from the AA data repo.
NEOANTIGEN_NOTE = (
    "Neoantigen burden per sample (pVACseq; MHC-I = MHCflurry, MHC-II = "
    "MHCnuggetsII + MixMHC2pred, both free/open - no DTU license). "
    "Strong binder: IC50 <= 500 nM; high-affinity: <= 100 nM. Expression "
    "filter: source-gene bulk-RNA TPM >= 1. class2_* columns are the MHC-II "
    "channel; a sample with no class-II allele typed (or no class-II binding "
    "surviving the filter) reports class2 rows as 0/blank - see "
    "predictors_note per sample for the explicit not_produced wording.")
NEOANTIGEN_NOT_RUN = (
    "_Neoantigen calling did not run for this cohort (the neoantigen module "
    "is disabled via run_neoantigen=false, or no per-pair neoantigen report "
    "was produced; it requires WGS plus bulk RNA for the expression filter)._\n"
)


ECDNA_NOT_RUN = (
    "_eCDNA/AmpliconSuite analysis did not run for this cohort "
    "(no rows in report/cohort_ecdna.tsv; enable run_ecdna=true with the "
    "AmpliconSuite reference bundle)._\n"
)

ECDNA_METHODS = (
    "Focal amplification architecture was reconstructed with "
    "AmpliconSuite-pipeline (v1.6, CNVkit seed intervals -> AmpliconArchitect "
    "-> AmpliconClassifier; Deshpande et al., *Nat Biotechnol* 2022) from the "
    "BQSR-aligned tumor WGS BAM (GRCh38; AA data repo for conserved-region "
    "filtering and the tumor-only CNVkit reference; conic solver clarabel). "
    "ecDNA_count is the number of circular extrachromosomal amplification "
    "features per sample; a count of 0 means no ecDNA was identified (the "
    "sample may still carry linear/BFB amplifications — see the "
    "ecDNA/amplification classification tables in the delivery directory).\n"
)

# Clinical interpretation: PASS+VEP variants joined with gnomAD AF and ClinVar
# (GRCh38 coordinates), tiered against CIViC assertions/evidence via
# build-independent matching (gene + protein change / ClinVar VariationID);
# CNV focal calls on the actionability panel; fusion candidates from Manta SV
# vs the curated pair table; AMP tiers follow the VICC meta-knowledgebase
# mapping (Wagner et al., Nat Genet 2020).
CLINICAL_METHODS = (
    "Actionable-variant interpretation matched PASS+VEP somatic variants to "
    "CIViC (monthly data dump, CC0; gene + protein-change and ClinVar "
    "VariationID matching because CIViC coordinates are GRCh37) with ClinVar "
    "pathogenicity context and gnomAD allele frequencies joined on GRCh38 "
    "coordinates via bcftools. AMP/ASCO/CAP tiers follow the VICC "
    "meta-knowledgebase mapping (Wagner et al., *Nat Genet* 2020); CNV focal "
    "amplification/deletion calls used a curated actionability gene panel "
    "cross-flagged with AmpliconSuite ecDNA evidence, and fusion candidates "
    "were screened against a curated partner table. Therapy options combine "
    "CIViC evidence with a curated NMPA/CSCO context table (approval region "
    "and line stated per row). All tumor-only calls are putative-somatic: "
    "without a matched normal, rare germline variants absent from gnomAD "
    "cannot be excluded, and tumor-only SV calls (tumorSV) are unscored. Clinical use "
    "requires orthogonal confirmation.\n"
)

CLINICAL_NOT_RUN = (
    "_Clinical interpretation: no cohort table (rules not instantiated or "
    "rotated out of the checkpoint window)._\n"
)

WGS_ALIGNQC_NOTE = (
    "_Metrics from samtools flagstat/stats and mosdepth (1Mb windows, "
    "10x/20x thresholds) on the BQSR BAMs. **Sex check** is a "
    "coverage-based screen: chrX/chrY means vs autosome mean "
    "(M: X/A<0.75 and Y/A>=0.05; F: X/A>=0.85 and Y/A<=0.02; else "
    "ambiguous) — the cohort has no recorded sex metadata, so treat it "
    "as a hypothesis to review, not a sample-sheet correction. "
    "**Cross-sample contamination** (contamination_freemix) is the "
    "VerifyBamID2 FREEMIX against the 1000G phase3 100k-marker b38 SVD "
    "panel (FREEMIX > 0.03 flags contamination); samples without a selfSM "
    "carry the explicit not_assessed marker rather than a blank._\n"
)

FUSION_SCREEN_NOTE = (
    "_Screening-level fusion candidates from STAR split-read chimeric "
    "junctions (chimSegmentMin 12, unique-mapping only), gene-annotated "
    "against GENCODE and matched to the actionable fusion panel. NO "
    "spanning-fragment support, transcript reconstruction, or "
    "RT-artifact filtering — every positive requires orthogonal RNA "
    "confirmation (FISH/RT-PCR/panel) before clinical use. This table "
    "COMPLEMENTS, not replaces, the Manta BND screen in the clinical "
    "interpretation section: the two modalities see different evidence "
    "classes (RNA junctions vs gDNA breakpoints)._\n"
)


def clinical_markdown(path: str, therapies_path: str = "",
                      title: str = "Clinical interpretation") -> str:
    """Render the cohort clinical table grouped by patient, Tier I first,
    plus the therapy-matching table and a tier legend."""
    rows = read_tsv(path)
    parts = [f"## {title}\n"]
    if not rows:
        parts.append(CLINICAL_NOT_RUN)
        return "\n".join(parts)
    parts.append(CLINICAL_METHODS)
    kb_tags = sorted({r.get("kb_tag", "") for r in read_tsv(therapies_path)
                      if r.get("kb_tag")}) or \
        sorted({r.get("kb_tag", "") for r in rows if r.get("kb_tag")})
    if kb_tags:
        parts.append(f"_Knowledgebase: {', '.join(kb_tags)} (CIViC monthly "
                     f"dump + ClinVar weekly; see report/clinical/"
                     f"kb_versions.tsv)._")
    parts.append(
        "\n**Tier legend** — Tier I: strong clinical significance "
        "(FDA/NMPA-approved or guideline-embedded therapy/diagnosis); "
        "Tier II: potential clinical significance (small-series or "
        "preclinical); Tier III: variant of unknown significance or "
        "non-therapeutic evidence only; Tier IV: benign/likely benign. "
        "Tiers derived per the VICC meta-knowledgebase mapping from "
        "**therapeutic (Predictive)** CIViC evidence/assertions; "
        "diagnostic/prognostic evidence is capped at Tier III.\n")
    cols = [c for c in ["pair_id", "class", "biomarker", "amp_tier", "detail",
                        "evidence", "oncokb_level", "oncokb_treatment",
                        "caveat"] if c in rows[0]]
    parts.append(tsv_markdown(path, title="Actionable biomarkers (all tiers)",
                              only=cols))
    tier12 = [r for r in rows if r.get("amp_tier") in ("I", "II")]
    if tier12:
        parts.append("**Tier I/II highlights** "
                     f"({len(tier12)} call(s)):\n")
        for r in tier12:
            parts.append(f"- `{r.get('pair_id', '?')}` {r.get('class', '')} — "
                         f"{r.get('biomarker', '')} "
                         f"(Tier {r.get('amp_tier', '?')}) "
                         f"{r.get('detail', '')}".rstrip())
        parts.append("")
    else:
        parts.append("_No Tier I/II actionable calls in this cohort._\n")
    therapies = read_tsv(therapies_path)
    if therapies:
        parts.append(tsv_markdown(
            therapies_path, title="Therapy options (CIViC evidence + curated "
                                  "NMPA/CSCO context; `requires` states the "
                                  "confirmation modality each option demands)",
            only=[c for c in ["pair_id", "biomarker", "therapy",
                              "region_or_approval", "line_or_level",
                              "requires", "source"] if c in therapies[0]]))
    return "\n".join(parts)




def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tmb")
    ap.add_argument("--ascat", help="ASCAT cohort purity/ploidy table")
    ap.add_argument("--ecdna", help="ecDNA cohort counts table (AmpliconClassifier)")
    ap.add_argument("--msi", help="MSI cohort table (BH-corrected)")
    ap.add_argument("--clinical", help="cohort clinical interpretation table")
    ap.add_argument("--clinical-therapies",
                    help="cohort therapy options table")
    ap.add_argument("--neoantigen-cohort",
                    help="cohort neoantigen burden table (pVACseq/MHCflurry)")
    ap.add_argument("--rna-qc")
    ap.add_argument("--alignqc",
                    help="WGS per-sample alignment QC table (N10/N11)")
    ap.add_argument("--fusion-screen",
                    help="cohort RNA fusion screening table (N12)")
    ap.add_argument("--scrna-metrics")
    ap.add_argument("--methods", help="methods Markdown fragment")
    ap.add_argument("--pairs", help="config/pairs.tsv")
    ap.add_argument("--notes", help="cohort-specific interpretation notes (Markdown)")
    ap.add_argument("--output-md", required=True)
    ap.add_argument("--output-html")
    ap.add_argument("--generated-at", default="",
                    help="optional fixed timestamp string; omit for "
                         "deterministic source-only report bytes")
    args = ap.parse_args()

    pairs = read_tsv(args.pairs)
    if args.generated_at:
        provenance = f"_Generated {args.generated_at} by the venus multi-omics pipeline (oxo-flow)._"
    else:
        provenance = "_Generated from pipeline outputs by the venus multi-omics pipeline (oxo-flow)._"
    parts: list[str] = [
        "# Venus cohort report",
        provenance,
        "",
        "## Cohort overview",
        "",
    ]
    if pairs:
        paired = [r for r in pairs if str(r.get("control", "")).strip()]
        tumor_only = [r for r in pairs if not str(r.get("control", "")).strip()]
        parts.append(
            f"- Samples: **{len(pairs)}** total ({len(paired)} paired "
            f"tumor/normal, {len(tumor_only)} tumor-only)")
        if paired:
            parts.append("- Paired tumor IDs: " +
                         ", ".join(r.get("experiment", "") for r in paired))
            parts.append("- Paired normal IDs: " +
                         ", ".join(r.get("control", "") for r in paired))
        if tumor_only:
            parts.append("- Tumor-only IDs: " +
                         ", ".join(r.get("experiment", "") for r in tumor_only))
    parts.append("")

    parts.append("## Tumor mutational burden (per Mb of callable territory)\n")
    parts.append(tmb_markdown(args.tmb, title="TMB summary"))
    parts.append(interpretation_markdown(args.tmb))

    if args.ascat:
        parts.append("## Tumor purity, ploidy and allele-specific copy number (ASCAT)\n")
        if read_tsv(args.ascat):
            parts.append(ASCAT_METHODS)
            parts.append(tsv_markdown(
                args.ascat, title="ASCAT fit summary",
                only=["sample", "purity", "ploidy", "psi",
                      "aberrant_cell_fraction", "goodness_of_fit",
                      "n_segments", "non_aberrant", "failed"]))
            parts.append(ASCAT_INTERP)
        else:
            parts.append(ASCAT_NOT_RUN)

    if args.ecdna:
        parts.append("## ecDNA / focal amplification (AmpliconSuite)\n")
        if read_tsv(args.ecdna):
            parts.append(ECDNA_METHODS)
            parts.append(tsv_markdown(
                args.ecdna, title="ecDNA counts per sample",
                only=["sample", "ecDNA_count"]))
        else:
            parts.append(ECDNA_NOT_RUN)

    if args.neoantigen_cohort:
        parts.append("## Neoantigen burden (MHC-I MHCflurry + MHC-II "
                     "MHCnuggetsII/MixMHC2pred, pVACseq)\n")
        if not read_tsv(args.neoantigen_cohort):
            parts.append(NEOANTIGEN_NOT_RUN + "\n")
        else:
            parts.append(NEOANTIGEN_NOTE + "\n")
            parts.append(tsv_markdown(
                args.neoantigen_cohort, title="Neoantigen burden per sample",
                only=["sample", "hla_alleles_typed",
                      "hla_alleles_predictor_usable", "candidates_reported",
                      "unique_candidates", "burden_strong_500nM",
                      "burden_highaff_100nM", "expr_tpm_pass",
                      "frameshift_neoantigens", "class2_hla_chains_typed",
                      "class2_unique_candidates", "class2_burden_strong_500nM",
                      "class2_burden_highaff_100nM",
                      "class2_frameshift_neoantigens", "predictors",
                      "predictors_note"]))

    if args.msi:
        parts.append("## Microsatellite instability (MSI)\n")
        rows = read_tsv(args.msi)
        if not rows:
            parts.append(MSI_NOT_RUN)
        else:
            parts.append(MSI_HEADER)
            parts.append(tsv_markdown(
                args.msi, title="MSI summary (reported vs BH-corrected)",
                only=["sample", "summary_total_sites", "reported_unstable",
                      "reported_pct", "bh_unstable", "bh_pct",
                      "uint16_saturated", "msi_status_wgs", "msi_status_wes"]))
            parts.append(msi_notes(rows))

    if args.clinical:
        parts.append(clinical_markdown(args.clinical, args.clinical_therapies,
                                       title="Clinical interpretation "
                                             "(actionable biomarkers & therapy context)"))

    if args.notes and Path(args.notes).exists():
        parts.append("### Cohort-specific findings\n")
        parts.append(Path(args.notes).read_text())

    parts.append("## Bulk RNA-seq alignment QC\n")
    parts.append(tsv_markdown(args.rna_qc, title="STAR alignment metrics"))

    if args.alignqc:
        parts.append("## WGS alignment QC (per sample)\n")
        parts.append(WGS_ALIGNQC_NOTE)
        parts.append(tsv_markdown(
            args.alignqc, title="mapping / duplicates / depth / coverage",
            only=["sample", "total_reads", "mapped_pct", "duplicate_pct",
                  "insert_size_median", "mean_depth", "coverage_10x_pct",
                  "coverage_20x_pct", "sex_x_ratio", "sex_y_ratio",
                  "predicted_sex", "contamination_freemix",
                  "contamination_snp_count", "contamination_read_count",
                  "contamination_avg_dp"]))

    if args.fusion_screen:
        parts.append("## RNA fusion screening (STAR chimeric junctions)\n")
        parts.append(FUSION_SCREEN_NOTE)
        parts.append(tsv_markdown(
            args.fusion_screen,
            title="fusion screening candidates (panel hits first)",
            only=["sample", "fusion_pair", "breakpoint_a", "breakpoint_b",
                  "split_reads", "panel_hit", "panel_label",
                  "evidence_class"]))

    parts.append("## Single-cell QC\n")
    parts.append(tsv_markdown(args.scrna_metrics, title="scRNA metrics"))

    if args.methods and Path(args.methods).exists():
        parts.append(Path(args.methods).read_text())
    else:
        parts.append("## Methods\n\n_(methods fragment missing — see run logs)_")

    md = "\n".join(parts) + "\n"
    Path(args.output_md).write_text(md)

    if args.output_html:
        body = md_to_html(md)
        doc = (
            "<!doctype html><html><head><meta charset='utf-8'>"
            "<title>Venus cohort report</title>"
            "<style>body{font-family:-apple-system,Segoe UI,Roboto,sans-serif;"
            "margin:2rem auto;max-width:1100px;line-height:1.5}"
            "table{border-collapse:collapse;width:100%;font-size:0.85rem}"
            "th,td{border:1px solid #ddd;padding:4px 8px;text-align:left}"
            "th{background:#f5f5f5}h1,h2,h3{color:#1a1a2e}</style></head>"
            f"<body>{body}</body></html>"
        )
        Path(args.output_html).write_text(doc)
    print(f"[clinical_report] wrote {args.output_md}"
          + (f" + {args.output_html}" if args.output_html else ""), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
