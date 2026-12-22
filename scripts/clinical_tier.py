#!/usr/bin/env python3
"""SNV/indel clinical evidence extraction + AMP/ASCO/CAP tiering for venus.

Input: the rule's bcftools-annotated PASS+VEP VCF (ClinVar ID/CLNSIG joined by
coordinate, gnomAD AF joined as INFO/AF) plus CIViC monthly dump TSVs.

CIViC coordinates are GRCh37 while the pipeline is GRCh38, so matching is
build-independent (same strategy as the OncoKB annotator):
  1. gene + normalized protein change (HGVSp core, 1-letter aa)  [primary]
  2. ClinVar VariationID bridge (VCF ID joined from clinvar.vcf.gz,
     compared against CIViC clinvar_ids)                          [secondary]
  3. GRCh38 coordinate equality                                   [tertiary]

AMP tiers follow the VICC meta-knowledgebase mapping (Wagner et al., Nat Genet
2020, PMC7127986): CIViC assertion amp_category passthrough when present,
otherwise evidence level A->Tier I-A, B->I-B, C->II-C, D->II-D, E->III;
benign-only assertion -> Tier IV; unmatched protein-altering -> Tier III.

Output: long TSV, one row per protein-altering or KB-matched PASS variant
allele. Multiallelic Mutect2 records are expanded per ALT allele: CSQ entries
are matched by their `Allele` subfield (single-ALT records keep the legacy
first-entry fallback), FORMAT/AF and FORMAT/AD (Number=R) plus INFO/AF
(gnomAD, Number=A) are remapped per ALT, and coordinate matching uses that
ALT allele — so every ALT is tiered from its own consequence and allele
fraction. Explicit allele-specific ClinVar `INFO/CLNSIG` vectors (header
`Number=A` or `R` with the exact expected length) are mapped per ALT for every
record, including single-ALT records (`Number=R` carries REF and ALT; only the
ALT value is used), with wrong-length or missing (`.`) entries failing closed.
ClinVar `ID`/`INFO/CLNSIG` added by `bcftools annotate` are record-level
(a ClinVar record matching one ALT annotates the whole multiallelic record), so
record-level attribution applies only to single-ALT records: on multi-ALT
records the record ID is not used as a CIViC bridge and non-vector `CLNSIG` is
dropped — fail closed, never copy another ALT's ClinVar evidence or tier onto
an unmatched ALT.
Match precedence: (1) exact protein key, (2) ClinVar VariationID bridge,
(3) GRCh38 coordinate equality, (4) AA-interval overlap for in-frame
indels/delins/dups (issue #30): query HGVSp and CIViC variant names /
hgvs_descriptions / vicc_compliant_name are parsed into (op, start, end)
keys — del / delins / ins with dup normalized to ins (CIViC "H773_V774insH"
and p.His773dup are the same event) — and matched by same-op interval
overlap, nearest-interval candidate wins. Interval matches are labeled in
tier_basis ("interval:del:746-750") so recall-via-overlap stays auditable;
named events without coordinates (e.g. MET "EX14 skipping") are NOT indexed
and honestly fall through to no_kb_match.
Stdlib + pandas + pysam; CSQ subfield order read from the VCF header
(same contract as scripts/vcf2maf_light.py).
"""
import argparse
import re
import sys

import pandas as pd
import pysam

AA3TO1 = {
    "ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C", "gln": "Q",
    "glu": "E", "gly": "G", "his": "H", "ile": "I", "leu": "L", "lys": "K",
    "met": "M", "phe": "F", "pro": "P", "ser": "S", "thr": "T", "trp": "W",
    "tyr": "Y", "val": "V", "ter": "*",
}
CODE_KEEP = {"missense_variant", "synonymous_variant", "stop_gained", "stop_lost",
             "start_lost", "frameshift_variant", "inframe_insertion",
             "inframe_deletion", "protein_altering_variant",
             "splice_acceptor_variant", "splice_donor_variant",
             "transcript_ablation"}
SUB_RE = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")
P_RE = re.compile(r"^([A-Za-z]{3})(\d+)([A-Za-z]{3})$")
PIECE_RE = re.compile(r"(?:[A-Za-z]{3}|[A-Z*])(\d+)")
CSQ_FORMAT_RE = re.compile(r"Format[:=]\s*([^\">]+)")


def _aa1(three):
    key = three.lower()
    if key in AA3TO1:
        return AA3TO1[key]
    if key == "xaa":
        return "X"
    return ""


def _hgvsp_core(hgvsp):
    """Strip accession/p. and a predicted-change parenthesis pair, keeping
    any trailing suffix (fs/del/ins/etc.) so callers can reject it."""
    if not hgvsp:
        return ""
    s = str(hgvsp).split(":")[-1].strip()
    if s.startswith("p."):
        s = s[2:].strip()
    if s.startswith("(") and s.endswith(")"):
        s = s[1:-1].strip()
    return s


def norm_hgvsp_core(hgvsp):
    """p.Thr315Ile -> T315I ; p.Glu384Ter -> E384* ; '' if unusual form.

    Only a complete missense substitution is accepted.  Anchoring the full
    core prevents p.Gly746ValfsTer12 from being indexed as G746V (the old
    unanchored prefix match turned frameshifts into false missense keys)."""
    s = _hgvsp_core(hgvsp)
    m = P_RE.fullmatch(s)
    if not m:
        return ""
    a1, a3 = _aa1(m.group(1)), _aa1(m.group(3))
    if not a1 or not a3:
        return ""
    return f"{a1}{m.group(2)}{a3}"


def hgvsp_display(hgvsp):
    """Cleaned HGVSp for reporting: keeps indel forms readable
    (p.Glu746_Ala750del -> Glu746_A750del style raw core) when the
    substitution normalizer has no exact key for them."""
    if not hgvsp:
        return ""
    return _hgvsp_core(hgvsp)


def find_p_op(s):
    """Locate the HGVS protein op in a p.-core string.
    Returns (match, op) with op in {del, delins, ins}; dup is normalized to
    ins downstream (CIViC 'H773_V774insH' == p.His773dup). Nucleotide-only
    strings (c./g. forms) yield no AA pieces and are rejected later."""
    m = re.search(r"delins(?=[A-Z*])", s)
    if m:
        return m, "delins"
    for pat, op in ((r"del(?![a-z])", "del"),
                    (r"ins(?=[A-Z*]|$)", "ins"),
                    (r"dup(?![a-z])", "dup")):
        m = re.search(pat, s)
        if m:
            return m, op
    return None, None


def parse_p_interval(expr):
    """HGVS protein change -> (op, start, end) for in-frame indel classes.
    p.Glu746_Ala750del -> ('del',746,750); p.Val600_Lys601delinsGluAla ->
    ('delins',600,601); p.Met751_Ile752insArg -> ('ins',751,752);
    p.His773dup -> ('ins',773,773). Substitutions/frameshifts/ter-codes and
    nucleotide-only expressions -> None."""
    if not expr:
        return None
    s = _hgvsp_core(expr)
    if "fs" in s or "=" in s or "ext" in s:
        return None
    m, op = find_p_op(s)
    if not op:
        return None
    if op == "dup":  # dup == insertion of the duplicated residues
        op = "ins"
    pieces = PIECE_RE.findall(s[:m.start()])
    if not pieces:
        return None
    if len(pieces) == 1:
        a = int(pieces[0])
        return (op, a, a)
    a, b = int(pieces[0]), int(pieces[1])
    return (op, min(a, b), max(a, b))


def _hgvs_is_nonsubstitution(token):
    """True when an HGVS description explicitly names a frameshift, indel,
    duplication, synonymous or extension change (i.e. a non-missense event).
    Used to suppress a misleading short CIViC name such as 'W288C' when the
    authoritative hgvs_descriptions say p.Trp288CysfsTer12."""
    core = _hgvsp_core(token)
    if not core or norm_hgvsp_core(token):
        return False
    return any(op in core for op in ("fs", "del", "ins", "dup", "=", "ext",
                                     "?", "Ter"))


def civic_protein_keys(name, hgvs_field):
    """Exact missense substitution keys only.

    CIViC names use one-letter p.Xaa123Yaa (indels such as H773_V774insH do
    not fullmatch); HGVS descriptions may be comma-separated and use
    three-letter codes.  Frameshift/indel/synonymous/extension forms are
    rejected: a frameshift is not evidence for the missense substitution
    sharing its first amino acid.  When hgvs_descriptions explicitly describe
    a non-substitution event, the short variant name is not trusted to create
    a missense key either."""
    keys = set()
    hgvs_tokens = [h.strip() for h in str(hgvs_field or "").split(",") if h.strip()]
    hgvs_keys = {norm_hgvsp_core(h) for h in hgvs_tokens}
    hgvs_keys.discard("")
    hgvs_nonsub = any(_hgvs_is_nonsubstitution(h) for h in hgvs_tokens)
    m = SUB_RE.fullmatch(str(name or "").strip())
    if m and not hgvs_nonsub:
        keys.add(f"{m.group(1)}{m.group(2)}{m.group(3)}")
    keys |= hgvs_keys
    return keys


def civic_interval_keys(name, hgvs_field, vicc_field):
    """(op, start, end) keys from a CIViC variant's name + hgvs_descriptions +
    vicc_compliant_name, for the interval-overlap index (issue #30). Named
    events without AA coordinates (e.g. 'EX14 skipping') yield nothing."""
    keys = set()
    texts = [name or ""]
    texts.extend(t.strip() for t in (hgvs_field or "").split(","))
    texts.extend(t.strip() for t in (vicc_field or "").split(","))
    for t in texts:
        if not t:
            continue
        iv = parse_p_interval(t)
        if iv:
            keys.add(iv)
    return keys


def parse_amp_category(raw):
    """'Tier I - Level A' / 'TIER_II_LEVEL_C' / 'Tier IV' -> (tier, level)."""
    if not raw:
        return "", ""
    s = str(raw).upper().replace("_", " ")
    mt = re.search(r"TIER\s*-?\s*(III|IV|II|I)\b", s)
    ml = re.search(r"LEVEL\s*-?\s*([ABCD])\b", s)
    return (mt.group(1) if mt else "", ml.group(1) if ml else "")


def tier_from_evidence_level(lvl):
    return {"A": ("I", "A"), "B": ("I", "B"), "C": ("II", "C"),
            "D": ("II", "D"), "E": ("III", "")}.get(lvl, ("", ""))


def load_civic(variant_tsv, evidence_tsv, assertion_tsv):
    tv = pd.read_csv(variant_tsv, sep="\t", dtype=str).fillna("")
    ev = pd.read_csv(evidence_tsv, sep="\t", dtype=str).fillna("")
    asex = pd.read_csv(assertion_tsv, sep="\t", dtype=str).fillna("")

    ev_by_mp = {str(k): v for k, v in ev.groupby("molecular_profile_id")}
    as_by_mp = {str(k): v for k, v in asex.groupby("molecular_profile_id")}

    variants, by_protein, by_clinvar, by_coord, by_interval = {}, {}, {}, {}, {}
    for _, r in tv.iterrows():
        vid = r["variant_id"]
        mp = str(r.get("single_variant_molecular_profile_id", ""))
        ev_levels, ev_types, therapies, diseases = set(), set(), set(), set()
        amp_tier, amp_level, amp_raw, reg_approval, nccn, benign = "", "", "", "", "", False
        ev_pairs = []
        assert_predictive_seen = False
        assert_any_tiered = False
        for sub in (ev_by_mp.get(mp), as_by_mp.get(mp)):
            if sub is None:
                continue
            therapies |= set(t for t in sub["therapies"] if t)
            diseases |= set(d for d in sub["disease"] if d)
            if "evidence_level" in sub.columns:
                ev_levels |= set(sub["evidence_level"])
                ev_types |= set(sub["evidence_type"])
                ev_pairs.extend(zip(sub["evidence_level"], sub["evidence_type"]))
            if "amp_category" in sub.columns:
                for _, a in sub.iterrows():
                    t, l = parse_amp_category(a.get("amp_category", ""))
                    a_type = str(a.get("assertion_type", ""))
                    # AMP tier I/II come from THERAPEUTIC assertions only;
                    # diagnostic/prognostic/predisposing assertions describe
                    # the variant but do not make it drug-actionable.
                    if a_type == "Predictive":
                        assert_predictive_seen = True
                    if t:
                        assert_any_tiered = True
                        if a_type == "Predictive" and (not amp_tier or (t, l) < (amp_tier, amp_level)):
                            amp_tier, amp_level, amp_raw = t, l, a.get("amp_category", "")
                            reg_approval = a.get("regulatory_approval", "")
                            nccn = a.get("nccn_guideline", "")
                    sig = str(a.get("significance", ""))
                    if "benign" in sig.lower():
                        # Includes Benign and Likely Benign (both AMP Tier IV).
                        benign = True
                    if t == "IV":
                        # AMP Tier IV is the benign/likely-benign category.
                        benign = True
        # Evidence-level fallback: THERAPEUTIC (Predictive) items only — a
        # Level-A prognostic item must not masquerade as an actionable Tier I.
        # A benign-only variant is Tier IV before the non-therapeutic Tier-III
        # fallback (audit: order-dependent benign classification).
        if not amp_tier:
            pred_levels = sorted(l for l, t in ev_pairs if t == "Predictive")
            if pred_levels:
                amp_tier, amp_level = tier_from_evidence_level(pred_levels[0])
            elif benign:
                amp_tier = "IV"
            elif assert_any_tiered and not assert_predictive_seen:
                amp_tier = "III"  # tiered assertions exist, none therapeutic
            elif ev_levels:
                amp_tier = "III"  # evidence exists, none therapeutic-tiered
        clinv = {x.strip() for x in re.split(r"[,;]", r.get("clinvar_ids", "")) if x.strip()}
        build = r.get("reference_build", "")
        coord = (r.get("chromosome", ""), r.get("start", ""), r.get("stop", ""),
                 r.get("reference_bases", ""), r.get("variant_bases", ""))
        variants[vid] = {
            "gene": r["feature_name"], "civic_variant": r["variant"],
            "protein_keys": civic_protein_keys(r["variant"], r.get("hgvs_descriptions", "")),
            "interval_keys": civic_interval_keys(
                r["variant"], r.get("hgvs_descriptions", ""),
                r.get("vicc_compliant_name", "")),
            "clinvar_ids": clinv,
            "evidence_levels": ";".join(sorted(ev_levels)),
            "evidence_types": ";".join(sorted(ev_types)),
            "therapies": ";".join(sorted(therapies)),
            "diseases": ";".join(sorted(diseases)),
            "amp_tier": amp_tier, "amp_level": amp_level, "amp_raw": amp_raw,
            "regulatory_approval": reg_approval, "nccn_guideline": nccn,
            "benign": benign,
        }
        for k in variants[vid]["protein_keys"]:
            by_protein.setdefault((r["feature_name"].upper(), k), []).append(vid)
        for k in variants[vid]["interval_keys"]:
            by_interval.setdefault((r["feature_name"].upper(), k[0]), []).append(
                (k[1], k[2], vid))
        for cid in clinv:
            by_clinvar.setdefault(cid, []).append(vid)
        if build == "GRCh38" and coord[0] and coord[1] and coord[3] and coord[4]:
            # normalize away chr prefixes on both sides (CIViC rows use "1")
            by_coord.setdefault(
                (coord[0].removeprefix("chr"), coord[1], coord[3], coord[4]),
                []).append(vid)
    return variants, by_protein, by_clinvar, by_coord, by_interval


TIER_RANK = {"I": 0, "II": 1, "III": 2, "IV": 3, "": 4}


def aggregate_variants(variants, vids):
    """Merge all CIViC rows matched for one protein/ID/coordinate key.

    CIViC often stores the same protein substitution on more than one variant
    record (different transcripts/aliases).  Indexing with first-row-wins made
    the result depend on TSV row order; union the evidence-bearing fields and
    choose the best tier deterministically.  Singleton keys return the exact
    original record (no behaviour change for ordinary matches)."""
    unique = []
    for v in vids:
        if v in variants and v not in unique:
            unique.append(v)
    if not unique:
        return None
    if len(unique) == 1:
        return dict(variants[unique[0]])
    rows = [variants[v] for v in unique]
    best = min(rows, key=lambda v: (TIER_RANK.get(v["amp_tier"], 9),
                                    v["amp_level"], v["civic_variant"], v["gene"]))
    def union(field):
        vals = set()
        for v in rows:
            val = v.get(field, "")
            if isinstance(val, (set, list, tuple)):
                vals.update(str(x) for x in val if x)
            elif val:
                vals.add(str(val))
        return ";".join(sorted(vals))
    out = dict(best)
    for field in ("evidence_levels", "evidence_types", "therapies", "diseases",
                  "clinvar_ids", "amp_raw", "regulatory_approval",
                  "nccn_guideline", "civic_variant"):
        out[field] = union(field)
    out["protein_keys"] = set().union(*(v["protein_keys"] for v in rows))
    out["interval_keys"] = set().union(*(v["interval_keys"] for v in rows))
    # only benign when every duplicate row says so; an actionable row must
    # never be erased by a benign alias record.
    out["benign"] = all(v["benign"] for v in rows)
    return out


def csq_field_names(vcf):
    """Ordered CSQ subfield names from the header (vcf2maf_light contract)."""
    for rec in vcf.header.records:
        if rec.key == "INFO" and rec.get("ID") == "CSQ":
            m = CSQ_FORMAT_RE.search(rec.get("Description", ""))
            if m:
                return [f.strip() for f in m.group(1).split("|")]
    return []


def csq_entries(csq_raw, fields):
    """All CSQ entries as dicts keyed by subfield name."""
    if csq_raw is None:
        return []
    if isinstance(csq_raw, (list, tuple)):
        items = list(csq_raw)
    else:
        items = str(csq_raw).split(",")
    entries = []
    for item in items:
        s = str(item)
        if not s:
            continue
        entries.append(dict(zip(fields, s.split("|"))))
    return entries


def csq_pick(csq_raw, fields, alt=None, alt_index=0, alts=None):
    """Pick the CSQ entry for one ALT allele (same contract as vcf2maf_light).

    Match the `Allele` subfield against the ALT so a multiallelic record
    cannot take another allele's consequence. Single-ALT records keep the
    legacy first-entry fallback; multi-ALT records without an Allele subfield
    pair entries by ALT order only when the counts match."""
    entries = csq_entries(csq_raw, fields)
    if not entries:
        return None
    alts = list(alts) if alts is not None else ([alt] if alt else [])
    if alt is None and alts:
        alt = alts[0]
    norm_alt = str(alt or "").strip().upper()
    for entry in entries:
        if entry.get("Allele", "").strip().upper() == norm_alt:
            return entry
    if len(alts) <= 1:
        return entries[0]
    if not any(e.get("Allele", "").strip() for e in entries) and len(entries) == len(alts):
        return entries[alt_index]
    return None


def allele_value(seq, alt_index, n_alts):
    """Per-ALT Number=A field value; None when it cannot be mapped safely."""
    if seq is None or seq == () or seq == "":
        return None
    if isinstance(seq, (list, tuple)):
        if len(seq) == 0:
            return None
        if len(seq) == n_alts:
            return seq[alt_index]
        if n_alts == 1:
            return seq[0]
        if len(seq) > n_alts:
            return seq[alt_index]
        return None
    return seq


def ad_vaf(ad, alt_index, n_alts):
    """Per-ALT VAF from FORMAT/AD (Number=R): alt_i / sum(AD)."""
    if not ad:
        return None
    vals = []
    for value in ad:
        if value is None:
            return None
        try:
            vals.append(int(value))
        except (TypeError, ValueError):
            return None
    if len(vals) < 2:
        return None
    if n_alts == 1:
        alt_count = vals[1]
    elif len(vals) >= n_alts + 1:
        alt_count = vals[alt_index + 1]
    else:
        return None
    total = sum(vals)
    return (alt_count / total) if total > 0 else None


def clinvar_id_for_alt(rec, n_alts):
    """Return the ClinVar variation ID attributable to the record/ALT.

    ``bcftools annotate -c ID`` writes the ID at record level; on a
    multiallelic record a ClinVar entry matching one ALT annotates the whole
    record, so the ID cannot be attributed to a specific ALT without guessing.
    Only single-ALT records keep the legacy ClinVar ID bridge."""
    if n_alts != 1 or not rec.id:
        return ""
    return str(rec.id)


def clinvar_sig_for_alt(rec, alt_index, n_alts, info_number):
    """Return CLNSIG attributable to one ALT (allele-aware, fail closed).

    An explicitly allele-specific INFO vector (header Number=A or R with the
    exact expected length) is mapped per ALT for every record, including
    single-ALT records; Number=R carries REF then ALT, so only the ALT value is
    used. Wrong-length or missing (.) vector entries fail closed. Only
    non-vector record-level values on a single-ALT record use the legacy
    fallback; record-level values on multi-ALT records are dropped rather than
    copied onto every ALT.
    """
    raw = rec.info.get("CLNSIG")
    if raw is None:
        return ""
    number = str(info_number or "").upper()
    values = list(raw) if isinstance(raw, (list, tuple)) else [raw]
    if number == "A":
        if len(values) != n_alts:
            return ""
        value = values[alt_index]
    elif number == "R":
        if len(values) != n_alts + 1:
            return ""
        value = values[alt_index + 1]
    elif n_alts == 1:
        # pysam returns a scalar str for Number=1 String INFO and a tuple for
        # Number=.; join tuples with ';' rather than iterating characters
        # ("Pathogenic" -> "P;a;t;h;o;g;e;n;i;c", audit M1).
        if isinstance(raw, str):
            return raw
        return ";".join(raw) if raw else ""
    else:
        return ""
    if value is None:
        return ""
    if isinstance(value, (list, tuple)):
        parts = []
        for item in value:
            if item is None:
                continue
            text = str(item)
            if text in ("", "."):
                continue
            parts.append(text)
        value = ";".join(parts)
    else:
        value = str(value)
    return "" if value in ("", ".") else value


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--civic-variant-tsv", required=True)
    ap.add_argument("--civic-evidence-tsv", required=True)
    ap.add_argument("--civic-assertion-tsv", required=True)
    ap.add_argument("--kb-tag", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tumor-id", default="",
                    help="VCF sample name of the tumor. Resolved by NAME so a "
                         "paired normal-first VCF cannot silently supply the "
                         "normal's AF/AD/DP. Falls back to the first sample.")
    args = ap.parse_args()

    variants, by_protein, by_clinvar, by_coord, by_interval = load_civic(
        args.civic_variant_tsv, args.civic_evidence_tsv, args.civic_assertion_tsv)
    n_iv = sum(len(v) for v in by_interval.values())
    sys.stderr.write(f"[clinical_tier] CIViC variants indexed: {len(variants)} "
                     f"(interval keys: {n_iv})\n")

    vcf = pysam.VariantFile(args.vcf)
    fields = csq_field_names(vcf)
    if not fields:
        sys.exit("[clinical_tier] CSQ Format header not found — not a vep-rs VCF?")
    _samples = list(vcf.header.samples)
    if args.tumor_id:
        if args.tumor_id in _samples:
            sample = args.tumor_id
        else:
            sys.exit(f"[clinical_tier] --tumor-id {args.tumor_id!r} not among VCF "
                     f"samples {_samples} — refusing to guess (paired VCFs list "
                     f"the normal first).")
    else:
        sample = _samples[0] if _samples else ""

    clinvar_info = vcf.header.info.get("CLNSIG")
    clnsig_number = (
        ""
        if clinvar_info is None or getattr(clinvar_info, "number", None) is None
        else str(clinvar_info.number)
    )
    rows = []
    for rec in vcf.fetch():
        csq_raw = rec.info.get("CSQ")
        entries = csq_entries(csq_raw, fields)
        if not entries:
            continue
        alts = list(rec.alts) if rec.alts else []
        if not alts:
            continue
        n_alts = len(alts)
        smp = rec.samples.get(sample, {}) if sample else {}
        dp = int(smp["DP"]) if smp.get("DP") else ""
        # Record-level ClinVar ID/CLNSIG from bcftools annotate cannot be
        # attributed to a specific ALT on a multiallelic record; fail closed
        # (single-ALT records keep the legacy record-level behaviour).
        clinvar_id = clinvar_id_for_alt(rec, n_alts)
        gaf_raw = rec.info.get("AF")

        for alt_index, alt in enumerate(alts):
            c = csq_pick(csq_raw, fields, alt=alt, alt_index=alt_index, alts=alts)
            if not c:
                continue
            cons = c.get("Consequence", "")
            if not cons or not CODE_KEEP.intersection(cons.split("&")):
                continue
            gene = c.get("SYMBOL", "")
            hgvsp_raw = c.get("HGVSp", "")
            hgvsp = norm_hgvsp_core(hgvsp_raw)
            clinvar_sig = clinvar_sig_for_alt(rec, alt_index, n_alts, clnsig_number)
            vaf = None
            af = allele_value(smp.get("AF"), alt_index, n_alts)
            if af is not None:
                try:
                    vaf = round(float(af), 4)
                except (TypeError, ValueError):
                    vaf = None
            if vaf is None:
                fallback = ad_vaf(smp.get("AD"), alt_index, n_alts)
                if fallback is not None:
                    vaf = round(fallback, 4)
            if vaf is None:
                vaf = ""
            gaf = allele_value(gaf_raw, alt_index, n_alts)
            try:
                gnomad_af = round(float(gaf), 6) if gaf is not None else ""
            except (TypeError, ValueError):
                gnomad_af = ""

            vid = basis = None
            matched_vids = []
            hit = by_protein.get((gene.upper(), hgvsp)) if hgvsp else None
            if hit:
                vid, basis = hit[0], f"protein:{gene}:{hgvsp}"
                matched_vids = hit
            elif clinvar_id and clinvar_id in by_clinvar:
                vid = by_clinvar[clinvar_id][0]
                basis = f"clinvar:{clinvar_id}"
                matched_vids = by_clinvar[clinvar_id]
            elif (rec.chrom.removeprefix("chr"), str(rec.pos), rec.ref, alt) in by_coord:
                ckey = (rec.chrom.removeprefix("chr"), str(rec.pos), rec.ref, alt)
                vid = by_coord[ckey][0]
                basis = "grch38_coord"
                matched_vids = by_coord[ckey]
            else:
                # issue #30: in-frame indel/delins/dup — match by AA-interval
                # overlap (same op class); nearest-interval candidate wins.
                # Audit M6: require the overlap to cover >=50% of the LONGER
                # interval so edge-grazing candidates cannot inherit a hotspot's
                # tier/therapy mapping.
                qiv = parse_p_interval(hgvsp_raw)
                if qiv:
                    qop, qs, qe = qiv
                    qlen = qe - qs + 1
                    cands = []
                    for cs_, ce_, vid_ in by_interval.get((gene.upper(), qop), []):
                        if cs_ > qe or ce_ < qs:
                            continue
                        ov = min(qe, ce_) - max(qs, cs_) + 1
                        if ov * 2 >= max(qlen, ce_ - cs_ + 1):
                            cands.append((cs_, ce_, vid_))
                    if cands:
                        cands.sort(key=lambda t: (abs(t[0] - qs) + abs(t[1] - qe), str(t[2])))
                        cs, ce, vid = cands[0]
                        basis = f"interval:{qop}:{cs}-{ce}"
                        matched_vids = [v for c1, c2, v in cands if (c1, c2) == (cs, ce)]
            base = {
                "chrom": rec.chrom, "pos": rec.pos, "ref": rec.ref, "alt": alt,
                "gene": gene,
                "hgvsp": hgvsp or hgvsp_display(hgvsp_raw),
                "consequence": cons, "tumor_vaf": vaf,
                "tumor_dp": dp, "gnomad_af": gnomad_af, "clinvar_id": clinvar_id,
                "clinvar_sig": clinvar_sig, "kb_tag": args.kb_tag,
            }
            if vid is None:
                if not base["hgvsp"]:
                    if not cons.startswith("splice") and cons != "transcript_ablation":
                        continue  # no protein change, no KB match, no mechanism note
                    rows.append({**base, "civic_variant_id": "", "civic_variant": "",
                                 "civic_evidence_levels": "", "civic_evidence_types": "",
                                 "civic_therapies": "", "civic_diseases": "",
                                 "amp_tier": "", "amp_level": "", "evidence_source": "",
                                 "tier_basis": "non_protein_mechanism"})
                    continue
                rows.append({**base, "civic_variant_id": "", "civic_variant": "",
                             "civic_evidence_levels": "", "civic_evidence_types": "",
                             "civic_therapies": "", "civic_diseases": "",
                             "amp_tier": "III", "amp_level": "", "evidence_source": "",
                             "tier_basis": "no_kb_match"})
                continue
            # Aggregate alias rows for the same lookup key deterministically.
            vid = ";".join(sorted(set(matched_vids)))
            v = aggregate_variants(variants, matched_vids)
            # a benign-only assertion must not erase an actionable tier from the
            # same variant; flip to IV only when nothing actionable was derived
            tier = v["amp_tier"]
            if v["benign"] and not tier:
                tier = "IV"
            rows.append({**base, "civic_variant_id": vid, "civic_variant": v["civic_variant"],
                         "civic_evidence_levels": v["evidence_levels"],
                         "civic_evidence_types": v["evidence_types"],
                         "civic_therapies": v["therapies"], "civic_diseases": v["diseases"],
                         "amp_tier": tier,
                         "amp_level": v["amp_level"],
                         "evidence_source": "CIViC:" + (v["amp_raw"] or v["evidence_levels"]),
                         "tier_basis": basis})

    out = pd.DataFrame(rows, columns=[
        "chrom", "pos", "ref", "alt", "gene", "hgvsp", "consequence",
        "tumor_vaf", "tumor_dp", "gnomad_af", "clinvar_id", "clinvar_sig",
        "kb_tag", "civic_variant_id", "civic_variant", "civic_evidence_levels",
        "civic_evidence_types", "civic_therapies", "civic_diseases",
        "amp_tier", "amp_level", "evidence_source", "tier_basis"])
    out = out.fillna("")
    out.to_csv(args.out, sep="\t", index=False)
    sys.stderr.write(f"[clinical_tier] wrote {len(out)} rows -> {args.out}\n")


if __name__ == "__main__":
    main()
