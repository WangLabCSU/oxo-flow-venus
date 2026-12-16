#!/usr/bin/env python3
"""Optional OncoKB enrichment for venus clinical interpretation (token-gated).

Reads the clinical_tier.py SNV evidence table and queries the OncoKB
annotation API (somatic protein-level; POST batch of a JSON array) for each
protein-altering variant, appending OncoKB levels (therapeutic 1-4,
resistance R1/R2) when returned. Requires a free academic token (register at
https://www.oncokb.org/api-access with an institutional email).

Tumor-type scoping: OncoKB levels are disease-specific. A mutation that is
LEVEL_1 pan-cancer (e.g. PIK3CA E542K without tumorType) drops to LEVEL_3B in
its actual disease (COADREAD / STAD). The rule therefore passes the cohort's
--cohort-tumor-type, which is mapped to the matching OncoTree code; an
explicit --tumor-type (OncoTree code) overrides the mapping. An unknown /
empty cohort tumor type falls back to pan-cancer queries and records the
scope in oncokb_tumor_type so the provenance is explicit.

Failures degrade to empty oncokb_* columns with a stderr note — the CIViC
layer remains the backbone when OncoKB is unavailable.

Output: same table + oncokb_level/oncokb_treatment/oncokb_mutation_effect/
oncokb_oncogenic/oncokb_fda_level/oncokb_tumor_type/oncokb_data_version.
"""
import argparse
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request

# Correct host/endpoint: the token-gated production host serves the
# protein-level somatic annotator under this path. Two prior shapes were wrong:
#   api.oncokb.org/api/v1/variants/annotate  -> 404/405 (no such route)
#   www.oncokb.org/api/v1/variants/annotate  -> 403
API = "https://www.oncokb.org/api/v1/annotate/mutations/byProteinChange"
# Therapeutic + resistance are the clinically actionable levels; Dx/Prognostic
# are deliberately excluded to keep this column therapy-focused.
TREATMENT_KEYS = ("highestSensitiveLevel", "highestResistanceLevel")

# venus cohort_tumor_type -> OncoKB OncoTree code.
COHORT_TO_ONCOTREE = {
    "colorectal": "COADREAD",
    "colorectal_cancer": "COADREAD",
    "gastric_gej": "STAD",
    "gastric": "STAD",
    "gastric_cancer": "STAD",
}

OUTPUT_COLS = ("oncokb_level", "oncokb_treatment", "oncokb_mutation_effect",
               "oncokb_oncogenic", "oncokb_fda_level", "oncokb_tumor_type",
               "oncokb_data_version")

_AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*", "Sec": "U", "Pyl": "O",
}
_AA_ONE = set("ACDEFGHIKLMNPQRSTVWY*")
# Single amino-acid substitution: A123B (no '.'/ins/del). Querying a
# malformed/unsupported token risks failing the whole batch POST, so keep the
# conservative missense-only contract (original behaviour).
_SUB_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY]$")


def resolve_tumor_type(explicit, cohort_tumor_type):
    """Explicit OncoTree code wins; else map the cohort label; else pan-cancer
    (empty string). Pure function so it can be unit-tested."""
    if explicit and explicit.strip():
        return explicit.strip()
    key = (cohort_tumor_type or "").strip().lower()
    return COHORT_TO_ONCOTREE.get(key, "")


def _three_to_one(hgvs):
    """OncoKB byProteinChange wants one-letter HGVS ('V600E'); VEP may emit
    three-letter ('p.Val600Glu'). Convert only when the string is three-letter."""
    body = hgvs[2:] if hgvs.startswith("p.") else hgvs
    if not any(body.startswith(k) for k in _AA3):
        return body
    return re.sub(r"[A-Z][a-z]{2}", lambda m: _AA3.get(m.group(0), m.group(0)), body)


def clean_alt(hgvsp):
    """Normalize to the alteration token OncoKB expects, dropping synonymous
    calls. hgvsp arrives percent-encoded for '=' ('Ala198%3D' = 'Ala198=')."""
    alt = urllib.parse.unquote(str(hgvsp)).strip()
    if alt.startswith("p."):
        alt = alt[2:]
    alt = _three_to_one(alt) if alt else alt
    if not alt or "=" in alt or "*" in alt:
        return ""
    # Only single-AA substitutions are queried (conservative: a malformed
    # token in a batch POST can fail the whole request; indels are left to
    # the CIViC layer).
    if not _SUB_RE.match(alt):
        return ""
    return alt


def annotate_rows(row_iter, tumor_type, reference_genome):
    """Build the OncoKB POST query list from (row) dicts. Returns
    (queries, positions) where positions are the iteration indices kept."""
    queries, todo = [], []
    for n, r in enumerate(row_iter):
        alt = clean_alt(r.get("hgvsp", "")) if r.get("hgvsp") else ""
        if not alt:
            continue
        q = {"referenceGenome": reference_genome,
             "gene": {"hugoSymbol": r["gene"]},
             "alteration": alt}
        if tumor_type:
            q["tumorType"] = tumor_type
        queries.append(q)
        todo.append(n)
    return queries, todo


def extract_fields(res, tumor_type):
    """Map one OncoKB response dict to the output column values."""
    oncogenic = res.get("oncogenic", "") or ""
    effect = res.get("mutationEffect") or {}
    known_effect = effect.get("knownEffect", "") if isinstance(effect, dict) else ""
    levels = [res.get(k) for k in TREATMENT_KEYS if res.get(k)]
    treatments, seen = [], set()
    for t in (res.get("treatments") or []):
        if not isinstance(t, dict):
            continue
        drugs = t.get("drugs") or []
        names = ";".join(d.get("drugName", "") for d in drugs
                         if isinstance(d, dict)) if isinstance(drugs, list) \
            else str(drugs)
        lvl = t.get("level", "")
        tag = f"{names}[{lvl}]"
        if (names or lvl) and tag not in seen:
            seen.add(tag)
            treatments.append(tag)
    return {
        "oncokb_level": ";".join(levels),
        "oncokb_treatment": ";".join(treatments),
        "oncokb_mutation_effect": known_effect,
        "oncokb_oncogenic": oncogenic,
        "oncokb_fda_level": res.get("highestFdaLevel", "") or "",
        "oncokb_data_version": res.get("dataVersion", "") or "",
    }


def main():
    import pandas as pd

    ap = argparse.ArgumentParser()
    ap.add_argument("--snv-evidence", required=True)
    ap.add_argument("--token-file", required=True,
                    help="file containing the OncoKB API token (keeps the "
                         "token out of engine command logs)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tumor-type", default="",
                    help="explicit OncoKB tumorType (OncoTree code); empty = "
                         "derive from --cohort-tumor-type")
    ap.add_argument("--cohort-tumor-type", default="",
                    help="venus cohort_tumor_type (colorectal/gastric_gej); "
                         "mapped to OncoTree via COHORT_TO_ONCOTREE")
    ap.add_argument("--reference-genome", default="GRCh38",
                    choices=("GRCh37", "GRCh38"))
    args = ap.parse_args()
    with open(args.token_file) as fh:
        token = fh.read().strip()

    tumor_type = resolve_tumor_type(args.tumor_type, args.cohort_tumor_type)

    df = pd.read_csv(args.snv_evidence, sep="\t", dtype=str).fillna("")
    for col in OUTPUT_COLS:
        if col not in df.columns:
            df[col] = ""
    df["oncokb_tumor_type"] = tumor_type or "pan-cancer"

    queries, todo_idx = annotate_rows(df.to_dict("records"), tumor_type,
                                      args.reference_genome)

    def passthrough(msg):
        sys.stderr.write(f"[clinical_oncokb] {msg}; leaving columns empty\n")
        df.to_csv(args.out, sep="\t", index=False)

    if not queries:
        passthrough("no protein-altering variants to query")
        return

    body = json.dumps(queries).encode()  # POST body is a JSON array
    req = urllib.request.Request(API, data=body, headers={
        "Content-Type": "application/json",
        "Accept": "application/json",
        "Authorization": f"Bearer {token}"})
    try:
        with urllib.request.urlopen(req, timeout=180) as resp:
            results = json.load(resp)
    except urllib.error.HTTPError as exc:
        return passthrough(f"API HTTP {exc.code} — check token validity")
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        return passthrough(f"API unreachable ({exc}); CIViC layer unaffected")

    if not isinstance(results, list) or len(results) != len(queries):
        got = len(results) if isinstance(results, list) else "non-list"
        return passthrough(f"unexpected response length ({got} vs {len(queries)})")

    n_hit = 0
    for idx, res in zip(todo_idx, results):
        if not isinstance(res, dict):
            continue
        fields = extract_fields(res, tumor_type)
        for k, v in fields.items():
            df.at[idx, k] = v
        df.at[idx, "oncokb_tumor_type"] = tumor_type or "pan-cancer"
        if (fields["oncokb_level"] or fields["oncokb_treatment"]
                or fields["oncokb_oncogenic"] not in ("", "Unknown")):
            n_hit += 1

    df.to_csv(args.out, sep="\t", index=False)
    sys.stderr.write(f"[clinical_oncokb] enriched {len(queries)} variants "
                     f"(tumorType={tumor_type or 'pan-cancer'}, "
                     f"{n_hit} with OncoKB content) -> {args.out}\n")


if __name__ == "__main__":
    main()
