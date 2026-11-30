#!/usr/bin/env python3
"""Optional OncoKB enrichment for venus clinical interpretation (token-gated).

Reads the clinical_tier.py SNV evidence table and queries the OncoKB
annotation API (somatic protein-level; POST batch of a JSON array) for each
protein-altering variant, appending OncoKB levels (therapeutic 1-4,
resistance R1/R2) when returned. Requires a free academic token (register at
https://www.oncokb.org/api-access with an institutional email).

Failures degrade to empty oncokb_* columns with a stderr note — the CIViC
layer remains the backbone when OncoKB is unavailable.

Output: same table + oncokb_level/oncokb_treatment/oncokb_mutation_effect columns.
"""
import argparse
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request

import pandas as pd

# Correct host/endpoint: the token-gated production host serves the
# protein-level somatic annotator under this path. Two prior shapes were wrong:
#   api.oncokb.org/api/v1/variants/annotate  -> 404/405 (no such route)
#   www.oncokb.org/api/v1/variants/annotate  -> 403
API = "https://www.oncokb.org/api/v1/annotate/mutations/byProteinChange"
# Therapeutic + resistance are the clinically actionable levels; Dx/Prognostic
# are deliberately excluded to keep this column therapy-focused.
TREATMENT_KEYS = ("highestSensitiveLevel", "highestResistanceLevel")

_AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*", "Sec": "U", "Pyl": "O",
}
_AA_ONE = set("ACDEFGHIKLMNPQRSTVWY*")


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
    # A bare missense token starts with a single-letter AA; guard against
    # anything that is not a protein substitution.
    if alt[0] not in _AA_ONE:
        return ""
    return alt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snv-evidence", required=True)
    ap.add_argument("--token-file", required=True,
                    help="file containing the OncoKB API token (keeps the "
                         "token out of engine command logs)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tumor-type", default="",
                    help="OncoKB tumorType (OncoTree); empty = pan-cancer")
    ap.add_argument("--reference-genome", default="GRCh38",
                    choices=("GRCh37", "GRCh38"))
    args = ap.parse_args()
    with open(args.token_file) as fh:
        token = fh.read().strip()

    df = pd.read_csv(args.snv_evidence, sep="\t", dtype=str).fillna("")
    for col in ("oncokb_level", "oncokb_treatment", "oncokb_mutation_effect"):
        if col not in df.columns:
            df[col] = ""

    queries, todo_idx = [], []
    for idx, r in df.iterrows():
        alt = clean_alt(r["hgvsp"]) if r.get("hgvsp") else ""
        if not alt:
            continue
        q = {"referenceGenome": args.reference_genome,
             "gene": {"hugoSymbol": r["gene"]},
             "alteration": alt}
        if args.tumor_type:
            q["tumorType"] = args.tumor_type
        queries.append(q)
        todo_idx.append(idx)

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
        oncogenic = res.get("oncogenic", "") or ""
        df.at[idx, "oncokb_mutation_effect"] = oncogenic
        # OncoKB reports the strongest level per category in
        # highestSensitiveLevel / highestResistanceLevel; treatments[] carries
        # per-drug entries whose drugs[] are objects ({drugName, ncitCode}).
        levels = [res.get(k) for k in TREATMENT_KEYS if res.get(k)]
        df.at[idx, "oncokb_level"] = ";".join(levels)
        treatments, seen = [], set()
        for t in (res.get("treatments") or []):
            drugs = t.get("drugs") or []
            names = ";".join(d.get("drugName", "") for d in drugs
                             if isinstance(d, dict)) if isinstance(drugs, list) \
                else str(drugs)
            lvl = t.get("level", "")
            tag = f"{names}[{lvl}]"
            if (names or lvl) and tag not in seen:
                seen.add(tag)
                treatments.append(tag)
        df.at[idx, "oncokb_treatment"] = ";".join(treatments)
        if levels or treatments or oncogenic not in ("", "Unknown"):
            n_hit += 1

    df.to_csv(args.out, sep="\t", index=False)
    sys.stderr.write(f"[clinical_oncokb] enriched {len(queries)} variants "
                     f"({n_hit} with OncoKB content) -> {args.out}\n")


if __name__ == "__main__":
    main()
