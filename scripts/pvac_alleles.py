#!/usr/bin/env python3
"""Build the pVACseq allele list from the SpecHLA typing table.

Class I (MHCflurry):
  - read the hla_parse.py long TSV (2-field "HLA-A*02:01" names)
  - intersect with the predictor's supported set (mhcflurry-predict
    --list-supported-alleles) so pvacseq never dies on a rare typed allele.

Class II (--class-ii-alleles; MHCnuggetsII + MixMHC2pred):
  - the SAME rows carry class-II loci (DPA1/DPB1/DQA1/DQB1/DRB1/...) as
    2-field "HLA-DPA1*02:02" names. pVACtools' combine_class_ii_alleles()
    pairs alpha/beta BARE chains into heterodimers, so the HLA- prefix is
    stripped for those loci and the bare chains are appended verbatim.
  - individual chains are deliberately NOT filtered against
    MHCII.all_valid_allele_names(): a bare chain (e.g. DPA1*02:02) is a
    valid heterodimer COMPONENT but not itself a valid class-II allele, so
    filtering would delete the very input combine_class_ii_alleles()
    consumes. pvacseq prints a benign "not valid. Skipping." per chain and
    predicts on the heterodimers it forms.
  - The flag is OFF by default so the pVACfuse rules (which share this
    script but run class-I only) keep a class-I-only allele file.

The --min-alleles gate applies to the CLASS-I count only: a collapsed
class-I typing is a QC failure; class-II is additive and never gates the run.

Output: one comma-joined list = class-I MHCflurry alleles (+ bare class-II
chains when --class-ii-alleles) — exactly what `pvacseq run` consumes.

Stdlib only (class-I discovery is via the pvac/mhcflurry env CLI).
"""
import argparse
import csv
import subprocess
import sys

# Same alpha/beta chain families pvactools.lib.prediction_class_utils
# .combine_class_ii_alleles() uses to build heterodimers.
CLASS_II_ALPHA = ["DMA", "DOA", "DPA1", "DQA1", "DQA2", "DRA"]
CLASS_II_BETA = ["DMB", "DOB", "DPB1", "DQB1", "DQB2",
                 "DRB1", "DRB2", "DRB3", "DRB4", "DRB5"]


def strip_hla(name):
    return name[4:] if name.startswith("HLA-") else name


def is_class_ii(bare):
    return any(bare.startswith(p) for p in CLASS_II_ALPHA + CLASS_II_BETA)


def mhcflurry_supported():
    try:
        out = subprocess.run(
            ["mhcflurry-predict", "--list-supported-alleles"],
            capture_output=True, text=True, check=True, timeout=300)
        return {ln.strip() for ln in out.stdout.splitlines() if ln.strip()}
    except (OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) \
            as exc:
        sys.exit(f"[pvac_alleles] cannot enumerate MHCflurry supported "
                 f"alleles: {exc}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alleles-tsv", required=True)
    ap.add_argument("--min-alleles", type=int, default=2)
    ap.add_argument("--out", required=True)
    ap.add_argument("--class-ii-alleles", action="store_true",
                    help="append bare class-II chains (HLA- stripped) for "
                         "pVACseq's MHCnuggetsII/MixMHC2pred class-II "
                         "pipeline; off for the class-I-only pVACfuse rules")
    args = ap.parse_args()

    typed = set()
    with open(args.alleles_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in ("allele_1", "allele_2"):
                if r.get(k, "").strip():
                    typed.add(r[k].strip())

    class_i_typed = {a for a in typed if not is_class_ii(strip_hla(a))}
    class_ii_bare = sorted({strip_hla(a) for a in typed
                            if is_class_ii(strip_hla(a))})

    supported = mhcflurry_supported()
    usable = sorted(class_i_typed & supported)
    unsupported = sorted(class_i_typed - supported)
    if unsupported:
        sys.stderr.write(f"[pvac_alleles] class-I typed but not supported by "
                         f"MHCflurry ({len(unsupported)}): "
                         f"{', '.join(unsupported)}\n")
    if len(usable) < args.min_alleles:
        # Escape hatch for genuine single-allele expression (e.g. HLA-LOH):
        # pass --min-alleles 1 explicitly after reviewing the typing evidence;
        # default stays strict so a collapsed typing is a loud QC failure.
        sys.exit(f"[pvac_alleles] only {len(usable)} class-I typed allele(s) "
                 f"usable (< --min-alleles {args.min_alleles}) — treat as "
                 f"HLA-typing QC failure, not an empty result (override with "
                 f"--min-alleles 1 only after reviewing LOH evidence)")

    alleles = usable + (class_ii_bare if args.class_ii_alleles else [])
    with open(args.out, "w") as fh:
        fh.write(",".join(alleles) + "\n")
    sys.stderr.write(
        f"[pvac_alleles] class-I usable {len(usable)}"
        f"{' (' + ', '.join(usable) + ')' if usable else ''}"
        f"; class-II chains {'appended ' + str(len(class_ii_bare)) if args.class_ii_alleles else 'skipped (class-I only)'}"
        f"{' (' + ', '.join(class_ii_bare) + ')' if args.class_ii_alleles and class_ii_bare else ''}"
        f" -> {args.out}\n")


if __name__ == "__main__":
    main()
