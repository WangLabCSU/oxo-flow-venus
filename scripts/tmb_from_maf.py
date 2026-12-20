#!/usr/bin/env python3
"""Per-sample TMB from one or more MAF files, with two clearly separated
denominators:

- tmb_mut_per_mb = coding non-silent mutations / coding Mb. This is the
  clinically comparable TMB (the FDA >=13 mut/Mb label and legacy >=10
  context are defined on coding territory). When --gtf is supplied, coding
  Mb is the union of GTF CDS intervals (intersected with --target-bed for
  WES/panel), never the entire capture size. --coding-mb remains a fallback
  for callers without a GTF; a target BED without a GTF is rejected because
  capture size is not coding territory.
- all_somatic_mut_per_mb = all PASS mutations / target Mb. WGS research
  convention. --target-mb defaults to 3000 (approx. callable WGS); with
  --target-bed the Mb is computed from the merged BED intervals, which is
  the honest denominator for WES.
- A header-only (zero-variant) MAF is valid: pass --samples ID[,ID...] (the
  rule passes --samples {experiment}) so the known sample gets an explicit
  zero-call row (0.000 TMB) instead of a header-only TMB table. Missing or
  malformed MAF/BED/GTF files fail loudly; empty BED/GTF (zero denominator)
  is never reported as 0.000.

Counting rules: 'count' = unique (Chromosome, Start_Position, End_Position,
Reference_Allele, Tumor_Seq_Allele2); 'coding' keeps only rows whose
Variant_Classification is in the non-silent coding class set. # comment lines
and version banners are skipped.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict

CODING_CLASSES = {
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "In_Frame_Ins",
    "In_Frame_Del",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation",
}

COLUMNS = [
    "sample",
    "total_pass_variants",
    "coding_non_silent",
    "snps",
    "indels",
    "coding_mb",
    "target_mb",
    "tmb_mut_per_mb",
    "all_somatic_mut_per_mb",
]


def _open_text(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _merge_per_chrom(per_chrom: dict[str, list[tuple[int, int]]]) -> dict[str, list[tuple[int, int]]]:
    """Merge overlapping/touching half-open intervals per chromosome."""
    merged: dict[str, list[tuple[int, int]]] = {}
    for chrom, ivs in per_chrom.items():
        ivs = sorted(ivs)
        out = []
        cur_s, cur_e = ivs[0]
        for s, e in ivs[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                out.append((cur_s, cur_e))
                cur_s, cur_e = s, e
        out.append((cur_s, cur_e))
        merged[chrom] = out
    return merged


def read_bed_intervals(bed_path: str) -> tuple[dict[str, list[tuple[int, int]]], int]:
    """Read BED and return (merged intervals by chrom, raw bases).

    Fails loudly on a missing/empty/malformed BED or zero total territory;
    a zero target denominator must never silently produce 0.000 TMB."""
    per_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    total_bases = 0
    with _open_text(bed_path) as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                raise SystemExit(f"[tmb] malformed BED line {ln} in {bed_path}: {line!r}")
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                raise SystemExit(f"[tmb] non-integer BED coordinates at line {ln} in {bed_path}")
            if end > start:
                per_chrom[f[0]].append((start, end))
                total_bases += end - start
    if not per_chrom or total_bases <= 0:
        raise SystemExit(f"[tmb] target BED {bed_path} has no positive-length intervals")
    return _merge_per_chrom(per_chrom), total_bases


def merge_bed(bed_path: str) -> tuple[int, int]:
    """Sum merged BED interval bases.

    Returns (merged_bases, original_bases). Overlapping/touching intervals
    are merged per chromosome so the reported Mb is not inflated.
    """
    merged, total_bases = read_bed_intervals(bed_path)
    merged_bases = sum(e - s for ivs in merged.values() for s, e in ivs)
    return merged_bases, total_bases


def read_gtf_cds(gtf_path: str) -> dict[str, list[tuple[int, int]]]:
    """Union of GTF CDS intervals, converted to BED 0-based half-open."""
    per_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with _open_text(gtf_path) as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] != "CDS":
                continue
            try:
                start, end = int(f[3]) - 1, int(f[4])
            except ValueError:
                raise SystemExit(f"[tmb] malformed GTF CDS line {ln} in {gtf_path}")
            if end > start:
                per_chrom[f[0]].append((start, end))
    if not per_chrom:
        raise SystemExit(f"[tmb] GTF {gtf_path} contains no CDS intervals")
    return _merge_per_chrom(per_chrom)


def intersect_bases(a: dict[str, list[tuple[int, int]]],
                    b: dict[str, list[tuple[int, int]]]) -> int:
    """Total bases covered by both merged interval maps."""
    total = 0
    for chrom, a_ivs in a.items():
        b_ivs = b.get(chrom)
        if not b_ivs:
            continue
        i = j = 0
        while i < len(a_ivs) and j < len(b_ivs):
            lo = max(a_ivs[i][0], b_ivs[j][0])
            hi = min(a_ivs[i][1], b_ivs[j][1])
            if hi > lo:
                total += hi - lo
            if a_ivs[i][1] < b_ivs[j][1]:
                i += 1
            else:
                j += 1
    return total


MAF_REQUIRED = ("Chromosome", "Start_Position", "End_Position",
                "Reference_Allele", "Tumor_Seq_Allele2",
                "Tumor_Sample_Barcode", "Variant_Type",
                "Variant_Classification")


def read_maf(path: str) -> list[dict[str, str]]:
    """Read a MAF; a missing/empty/malformed header fails loudly, while a
    valid header with zero body rows returns [] (valid zero-variant sample).
    Diagnostic row numbers are physical file line numbers (comments and blank
    lines are skipped for parsing but still counted)."""
    if not os.path.exists(path):
        raise SystemExit(f"[tmb] MAF does not exist: {path}")
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    with _open_text(path) as fh:
        for lineno, line in enumerate(fh, 1):
            if line.startswith("#") or not line.strip():
                continue
            if header is None:
                header = line.rstrip("\n").split("\t")
                missing = [c for c in MAF_REQUIRED if c not in header]
                if missing:
                    raise SystemExit(
                        f"[tmb] MAF {path} missing required columns {missing}")
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                raise SystemExit(
                    f"[tmb] malformed MAF row {lineno} in {path}: expected "
                    f"{len(header)} columns, got {len(f)}")
            rows.append(dict(zip(header, f)))
    if header is None:
        raise SystemExit(f"[tmb] MAF {path} has no header line (empty file)")
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mafs", nargs="+", required=True)
    ap.add_argument(
        "--target-bed",
        default="",
        help="capture/target interval BED; target Mb computed from merged intervals",
    )
    ap.add_argument(
        "--target-mb",
        type=float,
        default=3000.0,
        help="target territory Mb when no BED given (WGS default ~3000)",
    )
    ap.add_argument(
        "--coding-mb",
        type=float,
        default=34.0,
        help="fallback coding territory Mb when --gtf is not supplied",
    )
    ap.add_argument(
        "--gtf",
        default="",
        help="GENCODE GTF: derive coding Mb from union of CDS intervals "
             "(intersected with --target-bed when supplied)",
    )
    ap.add_argument(
        "--samples",
        nargs="+",
        default=[],
        help="known sample barcode(s); emit explicit zero-call rows for "
             "header-only MAFs and reject MAF rows from other samples",
    )
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    target_intervals = None
    target_mb = args.target_mb
    if args.target_bed:
        target_intervals, raw = read_bed_intervals(args.target_bed)
        merged = sum(e - s for ivs in target_intervals.values() for s, e in ivs)
        target_mb = merged / 1e6
        if raw != merged:
            print(
                f"[tmb] target BED: {raw} raw bases merged to {merged} "
                f"({target_mb:.2f} Mb)",
                file=sys.stderr,
            )
        else:
            print(f"[tmb] target BED: {merged} bases ({target_mb:.2f} Mb)",
                  file=sys.stderr)
        if target_mb <= 0:
            raise SystemExit("[tmb] target BED yielded zero territory")

    if args.gtf:
        cds = read_gtf_cds(args.gtf)
        cds_bases = sum(e - s for ivs in cds.values() for s, e in ivs)
        if target_intervals is not None:
            coding_bases = intersect_bases(cds, target_intervals)
            if coding_bases <= 0:
                raise SystemExit(
                    f"[tmb] GTF CDS has zero overlap with target BED "
                    f"{args.target_bed}; cannot compute coding TMB")
            coding_mb = coding_bases / 1e6
            print(f"[tmb] coding territory in capture: {coding_bases} bases "
                  f"({coding_mb:.2f} Mb); GTF CDS union total {cds_bases} bases",
                  file=sys.stderr)
        else:
            if cds_bases <= 0:
                raise SystemExit("[tmb] GTF CDS produced zero coding territory")
            coding_mb = cds_bases / 1e6
            print(f"[tmb] coding territory from GTF CDS union: {cds_bases} "
                  f"bases ({coding_mb:.2f} Mb)", file=sys.stderr)
    else:
        if target_intervals is not None:
            raise SystemExit(
                "[tmb] --target-bed requires --gtf to derive coding territory "
                "(capture size is not a coding denominator)")
        coding_mb = args.coding_mb
    if coding_mb <= 0:
        raise SystemExit("[tmb] coding territory must be > 0")
    if target_mb <= 0:
        raise SystemExit("[tmb] target territory must be > 0")

    known_samples = [s.strip() for s in args.samples if s.strip()]
    allowed = set(known_samples)
    per_sample: dict[str, dict] = {
        sample: {"total": 0, "coding": 0, "snps": 0, "indels": 0, "keys": set()}
        for sample in known_samples
    }

    def sample_state(name: str) -> dict:
        return per_sample.setdefault(name, {
            "total": 0, "coding": 0, "snps": 0, "indels": 0, "keys": set()})

    for path in args.mafs:
        for row in read_maf(path):
            sample = row.get("Tumor_Sample_Barcode", "").strip() or "UNKNOWN"
            if allowed and sample not in allowed:
                raise SystemExit(
                    f"[tmb] MAF {path} sample {sample!r} is not among "
                    f"--samples {sorted(allowed)}")
            key = (
                row.get("Chromosome", ""),
                row.get("Start_Position", ""),
                row.get("End_Position", ""),
                row.get("Reference_Allele", ""),
                row.get("Tumor_Seq_Allele2", ""),
            )
            s = sample_state(sample)
            if key in s["keys"]:
                continue
            s["keys"].add(key)
            s["total"] += 1
            vtype = row.get("Variant_Type", "")
            if vtype == "SNP":
                s["snps"] += 1
            elif vtype in ("INS", "DEL"):
                s["indels"] += 1
            vc = row.get("Variant_Classification", "")
            if vc in CODING_CLASSES:
                s["coding"] += 1

    if not per_sample:
        raise SystemExit(
            "[tmb] MAF input(s) contain zero variant rows and --samples was "
            "not supplied; pass --samples to emit an explicit zero-call row")

    with open(args.output, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        for sample in sorted(per_sample):
            s = per_sample[sample]
            tmb = s["coding"] / coding_mb
            tmb_all = s["total"] / target_mb
            w.writerow([
                sample,
                s["total"],
                s["coding"],
                s["snps"],
                s["indels"],
                f"{coding_mb:.2f}",
                f"{target_mb:.2f}",
                f"{tmb:.3f}",
                f"{tmb_all:.3f}",
            ])
    print(f"[tmb] wrote {len(per_sample)} samples -> {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
