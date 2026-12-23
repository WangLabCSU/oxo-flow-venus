#!/usr/bin/env bash
# Host-side knowledgebase preparation for the venus clinical module.
#
# Downloads the LATEST CIViC monthly dump (variant/evidence/assertion TSVs)
# and the ClinVar weekly GRCh38 VCF into refdata/clinical_kb/
# (override with CLINICAL_KB_DIR). Not a pipeline rule: KB refreshes are
# deliberate host operations so rule fingerprints stay stable. After running,
# update the KB paths/tag in venus.oxoflow [config] and docs/refdata.md.
#
# CIViC release file names are discovered via the public GraphQL API
# (dataReleases { name variantTsv { path } ... }); ClinVar comes from the NCBI
# FTP. Re-running is idempotent (skips complete files).
set -euo pipefail

KB_DIR="${CLINICAL_KB_DIR:-refdata/clinical_kb}"
API="https://civicdb.org/api/graphql"
CLINVAR_BASE="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38"

print_config() {
  echo "[prepare_clinical_kb] done. Contents of $KB_DIR:"
  ls -la "$KB_DIR"
  echo
  echo "Update venus.oxoflow [config]:"
  echo "  clinical_kb_tag = \"CIViC_$TAG\""
  echo "  civic_variant_tsv   = \"$KB_DIR/${TAG}-VariantSummaries.tsv\""
  echo "  civic_evidence_tsv  = \"$KB_DIR/${TAG}-AcceptedClinicalEvidenceSummaries.tsv\""
  echo "  civic_assertion_tsv = \"$KB_DIR/${TAG}-AcceptedAssertionSummaries.tsv\""
  echo "  clinvar_vcf         = \"$KB_DIR/clinvar.chr.vcf.gz\""
}

mkdir -p "$KB_DIR"
# Canonicalize before cd: print_config and CIVIC_TAG_FILE are used from
# inside $KB_DIR, so a relative default would otherwise be resolved twice.
KB_DIR="$(cd "$KB_DIR" && pwd)"
cd "$KB_DIR"
TAG=""
CHR_MAP=""
cleanup() { [ -z "${CHR_MAP:-}" ] || rm -f "$CHR_MAP"; }
trap cleanup EXIT

# Fast path: everything already deployed for the CURRENT tag — skip discovery
# and downloads entirely (also makes offline re-runs and cron no-ops safe).
CIVIC_TAG_FILE="$KB_DIR/.civic_tag"
if [ -s "$CIVIC_TAG_FILE" ] && grep -q . "$CIVIC_TAG_FILE"; then
  EXISTING_TAG=$(cat "$CIVIC_TAG_FILE")
  # Both tabix indexes are part of "complete": the workflow consumes
  # {config.clinvar_vcf}.tbi (rules/clinical.oxoflow clinical_kb_prep /
  # clinical_snv_annotate), and bcftools region queries on clinvar.vcf.gz
  # need its own .tbi. A present .vcf.gz without its index previously passed
  # the fast path and failed later inside bcftools.
  if [ -s "${EXISTING_TAG}-VariantSummaries.tsv" ] \
     && [ -s "${EXISTING_TAG}-AcceptedClinicalEvidenceSummaries.tsv" ] \
     && [ -s "${EXISTING_TAG}-AcceptedAssertionSummaries.tsv" ] \
     && [ -s clinvar.vcf.gz ] && [ -s clinvar.vcf.gz.tbi ] \
     && [ -s clinvar.chr.vcf.gz ] && [ -s clinvar.chr.vcf.gz.tbi ]; then
    TAG="$EXISTING_TAG"
    echo "[prepare_clinical_kb] KB already complete for tag $TAG — nothing to do"
    print_config
    exit 0
  fi
fi

echo "[prepare_clinical_kb] discovering latest CIViC monthly release..."
CIVIC_JSON=$(curl -fsSL --retry 3 "$API" -H 'Content-Type: application/json' \
  -d '{"query":"{ dataReleases { name variantTsv { path } acceptedEvidenceTsv { path } acceptedAssertionTsv { path } } }"}')
# dataReleases[0] is nightly; pick the first non-nightly (most recent monthly).
# Feed the API response on stdin to `python3 -c` (the heredoc form consumed
# stdin as the program, leaving json.load(sys.stdin) empty).
RELEASE=$(printf '%s' "$CIVIC_JSON" | python3 -c '
import json, sys
d = json.load(sys.stdin)
rel = [r for r in d["data"]["dataReleases"] if r["name"] != "nightly"][0]
print(rel["name"])
for k in ("variantTsv", "acceptedEvidenceTsv", "acceptedAssertionTsv"):
    print("https://civicdb.org" + rel[k]["path"])
')
URLS=()
while IFS= read -r _line; do
  [ -n "$_line" ] && URLS+=("$_line")
done <<< "$RELEASE"
TAG="${URLS[0]:-}"
if [ -z "$TAG" ] || [ -z "${URLS[1]:-}" ] || [ -z "${URLS[2]:-}" ] || [ -z "${URLS[3]:-}" ]; then
  echo "error: unexpected CIViC release discovery output" >&2
  exit 1
fi
echo "[prepare_clinical_kb] CIViC release: $TAG"
i=0
for kind in variant evidence assertion; do
  i=$((i+1))
  url="${URLS[$i]}"
  fname="$(basename "$url")"
  if [ ! -s "$fname" ]; then
    echo "  downloading $fname"
    curl -fsSL --retry 3 -o "$fname" "$url"
  else
    echo "  present: $fname"
  fi
done

for f in clinvar.vcf.gz clinvar.vcf.gz.tbi; do
  if [ ! -s "$f" ]; then
    echo "[prepare_clinical_kb] downloading $f"
    curl -fsSL --retry 3 -o "$f" "$CLINVAR_BASE/$f"
  else
    echo "[prepare_clinical_kb] present: $f"
  fi
done

# Normalize ClinVar contigs to chr-prefixed names (NCBI ships "1"; the
# pipeline's GRCh38.d1.vd1 uses "chr1" — without this the bcftools join is
# silently empty). One-time rename + index into clinvar.chr.vcf.gz.
# Rebuild when the chr VCF OR its tabix index is missing (a deleted
# clinvar.chr.vcf.gz.tbi otherwise left the KB unusable for bcftools).
if [ ! -s clinvar.chr.vcf.gz ] || [ ! -s clinvar.chr.vcf.gz.tbi ]; then
  if [ -s clinvar.chr.vcf.gz ]; then
    echo "[prepare_clinical_kb] clinvar.chr.vcf.gz present without index — rebuilding clinvar.chr.vcf.gz.tbi"
  else
    echo "[prepare_clinical_kb] renaming ClinVar contigs to chr-prefix..."
  fi
  CHR_MAP="$(mktemp "${TMPDIR:-/tmp}/clinvar_chr_map.XXXXXX")"
  printf '1 chr1\n2 chr2\n3 chr3\n4 chr4\n5 chr5\n6 chr6\n7 chr7\n8 chr8\n9 chr9\n10 chr10\n11 chr11\n12 chr12\n13 chr13\n14 chr14\n15 chr15\n16 chr16\n17 chr17\n18 chr18\n19 chr19\n20 chr20\n21 chr21\n22 chr22\nX chrX\nY chrY\nMT chrM\n' > "$CHR_MAP"
  bcftools annotate --rename-chrs "$CHR_MAP" clinvar.vcf.gz -Oz -o clinvar.chr.vcf.gz
  bcftools index -f -t clinvar.chr.vcf.gz
fi

# Record which CIViC tag this directory is complete for (fast-path key).
echo -n "$TAG" > "$CIVIC_TAG_FILE"
print_config

