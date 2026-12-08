#!/usr/bin/env bash
# One-time arcasHLA IMGT reference bring-up (venus#31 P1 item 3).
#
# WHY THIS EXISTS
# arcasHLA 0.6.0 (bioconda hdfd78af_2, verified from the actual package) does
# NOT ship its dat/ reference; `arcasHLA reference` populates
#   <share>/dat/IMGTHLA          (git clone of https://github.com/ANHIG/IMGTHLA)
#   <share>/dat/ref/hla.fasta    + hla.idx + hla.p.json + hla.convert.json
#   <share>/dat/ref/hla_partial.{fasta,idx,p.json}
# where <share> is the installed Python package dir, NOT the pixi prefix:
#   <env-prefix>/share/arcas-hla-<version>/
# reference.py derives rootDir from its own __file__ :
#   rootDir = dirname(realpath(__file__)) + '/../'   ->  <share>/
# and every dat path is prefixed with rootDir (verified in the 0.6.0 package,
# reference.py lines 57-71). So the reference build mutates the pixi env
# directory and must run ONCE per machine, after `pixi install` of envs/arcas,
# BEFORE the hla_type_rna rule runs. It is an ops step, not a rule step: a rule
# cannot depend on its own environment's state.
#
# USAGE (on lab-wsx-in, inside a checked-out venus workdir)
#   cd <workdir> && pixi run --environment arcas bash scripts/prepare_arcas_ref.sh [IMGT_VERSION]
#
# ARGUMENT
#   IMGT_VERSION  arcasHLA `reference --version` name, e.g. 3.46.0 (default).
#                 Must be a name in arcasHLA's shipped parameters.json versions
#                 map (3.10.0..3.46.0; verified map in the 0.6.0 package).
#                 Newer-than-map IMGT releases need `--commit <hash>` instead —
#                 edit DEFAULT below only after checking the map.
#
# NOTES
#   - IMGT hla.dat is stored with Git LFS for versions >= 3.35.0; the arcas
#     env pulls in git + git-lfs for exactly this step (verified dep list).
#   - Idempotent: if dat/ref is already complete this script verifies and exits
#     WITHOUT re-running `arcasHLA reference` (whose --version path does a
#     `git -C IMGTHLA checkout -f <hash>` that fails on a .git-less checkout).
#     Pass REBUILD=1 to force a full rebuild from a fresh clone.
set -euo pipefail

DEFAULT_VERSION="3.46.0"
VERSION="${1:-$DEFAULT_VERSION}"

command -v arcasHLA >/dev/null 2>&1 || {
  echo "[prepare_arcas_ref] arcasHLA not on PATH — run inside the arcas env" >&2
  exit 1
}

# The dat/ lives under <env-prefix>/share/arcas-hla-<version>/, the dir the
# installed Python package was written to — NOT <env-prefix>/dat. Resolve it by
# globbing the share dir; ARCASHLA_ROOT_DIR overrides for exotic layouts.
ARCASHLA_PREFIX="$(realpath "$(dirname "$(command -v arcasHLA)")/..")"
if [ -n "${ARCASHLA_ROOT_DIR:-}" ]; then
  ARCASHLA_ROOT="${ARCASHLA_ROOT_DIR}"
else
  ARCASHLA_ROOT="$(realpath "$ARCASHLA_PREFIX"/share/arcas-hla-*/ 2>/dev/null || true)"
fi
[ -n "$ARCASHLA_ROOT" ] && [ -d "$ARCASHLA_ROOT" ] || {
  echo "[prepare_arcas_ref] could not resolve arcas-hla share dir under ${ARCASHLA_PREFIX}/share (set ARCASHLA_ROOT_DIR)" >&2
  exit 1
}
DAT_DIR="${ARCASHLA_ROOT}/dat"
echo "[prepare_arcas_ref] env prefix : ${ARCASHLA_PREFIX}"
echo "[prepare_arcas_ref] share root : ${ARCASHLA_ROOT}"
echo "[prepare_arcas_ref] dat dir    : ${DAT_DIR}"
echo "[prepare_arcas_ref] version    : ${VERSION}"

if [ "${REBUILD:-0}" = "1" ] && [ -d "${DAT_DIR}/IMGTHLA" ]; then
  echo "[prepare_arcas_ref] REBUILD=1 — removing existing IMGTHLA checkout"
  rm -rf "${DAT_DIR}/IMGTHLA"
fi

# Idempotent clone stage (arcasHLA reference re-runs cleanly; git-lfs pull is
# handled inside its check_ref()/build path for >=3.35.0 versions).
if [ ! -d "${DAT_DIR}/IMGTHLA" ]; then
  echo "[prepare_arcas_ref] cloning ANHIG/IMGTHLA (git-lfs enabled)"
  mkdir -p "${DAT_DIR}"
  git clone https://github.com/ANHIG/IMGTHLA.git "${DAT_DIR}/IMGTHLA"
  # Install the LFS hooks INSIDE the fresh clone. Running `git lfs install
  # --local` from the script's own cwd (inside the venus repo) would instead
  # pollute the venus .git/hooks and break its pushes — do it with -C.
  git -C "${DAT_DIR}/IMGTHLA" lfs install --local >/dev/null 2>&1 || true
fi

# Skip the (slow, and git-checkout-dependent) arcasHLA build when dat/ref is
# already complete. REBUILD=1 forces the build path regardless.
ref_complete() {
  for f in "${DAT_DIR}/ref/hla.p.json" "${DAT_DIR}/ref/hla.idx" \
           "${DAT_DIR}/ref/hla.fasta" "${DAT_DIR}/ref/hla_partial.idx"; do
    [ -s "$f" ] || return 1
  done
}

if [ "${REBUILD:-0}" != "1" ] && ref_complete; then
  echo "[prepare_arcas_ref] dat/ref already complete — nothing to do"
else
  echo "[prepare_arcas_ref] building dat/ref via arcasHLA reference --version ${VERSION}"
  if [ "${REBUILD:-0}" = "1" ]; then
    arcasHLA reference --rebuild --version "${VERSION}"
  else
    arcasHLA reference --version "${VERSION}"
  fi
fi

# Post-condition checks: the files genotype.py actually reads (hla.fasta, NOT
# hla.fa — the 0.6.0 reference.py writes hla.fasta).
for f in "${DAT_DIR}/ref/hla.p.json" "${DAT_DIR}/ref/hla.idx" \
         "${DAT_DIR}/ref/hla.fasta" "${DAT_DIR}/ref/hla_partial.idx"; do
  [ -s "$f" ] || { echo "[prepare_arcas_ref] MISSING: $f" >&2; exit 1; }
done

echo "[prepare_arcas_ref] OK — dat/ref built for IMGT ${VERSION}"
