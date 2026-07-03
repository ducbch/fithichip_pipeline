#!/usr/bin/env bash
# 03_run_fithichip.sh — Generate FitHiChIP config and run FitHiChIP
#
# Required env vars: SAMPLE_DIR, PIPELINE_DIR, GENOME, BINSIZE, LOW_DIST,
#   UPP_DIST, QVALUE, BACKGROUND, INT_TYPE, BIAS_TYPE, MERGE_INT, FITHICHIP_DIR

set -euo pipefail

echo "=== Step 3: Run FitHiChIP ==="

# ── Resolve FitHiChIP installation ────────────────────────────────────
if [[ -z "${FITHICHIP_DIR}" ]]; then
    FITHICHIP_DIR="${PIPELINE_DIR}/hichip-pipeline/share/FitHiChIP"
fi

if [[ ! -f "${FITHICHIP_DIR}/FitHiChIP_HiCPro.sh" ]]; then
    echo "ERROR: FitHiChIP not found at ${FITHICHIP_DIR}"
    echo "  Expected: ${FITHICHIP_DIR}/FitHiChIP_HiCPro.sh"
    echo "  Install the conda environment first (see README.md)"
    exit 1
fi

# ── Read input paths from previous steps ──────────────────────────────
source "${SAMPLE_DIR}/input/input_paths.conf"

# ── Determine contact matrix input ────────────────────────────────────
# Prefer COOL > HIC (ValidPairs are converted to .cool in step 1)
COOL_VAL=""
VP_VAL=""
HIC_VAL=""
if [[ -n "${COOL_FILE:-}" ]]; then
    COOL_VAL="${COOL_FILE}"
elif [[ -n "${HIC_FILE:-}" ]]; then
    HIC_VAL="${HIC_FILE}"
else
    echo "ERROR: No COOL_FILE or HIC_FILE found in input_paths.conf"
    exit 1
fi

# ── Resolve peak file ────────────────────────────────────────────────
PEAK_VAL="${PEAK_FILE:-}"

# ── Map background to UseP2PBackgrnd ─────────────────────────────────
if [[ "${BACKGROUND}" == "loose" ]]; then
    USE_P2P=0
elif [[ "${BACKGROUND}" == "stringent" ]]; then
    USE_P2P=1
else
    echo "ERROR: BACKGROUND must be 'loose' or 'stringent', got '${BACKGROUND}'"
    exit 1
fi

# ── Chromosome sizes ─────────────────────────────────────────────────
CHROM_SIZES="${PIPELINE_DIR}/reference/${GENOME}/${GENOME}.canonical.chrom.sizes"
if [[ ! -f "${CHROM_SIZES}" ]]; then
    echo "ERROR: Chrom sizes not found: ${CHROM_SIZES}"
    echo "  Run scripts/00_setup_reference.sh first"
    exit 1
fi

# ── Generate FitHiChIP config from template ───────────────────────────
FITHICHIP_OUTDIR="${SAMPLE_DIR}/fithichip"
mkdir -p "${FITHICHIP_OUTDIR}"
CONFIG_FILE="${FITHICHIP_OUTDIR}/fithichip_config.txt"

sed \
    -e "s|__VALIDPAIRS__|${VP_VAL}|g" \
    -e "s|__COOL__|${COOL_VAL}|g" \
    -e "s|__HIC__|${HIC_VAL}|g" \
    -e "s|__PEAKFILE__|${PEAK_VAL}|g" \
    -e "s|__CHROMSIZES__|${CHROM_SIZES}|g" \
    -e "s|__OUTDIR__|${FITHICHIP_OUTDIR}|g" \
    -e "s|__BINSIZE__|${BINSIZE}|g" \
    -e "s|__LOWDIST__|${LOW_DIST}|g" \
    -e "s|__UPPDIST__|${UPP_DIST}|g" \
    -e "s|__QVALUE__|${QVALUE}|g" \
    -e "s|__USEP2PBACKGRND__|${USE_P2P}|g" \
    -e "s|__INTTYPE__|${INT_TYPE}|g" \
    -e "s|__BIASTYPE__|${BIAS_TYPE}|g" \
    -e "s|__MERGEINT__|${MERGE_INT}|g" \
    "${PIPELINE_DIR}/templates/fithichip_config.template" > "${CONFIG_FILE}"

echo "  Generated config: ${CONFIG_FILE}"
echo "  Contact input: ${HIC_VAL}${COOL_VAL}${VP_VAL}"
echo "  Peak file: ${PEAK_VAL:-'(HiChIP-inferred)'}"
echo "  Background: ${BACKGROUND} (UseP2PBackgrnd=${USE_P2P})"

# ── Run FitHiChIP ─────────────────────────────────────────────────────
echo "  Running FitHiChIP..."
bash "${FITHICHIP_DIR}/FitHiChIP_HiCPro.sh" -C "${CONFIG_FILE}"

echo "  FitHiChIP complete"
echo "  Output: ${FITHICHIP_OUTDIR}"
