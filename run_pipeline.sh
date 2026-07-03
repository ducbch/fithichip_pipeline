#!/usr/bin/env bash
# run_pipeline.sh — Main entry point for the HiChIP FitHiChIP pipeline
#
# Usage:
#   bash run_pipeline.sh <config.conf>
#
# Steps:
#   1. Prepare input (convert .hic → .cool, merge replicates)
#   2. Prepare peaks (merge ChIP-seq peaks or set HiChIP-inferred mode)
#   3. Run FitHiChIP
#   4. Build genome annotation BEDs (cached per genome)
#   5. Annotate loops → final promoter-interaction table

# ── Activate conda environment ────────────────────────────────────────
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${CONDA_SH:-}" ]]; then
    source "${CONDA_SH}"
elif command -v conda &>/dev/null; then
    eval "$(conda shell.bash hook)"
else
    echo "ERROR: conda not found. Set CONDA_SH to your conda.sh path."
    echo "  e.g., CONDA_SH=/path/to/conda/etc/profile.d/conda.sh bash $0 $*"
    exit 1
fi
conda activate "${SCRIPT_DIR}/hichip-pipeline"

set -euo pipefail

# ── Parse arguments ───────────────────────────────────────────────────
if [[ $# -ne 1 ]]; then
    echo "Usage: $0 <config.conf>"
    echo "  See config.example.conf for format"
    exit 1
fi

CONFIG_FILE="$1"
if [[ ! -f "${CONFIG_FILE}" ]]; then
    echo "ERROR: Config file not found: ${CONFIG_FILE}"
    exit 1
fi

# ── Load config ───────────────────────────────────────────────────────
source "${CONFIG_FILE}"

# ── Resolve pipeline directory ────────────────────────────────────────
export PIPELINE_DIR="${SCRIPT_DIR}"
SCRIPTS="${PIPELINE_DIR}/scripts"

# ── Validate required variables ───────────────────────────────────────
for var in SAMPLE_NAME GENOME INPUT_TYPE INPUT_FILES PEAK_SOURCE OUTPUT_DIR; do
    if [[ -z "${!var:-}" ]]; then
        echo "ERROR: Required variable '${var}' is not set in config"
        exit 1
    fi
done

if [[ "${GENOME}" != "hg19" && "${GENOME}" != "hg38" ]]; then
    echo "ERROR: GENOME must be 'hg19' or 'hg38', got '${GENOME}'"
    exit 1
fi

if [[ "${INPUT_TYPE}" != "hic" && "${INPUT_TYPE}" != "cool" && "${INPUT_TYPE}" != "validpairs" ]]; then
    echo "ERROR: INPUT_TYPE must be 'hic', 'cool', or 'validpairs', got '${INPUT_TYPE}'"
    exit 1
fi

if [[ "${PEAK_SOURCE}" != "chipseq" && "${PEAK_SOURCE}" != "hichip_inferred" ]]; then
    echo "ERROR: PEAK_SOURCE must be 'chipseq' or 'hichip_inferred', got '${PEAK_SOURCE}'"
    exit 1
fi

# ── Set defaults for optional variables ───────────────────────────────
MERGE_REPLICATES="${MERGE_REPLICATES:-false}"
PEAK_FILES="${PEAK_FILES:-}"
PEAK_MERGE_STRATEGY="${PEAK_MERGE_STRATEGY:-reproducible}"
BINSIZE="${BINSIZE:-5000}"
LOW_DIST="${LOW_DIST:-10000}"
UPP_DIST="${UPP_DIST:-3000000}"
QVALUE="${QVALUE:-0.1}"
BACKGROUND="${BACKGROUND:-loose}"
INT_TYPE="${INT_TYPE:-3}"
BIAS_TYPE="${BIAS_TYPE:-1}"
MERGE_INT="${MERGE_INT:-1}"
TSS_WINDOW="${TSS_WINDOW:-2500}"
FITHICHIP_DIR="${FITHICHIP_DIR:-}"
READ_LENGTH="${READ_LENGTH:-75}"
HICPRO_DIR="${HICPRO_DIR:-}"

# ── Cross-validate config ─────────────────────────────────────────────
if [[ "${PEAK_SOURCE}" == "chipseq" && -z "${PEAK_FILES}" ]]; then
    echo "ERROR: PEAK_SOURCE=chipseq requires PEAK_FILES to be set"
    exit 1
fi

if [[ "${PEAK_SOURCE}" == "hichip_inferred" && "${INPUT_TYPE}" != "validpairs" && -z "${HICPRO_DIR}" ]]; then
    echo "ERROR: PEAK_SOURCE=hichip_inferred requires INPUT_TYPE=validpairs or HICPRO_DIR"
    exit 1
fi

# ── Create sample output directory ────────────────────────────────────
export SAMPLE_DIR="${OUTPUT_DIR}/${SAMPLE_NAME}"
mkdir -p "${SAMPLE_DIR}"

# ── Export all variables for subscripts ───────────────────────────────
export SAMPLE_NAME GENOME INPUT_TYPE INPUT_FILES MERGE_REPLICATES
export PEAK_SOURCE PEAK_FILES PEAK_MERGE_STRATEGY
export BINSIZE LOW_DIST UPP_DIST QVALUE BACKGROUND INT_TYPE BIAS_TYPE MERGE_INT
export TSS_WINDOW FITHICHIP_DIR READ_LENGTH HICPRO_DIR

echo "============================================================"
echo "HiChIP Pipeline"
echo "============================================================"
echo "  Sample:     ${SAMPLE_NAME}"
echo "  Genome:     ${GENOME}"
echo "  Input:      ${INPUT_TYPE}"
echo "  Peaks:      ${PEAK_SOURCE}"
echo "  Output:     ${SAMPLE_DIR}"
echo "  Resolution: ${BINSIZE}bp"
echo "  Background: ${BACKGROUND}"
echo "============================================================"
echo ""

# ── Step 1: Prepare input ─────────────────────────────────────────────
bash "${SCRIPTS}/01_prepare_input.sh"
echo ""

# ── Step 2: Prepare peaks ─────────────────────────────────────────────
bash "${SCRIPTS}/02_prepare_peaks.sh"
echo ""

# ── Step 3: Run FitHiChIP ─────────────────────────────────────────────
bash "${SCRIPTS}/03_run_fithichip.sh"
echo ""

# ── Step 4: Build annotation (cached per genome) ─────────────────────
echo "=== Step 4: Build annotation ==="
python3 "${SCRIPTS}/04_build_annotation.py" "${GENOME}" "${TSS_WINDOW}" "${PIPELINE_DIR}"
echo ""

# ── Step 5: Annotate loops → final table ──────────────────────────────
echo "=== Step 5: Annotate loops ==="
python3 "${SCRIPTS}/05_annotate_loops.py" "${GENOME}" "${TSS_WINDOW}" "${PIPELINE_DIR}" "${SAMPLE_DIR}" "${SAMPLE_NAME}"
echo ""

echo "============================================================"
echo "Pipeline complete!"
echo "  Final table: ${SAMPLE_DIR}/final_table/${SAMPLE_NAME}_promoter_HiChIP_interactions.tsv"
echo "============================================================"
