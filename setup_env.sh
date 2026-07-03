#!/usr/bin/env bash
# setup_env.sh — Create conda environment and clone FitHiChIP
# Run once before first pipeline use.
#
# Usage: bash setup_env.sh

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ -n "${CONDA_SH:-}" ]]; then
    source "${CONDA_SH}"
elif command -v conda &>/dev/null; then
    eval "$(conda shell.bash hook)"
else
    echo "ERROR: conda not found. Set CONDA_SH to your conda.sh path."
    echo "  e.g., CONDA_SH=/path/to/conda/etc/profile.d/conda.sh bash $0"
    exit 1
fi

set -euo pipefail

ENV_PREFIX="${PIPELINE_DIR}/hichip-pipeline"

# ── Create conda environment ─────────────────────────────────────────
if [[ -d "${ENV_PREFIX}" ]]; then
    echo "Conda env already exists at ${ENV_PREFIX}"
    echo "  To recreate: rm -rf ${ENV_PREFIX} && bash $0"
else
    echo "Creating conda environment at ${ENV_PREFIX}..."
    conda env create --prefix "${ENV_PREFIX}" --file "${PIPELINE_DIR}/environment.yml"
    echo "Conda environment created."
fi

# ── Clone FitHiChIP ──────────────────────────────────────────────────
FITHICHIP_DIR="${ENV_PREFIX}/share/FitHiChIP"
if [[ -d "${FITHICHIP_DIR}" ]]; then
    echo "FitHiChIP already installed at ${FITHICHIP_DIR}"
else
    echo "Cloning FitHiChIP into conda env..."
    git clone https://github.com/ay-lab/FitHiChIP.git "${FITHICHIP_DIR}"
    cd "${FITHICHIP_DIR}" && git checkout 0ea1ac2 && cd -
    chmod +x "${FITHICHIP_DIR}/FitHiChIP_HiCPro.sh"
    echo "FitHiChIP installed."
fi

echo ""
echo "Setup complete."
echo "  Activate with: conda activate ${ENV_PREFIX}"
echo "  FitHiChIP at:  ${FITHICHIP_DIR}"
