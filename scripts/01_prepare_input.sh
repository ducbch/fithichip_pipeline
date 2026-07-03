#!/usr/bin/env bash
# 01_prepare_input.sh — Prepare contact matrix input for FitHiChIP
# Handles: .hic (pass-through), .cool (pass-through/merge), validpairs (pass-through/merge)
#
# Required env vars: INPUT_TYPE, INPUT_FILES, MERGE_REPLICATES, BINSIZE, SAMPLE_DIR

set -euo pipefail

INPUT_DIR="${SAMPLE_DIR}/input"
mkdir -p "${INPUT_DIR}"

IFS=' ' read -ra FILES <<< "${INPUT_FILES}"
NUM_FILES=${#FILES[@]}

echo "=== Step 1: Prepare input ==="
echo "  Input type: ${INPUT_TYPE}"
echo "  Files: ${NUM_FILES}"
echo "  Merge replicates: ${MERGE_REPLICATES}"

if [[ "${INPUT_TYPE}" == "hic" ]]; then
    if [[ ${NUM_FILES} -eq 1 && "${MERGE_REPLICATES}" != "true" ]]; then
        # Single .hic — pass directly to FitHiChIP
        echo "HIC_FILE=${FILES[0]}" > "${INPUT_DIR}/input_paths.conf"
        echo "  HIC file ready: ${FILES[0]}"
    else
        # Convert .hic → .cool, then merge
        COOL_FILES=()
        for i in "${!FILES[@]}"; do
            hic_file="${FILES[$i]}"
            mcool="${INPUT_DIR}/rep$((i+1)).mcool"
            cool="${INPUT_DIR}/rep$((i+1))_${BINSIZE}.cool"
            if [[ ! -f "${cool}" ]]; then
                echo "  Converting $(basename "${hic_file}") → mcool"
                hic2cool convert "${hic_file}" "${mcool}" -p 1
                echo "  Extracting ${BINSIZE}bp resolution"
                cooler cp "${mcool}::resolutions/${BINSIZE}" "${cool}"
            else
                echo "  ${cool} already exists, skipping"
            fi
            COOL_FILES+=("${cool}")
        done
        MERGED_COOL="${INPUT_DIR}/merged_${BINSIZE}.cool"
        if [[ ! -f "${MERGED_COOL}" ]]; then
            echo "  Merging ${#COOL_FILES[@]} cool files at ${BINSIZE}bp"
            cooler merge "${MERGED_COOL}" "${COOL_FILES[@]}"
        fi
        echo "COOL_FILE=${MERGED_COOL}" > "${INPUT_DIR}/input_paths.conf"
        echo "  Merged cool ready"
    fi

elif [[ "${INPUT_TYPE}" == "cool" ]]; then
    COOL_FILES=("${FILES[@]}")
    if [[ "${MERGE_REPLICATES}" == "true" && ${#COOL_FILES[@]} -gt 1 ]]; then
        MERGED_COOL="${INPUT_DIR}/merged_${BINSIZE}.cool"
        if [[ ! -f "${MERGED_COOL}" ]]; then
            echo "  Merging ${#COOL_FILES[@]} cool files at ${BINSIZE}bp resolution"
            cooler merge "${MERGED_COOL}" "${COOL_FILES[@]}"
        fi
        echo "COOL_FILE=${MERGED_COOL}" > "${INPUT_DIR}/input_paths.conf"
    else
        if [[ ${#COOL_FILES[@]} -gt 1 ]]; then
            echo "  WARNING: ${#COOL_FILES[@]} cool files provided but MERGE_REPLICATES=false. Using first file only."
        fi
        echo "COOL_FILE=${COOL_FILES[0]}" > "${INPUT_DIR}/input_paths.conf"
    fi
    echo "  Cool file ready"

elif [[ "${INPUT_TYPE}" == "validpairs" ]]; then
    # Determine the final validpairs file (merge if needed)
    if [[ "${MERGE_REPLICATES}" == "true" && ${NUM_FILES} -gt 1 ]]; then
        VP_FILE="${INPUT_DIR}/merged.allValidPairs"
        if [[ ! -f "${VP_FILE}" ]]; then
            echo "  Merging ${NUM_FILES} validpairs files"
            cat "${FILES[@]}" > "${VP_FILE}"
        fi
    else
        if [[ ${NUM_FILES} -gt 1 ]]; then
            echo "  WARNING: ${NUM_FILES} validpairs files provided but MERGE_REPLICATES=false. Using first file only."
        fi
        VP_FILE="${FILES[0]}"
    fi

    # Keep validpairs reference (needed for peak calling)
    echo "VALIDPAIRS_FILE=${VP_FILE}" > "${INPUT_DIR}/input_paths.conf"

    # Convert validpairs → .cool for FitHiChIP (avoids HiC-Pro build_matrix dependency)
    CHROM_SIZES="${PIPELINE_DIR}/reference/${GENOME}/${GENOME}.canonical.chrom.sizes"
    VP_COOL="${INPUT_DIR}/validpairs_${BINSIZE}.cool"
    if [[ ! -f "${VP_COOL}" ]]; then
        echo "  Converting validpairs → cool (${BINSIZE}bp)..."
        cooler cload pairs \
            -c1 2 -p1 3 -c2 5 -p2 6 \
            "${CHROM_SIZES}:${BINSIZE}" \
            "${VP_FILE}" \
            "${VP_COOL}"
    fi
    echo "COOL_FILE=${VP_COOL}" >> "${INPUT_DIR}/input_paths.conf"
    echo "  ValidPairs + Cool ready"

else
    echo "ERROR: Unknown INPUT_TYPE '${INPUT_TYPE}'. Must be: cool | hic | validpairs"
    exit 1
fi

echo "  Input preparation complete"
