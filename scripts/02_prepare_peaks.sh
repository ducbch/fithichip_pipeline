#!/usr/bin/env bash
# 02_prepare_peaks.sh — Prepare peak file for FitHiChIP
# Handles: ChIP-seq peak merging (reproducible/union) or HiChIP-inferred via
# FitHiChIP's PeakInferHiChIP.sh (MACS2 on HiChIP reads)
#
# Required env vars: PEAK_SOURCE, PEAK_FILES, PEAK_MERGE_STRATEGY,
#                    SAMPLE_DIR, GENOME, PIPELINE_DIR, FITHICHIP_DIR

set -euo pipefail

INPUT_DIR="${SAMPLE_DIR}/input"
mkdir -p "${INPUT_DIR}"

echo "=== Step 2: Prepare peaks ==="
echo "  Peak source: ${PEAK_SOURCE}"

if [[ "${PEAK_SOURCE}" == "hichip_inferred" ]]; then
    FINAL_PEAKS="${INPUT_DIR}/peaks.bed"

    if [[ -f "${FINAL_PEAKS}" ]]; then
        echo "  HiChIP-inferred peaks already exist, skipping"
    else
        source "${INPUT_DIR}/input_paths.conf"

        # Resolve FitHiChIP dir
        FITHICHIP="${FITHICHIP_DIR:-${PIPELINE_DIR}/hichip-pipeline/share/FitHiChIP}"
        PEAK_SCRIPT="${FITHICHIP}/Imp_Scripts/PeakInferHiChIP.sh"

        # Genome size for MACS2
        if [[ "${GENOME}" == "hg19" || "${GENOME}" == "hg38" ]]; then
            GSIZE="hs"
        else
            GSIZE="mm"
        fi

        # Read length (default 75, can be overridden via READ_LENGTH in config)
        RLEN="${READ_LENGTH:-75}"

        PEAK_DIR="${INPUT_DIR}/peak_calling"
        mkdir -p "${PEAK_DIR}"

        if [[ -n "${HICPRO_DIR:-}" ]]; then
            # Full HiC-Pro output directory provided — use it directly
            # PeakInferHiChIP.sh will find DE/SC/RE + validpairs files
            echo "  Using HiC-Pro output directory: ${HICPRO_DIR}"
            echo "  Running PeakInferHiChIP.sh (read length=${RLEN})..."
            bash "${PEAK_SCRIPT}" \
                -H "${HICPRO_DIR}" \
                -D "${PEAK_DIR}" \
                -R "${GSIZE}" \
                -L "${RLEN}" \
                -M "--nomodel --extsize 147 -q 0.01"
        elif [[ -n "${VALIDPAIRS_FILE:-}" ]]; then
            # Validpairs only — create symlink directory for PeakInferHiChIP.sh
            # Peak yield will be low (only cis <1kb reads used)
            echo "  WARNING: No HICPRO_DIR provided. Using validpairs only for peak calling."
            echo "  For better results, set HICPRO_DIR to a HiC-Pro output directory with DE/SC/RE files."
            VP_DIR="${PEAK_DIR}/hicpro_reads"
            mkdir -p "${VP_DIR}"
            ln -sf "${VALIDPAIRS_FILE}" "${VP_DIR}/rawdata.allValidPairs"

            echo "  Running PeakInferHiChIP.sh (read length=${RLEN})..."
            bash "${PEAK_SCRIPT}" \
                -H "${VP_DIR}" \
                -D "${PEAK_DIR}" \
                -R "${GSIZE}" \
                -L "${RLEN}" \
                -M "--nomodel --extsize 147 -q 0.01"
        else
            echo "ERROR: HiChIP-inferred peaks require HICPRO_DIR or validpairs input."
            echo "  Set HICPRO_DIR to a HiC-Pro output directory, or use INPUT_TYPE=validpairs."
            exit 1
        fi

        # Extract 3-column BED from MACS2 narrowPeak output
        NARROWPEAK="${PEAK_DIR}/MACS2_ExtSize/out_macs2_peaks.narrowPeak"
        if [[ ! -f "${NARROWPEAK}" ]]; then
            echo "ERROR: MACS2 peak calling failed — no narrowPeak output found"
            exit 1
        fi
        awk '{print $1"\t"$2"\t"$3}' "${NARROWPEAK}" \
            | sort -k1,1 -k2,2n > "${FINAL_PEAKS}"

        echo "  HiChIP-inferred peaks: $(wc -l < "${FINAL_PEAKS}") peaks"
    fi

elif [[ "${PEAK_SOURCE}" == "chipseq" ]]; then
    # ── ChIP-seq peaks ────────────────────────────────────────────────
    IFS=' ' read -ra PFILES <<< "${PEAK_FILES}"
    NUM_PEAKS=${#PFILES[@]}
    echo "  Peak files: ${NUM_PEAKS}"
    echo "  Merge strategy: ${PEAK_MERGE_STRATEGY}"

    # Decompress if needed and normalize to 3-column BED
    TEMP_DIR="${INPUT_DIR}/peaks_tmp"
    mkdir -p "${TEMP_DIR}"
    NORM_FILES=()
    for i in "${!PFILES[@]}"; do
        pf="${PFILES[$i]}"
        norm="${TEMP_DIR}/peaks_rep$((i+1)).bed"

        if [[ "${pf}" == *.gz ]]; then
            zcat "${pf}" | tr ',' '\t' | awk -F'\t' 'NF>=3 && $1~/^chr/ {print $1"\t"$2"\t"$3}' \
                | sort -k1,1 -k2,2n > "${norm}"
        else
            awk -F'\t' 'NF>=3 && $1~/^chr/ {print $1"\t"$2"\t"$3}' "${pf}" \
                | sort -k1,1 -k2,2n > "${norm}"
        fi
        echo "    Rep $((i+1)): $(wc -l < "${norm}") peaks"
        NORM_FILES+=("${norm}")
    done

    FINAL_PEAKS="${INPUT_DIR}/peaks.bed"

    if [[ ${NUM_PEAKS} -eq 1 ]]; then
        cp "${NORM_FILES[0]}" "${FINAL_PEAKS}"
        echo "  Single peak file: $(wc -l < "${FINAL_PEAKS}") peaks"
    elif [[ "${PEAK_MERGE_STRATEGY}" == "reproducible" ]]; then
        bedtools intersect -a "${NORM_FILES[0]}" -b "${NORM_FILES[1]}" -wa \
            | sort -k1,1 -k2,2n | bedtools merge > "${FINAL_PEAKS}"
        echo "  Reproducible peaks (intersection): $(wc -l < "${FINAL_PEAKS}") peaks"
    elif [[ "${PEAK_MERGE_STRATEGY}" == "union" ]]; then
        cat "${NORM_FILES[@]}" | sort -k1,1 -k2,2n | bedtools merge > "${FINAL_PEAKS}"
        echo "  Union peaks (merged): $(wc -l < "${FINAL_PEAKS}") peaks"
    else
        echo "ERROR: Unknown PEAK_MERGE_STRATEGY '${PEAK_MERGE_STRATEGY}'"
        exit 1
    fi

    rm -rf "${TEMP_DIR}"
else
    echo "ERROR: Unknown PEAK_SOURCE '${PEAK_SOURCE}'. Must be: chipseq | hichip_inferred"
    exit 1
fi

echo "PEAK_FILE=${FINAL_PEAKS}" >> "${INPUT_DIR}/input_paths.conf"
echo "  Peaks ready: ${FINAL_PEAKS}"
