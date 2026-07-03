#!/usr/bin/env bash
# 00_setup_reference.sh — Download and prepare reference files for hg19 and hg38
# Outputs:
#   reference/hg19/hg19.canonical.chrom.sizes
#   reference/hg19/gencode.v19.annotation.gtf.gz
#   reference/hg38/hg38.canonical.chrom.sizes
#   reference/hg38/gencode.v44.annotation.gtf.gz

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REF_DIR="$(dirname "$SCRIPT_DIR")/reference"

mkdir -p "${REF_DIR}/hg19" "${REF_DIR}/hg38"

# ── hg19 ──────────────────────────────────────────────────────────────

echo "=== hg19: Chromosome sizes ==="
if [[ ! -f "${REF_DIR}/hg19/hg19.canonical.chrom.sizes" ]]; then
    wget -q -O "${REF_DIR}/hg19/hg19.chrom.sizes" \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes
    grep -E '^chr([0-9]+|X|Y|M)[[:space:]]' "${REF_DIR}/hg19/hg19.chrom.sizes" \
        | sort -k1,1V > "${REF_DIR}/hg19/hg19.canonical.chrom.sizes"
    rm "${REF_DIR}/hg19/hg19.chrom.sizes"
    echo "  Created: $(wc -l < "${REF_DIR}/hg19/hg19.canonical.chrom.sizes") canonical chromosomes"
else
    echo "  Already exists, skipping"
fi

echo "=== hg19: GENCODE v19 GTF ==="
if [[ ! -f "${REF_DIR}/hg19/gencode.v19.annotation.gtf.gz" ]]; then
    wget -q -O "${REF_DIR}/hg19/gencode.v19.annotation.gtf.gz" \
        https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz
    echo "  Downloaded: $(ls -lh "${REF_DIR}/hg19/gencode.v19.annotation.gtf.gz" | awk '{print $5}')"
else
    echo "  Already exists, skipping"
fi

# ── hg38 ──────────────────────────────────────────────────────────────

echo "=== hg38: Chromosome sizes ==="
if [[ ! -f "${REF_DIR}/hg38/hg38.canonical.chrom.sizes" ]]; then
    wget -q -O "${REF_DIR}/hg38/hg38.chrom.sizes" \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes
    grep -E '^chr([0-9]+|X|Y|M)[[:space:]]' "${REF_DIR}/hg38/hg38.chrom.sizes" \
        | sort -k1,1V > "${REF_DIR}/hg38/hg38.canonical.chrom.sizes"
    rm "${REF_DIR}/hg38/hg38.chrom.sizes"
    echo "  Created: $(wc -l < "${REF_DIR}/hg38/hg38.canonical.chrom.sizes") canonical chromosomes"
else
    echo "  Already exists, skipping"
fi

echo "=== hg38: GENCODE v44 GTF ==="
if [[ ! -f "${REF_DIR}/hg38/gencode.v44.annotation.gtf.gz" ]]; then
    wget -q -O "${REF_DIR}/hg38/gencode.v44.annotation.gtf.gz" \
        https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz
    echo "  Downloaded: $(ls -lh "${REF_DIR}/hg38/gencode.v44.annotation.gtf.gz" | awk '{print $5}')"
else
    echo "  Already exists, skipping"
fi

echo ""
echo "=== Reference setup complete ==="
echo "hg19: $(ls "${REF_DIR}/hg19/")"
echo "hg38: $(ls "${REF_DIR}/hg38/")"
