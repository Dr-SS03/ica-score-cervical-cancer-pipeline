#!/usr/bin/env bash
# ============================================================
# TCGA-CESC DNA Methylation 450K — Local Download Helper
# ============================================================
# Run this script on your local machine (or Google Colab with
# enough disk space: ~4 GB compressed, ~40 GB uncompressed).
#
# Requirements:
#   - gdc-client  (https://gdc.cancer.gov/access-data/gdc-data-transfer-tool)
#   - Python 3 + pandas, numpy
#   - ~10 GB free disk space
#
# Steps:
#   1. Install gdc-client
#   2. Run this script from your project root
#   3. Run process_methylation.py to build the beta matrix

set -e

PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
METH_DIR="$PROJECT_DIR/data/TCGA_CESC/methylation"
MANIFEST="$METH_DIR/gdc_manifest_methylation.txt"
RAW_DIR="$METH_DIR/raw_files"

mkdir -p "$RAW_DIR"

echo "=== TCGA-CESC Methylation 450K Download ==="
echo "Files: 312  |  Size: ~4 GB compressed"
echo "Output dir: $RAW_DIR"
echo ""

# ── Step 1: Install gdc-client if not found ─────────────────────────────────
if ! command -v gdc-client &>/dev/null; then
    echo "gdc-client not found. Install instructions:"
    echo "  macOS/Linux: Download from https://gdc.cancer.gov/access-data/gdc-data-transfer-tool"
    echo "  Or via conda: conda install -c bioconda gdc-client"
    echo ""
    echo "After installing, re-run this script."
    exit 1
fi

# ── Step 2: Download using gdc-client ────────────────────────────────────────
echo "Starting download with gdc-client (--n-processes 4)..."
gdc-client download \
    --manifest "$MANIFEST" \
    --dir "$RAW_DIR" \
    --n-processes 4 \
    --retry-amount 5 \
    --wait-time 5

echo ""
echo "Download complete!"
echo "Downloaded files: $(find $RAW_DIR -name '*.txt' | wc -l)"

# ── Step 3: Run processing script ────────────────────────────────────────────
echo ""
echo "Running methylation processor..."
python3 "$PROJECT_DIR/process_methylation.py"

echo "Done. Output: data/TCGA_CESC/methylation/tcga_cesc_methylation_promoter.csv.gz"
