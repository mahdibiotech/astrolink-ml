#!/usr/bin/env bash
set -euo pipefail
mkdir -p data/raw/GSE186003
echo "Open the GEO supplementary-files section for GSE186003 and download the processed matrices you intend to reproduce."
echo "Dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186003"
echo "This script intentionally does not guess file names: GEO supplementary layouts can change."
echo "After download, convert the selected matrix/metadata to .h5ad and document the exact source files."
