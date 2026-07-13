#!/usr/bin/env bash
set -euo pipefail

cd "$HOME/Projects/AD_Project"
mkdir -p results/figs results/tables
mkdir -p data/raw/GSE237718_RAW logs

if [[ ! -f data/raw/GSE237718_RAW/.extract_complete ]]; then
  tar -xf data/raw/GSE237718_RAW.tar -C data/raw/GSE237718_RAW
  find data/raw/GSE237718_RAW -maxdepth 1 -name '*.tar.gz' -print0 |
    while IFS= read -r -d '' archive; do
      base=$(basename "$archive" .tar.gz)
      mkdir -p "data/raw/GSE237718_RAW/$base"
      tar -xzf "$archive" -C "data/raw/GSE237718_RAW/$base"
    done
  date > data/raw/GSE237718_RAW/.extract_complete
fi

find data/raw/GSE237718_RAW -maxdepth 3 -type f | sed 's#^#/#' | head -120 > results/tables/raw_file_structure_preview.txt
find data/raw/GSE237718_RAW -name 'matrix.mtx*' | sort > results/tables/matrix_files.txt
wc -l results/tables/matrix_files.txt
head -20 results/tables/matrix_files.txt
