#!/usr/bin/env bash
set -euo pipefail

cd "$HOME/Projects/AD_Project"

mkdir -p "$HOME/Projects/AD_Project/data/raw"
mkdir -p "$HOME/Projects/AD_Project/logs"

expected_size=5073592320
current_size=0
if [[ -f data/raw/GSE237718_RAW.tar ]]; then
  current_size=$(stat -c%s data/raw/GSE237718_RAW.tar)
fi

if [[ "$current_size" -lt "$expected_size" ]]; then
  if [[ -f logs/download_GSE237718_RAW.pid ]]; then
    old_pid=$(cat logs/download_GSE237718_RAW.pid)
    if ps -p "$old_pid" >/dev/null 2>&1; then
      echo "download already running: $old_pid"
      exit 0
    fi
  fi
  nohup wget -c -O data/raw/GSE237718_RAW.tar \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE237nnn/GSE237718/suppl/GSE237718_RAW.tar \
    >logs/download_GSE237718_RAW.log 2>&1 &
  echo "$!" >logs/download_GSE237718_RAW.pid
  echo "started download pid $(cat logs/download_GSE237718_RAW.pid)"
else
  echo "download complete"
fi

ls -lh data/raw/GSE237718_RAW.tar 2>/dev/null || true
tail -5 logs/download_GSE237718_RAW.log 2>/dev/null || true
