#!/usr/bin/env bash
# Fetch raw FASTQ for the VNU NGS reanalysis from ENA (HTTPS), with md5 checks.
# Study: SRP139885 / PRJNA449974 (Ion Torrent PGM amplicon, 139 runs).
# Usage: bin/fetch_fastq_ena.sh [study_accession] [jobs]
set -euo pipefail

STUDY="${1:-SRP139885}"
JOBS="${2:-8}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"         # repo root: vnu-ngs-risk-correction
OUT="$ROOT/data/fastq"
META="$ROOT/data/ena_filereport.tsv"
mkdir -p "$OUT"

echo "[1/3] Querying ENA filereport for $STUDY"
if [ -s "$META" ] && [ "${REFRESH:-0}" != "1" ]; then
  echo "      reusing cached $META (set REFRESH=1 to re-query)"
else
  curl -fsS --retry 5 --retry-delay 2 --connect-timeout 20 --max-time 180 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${STUDY}&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes,fastq_md5&format=tsv" -o "$META"
fi
N=$(( $(wc -l < "$META") - 1 ))
echo "      $N runs listed"

echo "[2/3] Building download list"
: > "$ROOT/data/ena_urls.txt"
: > "$ROOT/data/ena_md5.txt"
awk -F'\t' 'NR>1 && $2!="" {print "https://"$2 > "'"$ROOT"'/data/ena_urls.txt"; print $4"  '"$OUT"'/"$1".fastq.gz" > "'"$ROOT"'/data/ena_md5.txt"}' "$META"

echo "[3/3] Downloading with aria2c (-j $JOBS, -x 4) -> $OUT"
aria2c -i "$ROOT/data/ena_urls.txt" -j "$JOBS" -x 4 -s 4 -c \
  --auto-file-renaming=false --allow-overwrite=true \
  --dir="$OUT" --console-log-level=warn --summary-interval=30

echo "Verifying md5..."
( cd "$OUT" && md5sum -c "$ROOT/data/ena_md5.txt" 2>&1 | tail -20 )
echo "Done. FASTQ in $OUT"
