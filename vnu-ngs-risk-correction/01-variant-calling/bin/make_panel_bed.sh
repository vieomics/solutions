#!/usr/bin/env bash
# Rebuild panel.bed (1 bp intervals) from panel_sites.tsv.
# The pipeline's --padding 150 turns these into amplicon-sized targets.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
awk -F'\t' 'NR>1 && $1!="" {print $1"\t"$2-1"\t"$2"\t"$3}' "$HERE/panel_sites.tsv" \
  | sort -k1,1 -k2,2n > "$HERE/panel.bed"
echo "wrote $HERE/panel.bed ($(wc -l < "$HERE/panel.bed") intervals)"
