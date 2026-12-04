#!/usr/bin/env bash
# Read a TSV, print one line per sample and a total, using only the shell.
set -euo pipefail
export LC_ALL=C

file="${1:?usage: report.sh counts.tsv}"
total=0
n=0

# `tail -n +2` skips the header; IFS splits on tabs.
while IFS=$'\t' read -r sample reads; do
  printf '%-8s %6s\n' "$sample" "$reads"
  total=$((total + reads))
  n=$((n + 1))
done < <(tail -n +2 "$file")

printf '%-8s %6s\n' "total" "$total"
printf 'samples=%d mean=%.1f\n' "$n" "$(awk -v t="$total" -v n="$n" 'BEGIN {print t/n}')"
