#!/usr/bin/env bash
# Regenerate observed genotypes at Wang 2018's 9 published SNPs from the BAMs.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # 03-ml-analysis
ROOT="$(cd "$HERE/.." && pwd)"
REF="${REF:-/scratch/data/references/GRCh38_assembly38/Homo_sapiens_assembly38.fasta}"
BAMS="$ROOT/01-variant-calling/results/alignment"
BED="$HERE/data/wang9/wang9.bed"
OUT="$HERE/data/wang9"
mkdir -p "$OUT"

find "$BAMS" -name "*.merged.bam" | sort > "$OUT/bam.list"
echo "BAMs: $(wc -l < "$OUT/bam.list")"

bcftools mpileup -f "$REF" -R "$BED" -a AD,DP -q 20 -Q 20 -b "$OUT/bam.list" -Ou \
  | bcftools call -m -Oz -o "$OUT/wang9.call.vcf.gz"
bcftools index -t "$OUT/wang9.call.vcf.gz"
echo "wrote $OUT/wang9.call.vcf.gz"
