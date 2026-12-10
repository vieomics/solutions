#!/usr/bin/env bash
# Build a cohort VCF from the 139 per-sample nf-variants PASS VCFs.
#
# Merge is done with --missing-to-ref (absent = 0/0), then normalized and split
# into an all-variant and a SNP-only cohort VCF. This is a small, manual cohort
# layer for downstream analysis; it does NOT impute.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
RES="$ROOT/01-variant-calling/results"
PANEL="$ROOT/01-variant-calling/panel.bed"
REF="${REF:-/scratch/data/references/GRCh38_assembly38/Homo_sapiens_assembly38.fasta}"
OUT="$HERE/results"
mkdir -p "$OUT"

find "$RES/variants" -name "*.panel.pass.vcf.gz" | sort > "$OUT/vcf.list"
N=$(wc -l < "$OUT/vcf.list")
echo "[cohort] merging $N PASS VCFs (missing -> 0/0)"

# 1. merge single-sample VCFs into a cohort VCF
bcftools merge -l "$OUT/vcf.list" -0 -Oz -o "$OUT/cohort.raw.vcf.gz"
bcftools index -t "$OUT/cohort.raw.vcf.gz"

# 2. split multiallelic, left-align
bcftools norm -m -any -f "$REF" "$OUT/cohort.raw.vcf.gz" -Oz -o "$OUT/cohort.vcf.gz"
bcftools index -t "$OUT/cohort.vcf.gz"

# 3. SNP-only view (the paper's model is SNP-only)
bcftools view -v snps "$OUT/cohort.vcf.gz" -Oz -o "$OUT/cohort.snps.vcf.gz"
bcftools index -t "$OUT/cohort.snps.vcf.gz"

# 4. basic stats
bcftools stats "$OUT/cohort.snps.vcf.gz" > "$OUT/cohort.snps.stats.txt"
echo "[cohort] samples: $(bcftools query -l "$OUT/cohort.snps.vcf.gz" | wc -l)"
echo "[cohort] SNP sites: $(bcftools view -H "$OUT/cohort.snps.vcf.gz" | wc -l)"
echo "[cohort] all sites: $(bcftools view -H "$OUT/cohort.vcf.gz" | wc -l)"
echo "[cohort] wrote $OUT/cohort.vcf.gz and $OUT/cohort.snps.vcf.gz"
