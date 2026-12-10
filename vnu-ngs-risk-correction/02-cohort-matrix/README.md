# 02 — cohort VCF and genotype matrix (no imputation)

Merges the 139 per-sample PASS VCFs into a cohort VCF and converts it to a
0/1/2 matrix. This is the small, manual cohort layer used for ML.

## Why
The VNU paper imputed the whole cohort before splitting (~28% of its final
matrix was imputed). For a fixed amplicon panel the matrix should be **observed
calls**: `0/0` reference, `0/1`/`1/1` variant, `./.` only where coverage fails.

## Commands
```bash
bash bin/make_cohort_vcf.sh
# -> results/cohort.vcf.gz, results/cohort.snps.vcf.gz, stats

python3 bin/vcf_to_matrix.py \
  results/cohort.snps.vcf.gz \
  ../metadata/phenotypes.csv \
  results/cohort.snps
# -> results/cohort.snps.matrix.tsv (190 sites x 139 samples)
#    results/cohort.snps.samples.tsv
```

## Scripts
- `bin/make_cohort_vcf.sh` — `bcftools merge --missing-to-ref` (absent → `0/0`),
  `bcftools norm`, SNP-only view.
- `bin/vcf_to_matrix.py` — direct VCF→TSV 0/1/2 matrix (fast; no depth loop).

## Outputs
| File | Content |
|---|---|
| `results/cohort.vcf.gz` | all variants, 139 samples |
| `results/cohort.snps.vcf.gz` | SNP-only cohort VCF (190 sites) |
| `results/cohort.snps.matrix.tsv` | 0/1/2 matrix |
| `results/cohort.snps.samples.tsv` | sample → phenotype |

## Caveats
- `--missing-to-ref` assumes an absent call is reference. The panel sites are
  deeply covered, but this is **not** a claim that every `0/0` is observed.
  For a stricter matrix, use a depth mask (see `../docs/corrections.md`).
- No imputation is applied at any point.
- The panel was reconstructed from the VNU paper's 135 sites, so 4 of Wang
  2018's 9 SNPs are absent here; they are called separately in `03-ml-analysis`.
