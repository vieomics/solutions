# Curated results — 03 ML analysis (figures + tables)

Blog-ready figures and tables. Text outputs are also kept for reproduction.

## Figures (`figures/`)
| File | Shows |
|---|---|
| `vnu_leakage_audit.png` | VNU AUC reproduces from test-peeking; clean CV collapses |
| `wang_vs_vnu_5fold.png` | Wang vs VNU honest 5-fold (accuracy/sens/spec) |
| `wang_reproduction.png` | Wang 2018 vs our 9-SNP + sex/age reproduction |
| `variant_filtering.png` | PASS indels before/after #69/#70 |

## Tables (`tables/`)
| File | Content |
|---|---|
| `vnu_leakage_audit.csv` | paper / clean CV / label-shuffle AUC (KNN, DT) |
| `nf_variants_nested_cv.tsv` | honest nested CV on the nf-variants matrix |
| `wang_reproduction.csv` | Wang vs our reproduction metrics |
| `paper_comparison.txt` | site overlap, genotype concordance, selected-SNP overlap |

## Reproduce
```bash
python3 ../bin/audit_5fold.py
python3 ../bin/ml_nested_cv.py \
  ../../02-cohort-matrix/results/cohort.snps.matrix.tsv \
  ../../02-cohort-matrix/results/cohort.snps.samples.tsv \
  ml_nested_cv.txt
python3 ../bin/reproduce_wang.py \
  ../data/wang9/wang9.call.vcf.gz ../data/wang9/wang9.bed \
  ../../metadata/SraRunTable.txt ../../metadata/phenotypes.csv \
  wang_reproduction.txt
```

`data/wang9/wang9.call.vcf.gz` is committed so the Wang reproduction runs
without the BAMs; it can be regenerated with `../bin/make_wang9_calls.sh`.
