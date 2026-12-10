# 03 — ML analysis and Wang-2018 reproduction

Three analyses, all on observed genotypes (no imputation, no test-set peeking
toward a target result):

1. **Leakage audit of the VNU paper** (`audit_5fold.py`)
2. **Honest nested CV on the nf-variants cohort matrix** (`ml_nested_cv.py`)
3. **Reproduction of Wang 2018's final model** (`reproduce_wang.py`)

## Data
- `data/paper/` — the VNU paper's committed matrix (`biallelic_for_training.vcf`,
  `X_train/X_test`, `annotation.csv`, `SraRunTable.txt`, SFE feature files).
- `data/wang9/` — observed genotypes at Wang 2018's 9 published SNPs +
  `wang9.bed`. Regenerate with `bin/make_wang9_calls.sh`.

## 1. Leakage audit
```bash
python3 bin/audit_5fold.py
```
Re-runs the paper's own 136-feature matrix under honest 5-fold CV. Key result:

| Protocol | KNN test AUC | DT test AUC |
|---|---|---|
| Paper's committed sets (chosen on test) | 0.86 | 0.71 |
| Clean CV | **0.60** | **0.51** |
| Label-shuffle, test-peeking | **0.83** | 0.79 |

Honest accuracy on the paper's matrix is ~52–62%, vs Wang's 70.8%.

## 2. Honest CV on nf-variants
```bash
python3 bin/ml_nested_cv.py \
  ../02-cohort-matrix/results/cohort.snps.matrix.tsv \
  ../02-cohort-matrix/results/cohort.snps.samples.tsv \
  results/ml_nested_cv.txt
```
All 190 nf-variants SNPs; feature selection + hyperparameters inside folds;
5 seeds × 5 folds. Best ~**58% accuracy / AUC 0.60**; label-shuffle ~54% /
AUC 0.49. **We do not beat Wang** with our own variants.

## 3. Reproduce Wang 2018
```bash
bash bin/make_wang9_calls.sh
python3 bin/reproduce_wang.py \
  data/wang9/wang9.call.vcf.gz data/wang9/wang9.bed \
  ../metadata/SraRunTable.txt ../metadata/phenotypes.csv \
  results/wang_reproduction.txt
```
Wang's final model used **9 SNPs + sex + age**, RBF SVM, 5-fold CV repeated 100×.

| Setting | Accuracy | Sensitivity | Specificity |
|---|---|---|---|
| Wang 2018 reported | 70.8 | 80.1 | 63.0 |
| Ours, linear C=0.1 | 66.6 | 75.3 | 56.4 |
| Ours, linear balanced | 64.3 | 66.4 | 61.8 |
| Ours, RBF grid | 60.0 | 77.2 | 39.9 |

**Genotypes match the paper's Table 3 exactly for all 9 SNPs** after orienting
5 of them to the risk allele (`rs10501087`, `rs534870`, `rs718314`, `rs9816226`,
`rs984222`). The residual metric gap is protocol/selection/reporting, not data.

## Compare variant sets
```bash
python3 bin/compare_with_paper.py \
  --cohort-matrix ../02-cohort-matrix/results/cohort.snps.matrix.tsv \
  --paper-vcf data/paper/biallelic_for_training.vcf \
  --vnu-annotation data/paper/annotation.csv \
  --out results/paper_comparison.txt
```

## Notes
- Wang's full **130-SNP list** is in Supplementary Table S1 (not public); only
  the 9 selected SNPs are available, so only the final model can be reproduced.
- Wang's code is not published (no GitHub); only SRA `SRP139885`.
- Labels are `OBL`/`OBH`-derived; Wang reports 74/65, the public labels give
  75/64 (one male sample differs).
