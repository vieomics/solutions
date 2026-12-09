# Blog analysis: small feature sets and model choice

This note uses the released cfDNA feature tables but does **not** re-litigate
the paper’s train/test split. The question is practical: with this dataset, how
few features are enough, which assay family carries the signal, and does the
model choice matter?

## Data and evaluation

- Discovery cohort only: 515 samples (273 BC, 108 benign, 134 healthy).
- Target: BC vs non-cancer (benign + healthy).
- Feature families:
  - CNA: 2,691 genome-wide bins
  - T_CNA: 450 targeted regions
  - TMD: 446 targeted methylation probes
  - ME21: 84 cleavage-site PWM values
  - EM: 256 4-mer end motifs
- Evaluation: repeated stratified 5-fold CV (2 repeats), with `SelectKBest`
  and the classifier refit inside every training fold. No test set is used for
  model selection.
- Primary metric: AUC. Secondary: sensitivity at 95% specificity, using a
  threshold chosen from the out-of-fold predictions.

## 1. A single assay can match a mixed panel at a small budget

At the best single-assay budget — **84 ME21 features** — the comparison is:

| Feature set | k | AUC | Sens. at 95% spec. |
|---|---:|---:|---:|
| ALL | 84 | 0.911 ± 0.013 | 0.570 |
| ME21 | 84 | 0.903 ± 0.005 | 0.533 |
| TMD+ME21+EM | 84 | 0.883 ± 0.003 | 0.524 |
| T_CNA | 84 | 0.843 ± 0.009 | 0.222 |
| CNA+T_CNA | 84 | 0.839 ± 0.001 | 0.234 |
| EM | 84 | 0.837 ± 0.003 | 0.458 |
| TMD | 84 | 0.735 ± 0.012 | 0.227 |
| CNA | 84 | 0.661 ± 0.024 | 0.115 |

Paired bootstrap, ALL vs ME21 at 84 features: **ΔAUC = +0.001** (95% CI
−0.029 to +0.032; p = 0.93). At this budget, adding the other assays does not
improve ranking performance.

This is the opposite of the published panel’s composition: the published 439
features are **299 CNA, 65 T_CNA, 57 EM, 10 TMD and 8 ME21** — mostly CNA — yet
CNA alone is the weakest family.

## 2. More features help, but with diminishing returns

| Feature set | k | AUC | Sens. at 95% spec. |
|---|---:|---:|---:|
| ME21 | 84 | 0.903 | 0.533 |
| ALL | 100 | 0.912 | 0.535 |
| ALL | 200 | 0.926 | 0.626 |
| ALL | 500 | 0.933 | 0.661 |
| ALL | 3,927 | 0.948 | 0.755 |
| TMD+ME21+EM | 500 | 0.904 | 0.628 |
| TMD+ME21+EM | 786 | 0.903 | 0.676 |
| CNA | 2,691 | 0.729 | 0.187 |

The 200–500 feature range captures most of the performance. Going from 500 to
all 3,927 features adds about **+0.015 AUC**; going from 84 ME21 features to
200 all-family features adds about **+0.023**. The last few thousand features
are not free, but they are not useless either. The practical sweet spot for a
compact panel is around **200 features**.

`TMD+ME21+EM` is interesting: at 500–786 features it has a similar AUC
(~0.90) but a higher sensitivity at 95% specificity (0.63–0.68) than ME21 alone
(0.53). That is a different operating point, not a better ranking model.

## 3. LightGBM does not beat XGBoost

Model comparison on ALL, k = 200:

| Model | AUC | Sens. at 95% spec. | Paired ΔAUC vs XGBoost |
|---|---:|---:|---:|
| XGBoost | 0.926 ± 0.001 | 0.626 | — |
| HistGradientBoosting | 0.924 ± 0.006 | 0.641 | −0.007 (p = 0.12) |
| LightGBM | 0.923 ± 0.003 | 0.599 | −0.007 (p = 0.18) |
| ExtraTrees | 0.901 ± 0.004 | 0.500 | −0.024 (p = 0.003) |
| RandomForest | 0.894 ± 0.007 | 0.491 | −0.029 (p < 0.001) |
| LogisticRegression | 0.889 ± 0.010 | 0.394 | −0.031 (p = 0.003) |

XGBoost, HistGradientBoosting and LightGBM are statistically indistinguishable.
The choice of gradient-boosting library is not the main lever. A simpler model
(random forest, logistic regression) is significantly worse, but the gap is
modest.

## 4. Which assay families dominate the ranking?

Share of selected features by family:

| Source | CNA | T_CNA | TMD | ME21 | EM |
|---|---:|---:|---:|---:|---:|
| Published 439 | 68% | 15% | 2% | 2% | 13% |
| Corrected stable 364 | 65% | 24% | 3% | 4% | 4% |
| XGB top 20 | 25% | 55% | 0% | 10% | 10% |
| XGB top 50 | 38% | 40% | 2% | 10% | 10% |
| XGB top 100 | 45% | 37% | 5% | 7% | 6% |

The published panel is CNA-heavy, but the model’s top-ranked features are
enriched for T_CNA, ME21 and EM. Univariate selection (the published 439) and
multivariate model importance are not the same thing. CNA features are numerous
and can still contribute in combination, but they are not the strongest
individual family.

## Answers

1. **Can a small feature set match the larger panel?**
   Yes, at a small budget. An 84-feature ME21 panel reaches AUC 0.903 and is
   statistically indistinguishable from any 84-feature combination (ALL 0.911).
   A 200-feature all-family panel reaches 0.926, so there is some gain from
   combining assays, but it is modest.
2. **Does LightGBM/XGBoost improve performance?**
   No meaningful gain. XGBoost, LightGBM and HistGradientBoosting are tied
   within noise; LightGBM is not better. The feature family and feature budget
   matter more than the model.

## Caveats

- The discovery cohort is small (515 samples), so differences of ~0.005–0.01
  AUC should not be over-interpreted; the repeated-CV SD and paired CIs are
  reported.
- The released feature values are already processed and normalised; this
  analysis does not reconstruct them from raw reads.
- The paper’s class-blocked split is not used here. These are repeated-CV
  estimates on the discovery cohort, intended for relative comparison of
  feature sets and models, not as a replacement for the paper’s test set.
- Feature selection is univariate (`f_classif`). A multivariate selector could
  change the exact ranking, but the family-level pattern is the main question.
- The “ALL, k = 3,927” row uses every feature with no selection; it is an upper
  bound for this model class, not a compact-panel recommendation.
