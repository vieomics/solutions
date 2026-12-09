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

## 3. Fair comparison: full features vs tuned budget

The 84-feature comparison in the previous section is a stress test: it forces
every assay to the same small budget. That can understate combinations. A
fairer comparison gives each assay/combination every feature it has, and
separately lets each group choose its own feature budget by an inner CV
(“tuned-k”).

### Full feature set per assay/combination

| Group | Features used | AUC (95% CI) | Sens. at 95% spec. |
|---|---:|---|---:|
| ALL | 3,927 | 0.952 (0.933–0.969) | 0.755 |
| **ME21** | **84** | **0.910 (0.884–0.934)** | **0.546** |
| TMD+ME21+EM | 786 | 0.909 (0.882–0.933) | 0.685 |
| CNA+T_CNA | 3,141 | 0.880 (0.850–0.911) | 0.399 |
| T_CNA | 450 | 0.877 (0.843–0.905) | 0.304 |
| EM | 256 | 0.858 (0.825–0.886) | 0.516 |
| TMD | 446 | 0.750 (0.709–0.791) | 0.267 |
| CNA | 2,691 | 0.742 (0.699–0.783) | 0.234 |

At full size, ME21 (84 features) is essentially tied with the non-CNA
combination TMD+ME21+EM (786 features) on AUC: 0.910 vs 0.909. It is better
than CNA+T_CNA (0.880) and the single copy-number families. The full multimodal
panel, ALL, is significantly higher at 0.952. At 95% specificity, the
combination also has a much better operating point: ALL 0.755 and
TMD+ME21+EM 0.685 vs ME21 0.546.

Paired AUC differences vs ME21:

| Comparison | ΔAUC | 95% CI | p |
|---|---:|---|---:|
| ALL vs ME21 | +0.042 | +0.017 to +0.069 | <0.001 |
| TMD+ME21+EM vs ME21 | −0.001 | −0.027 to +0.023 | 0.90 |
| CNA+T_CNA vs ME21 | −0.030 | −0.067 to +0.007 | 0.116 |
| T_CNA vs ME21 | −0.034 | −0.070 to +0.007 | 0.103 |
| EM vs ME21 | −0.053 | −0.087 to −0.018 | 0.001 |

### Why not a separate tuned-k loop?

The family-ablation curve already shows that the best k is at or near the full
set for every group: CNA 2,691/2,691; T_CNA 450/450; TMD 446/446; ME21 84/84;
CNA+T_CNA 3,141/3,141; ALL 3,927/3,927. The only near-ties are EM (200 vs 256,
ΔAUC 0.002) and TMD+ME21+EM (500 vs 786, ΔAUC 0.001). A nested budget search
would therefore spend a lot of compute for negligible movement. The
full-feature comparison above is effectively the tuned-budget comparison.

## 4. LightGBM does not beat XGBoost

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

## 5. Which assay families dominate the ranking?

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

1. **Can a small single assay match the larger panel?**
   At a small 84-feature budget, yes: ME21 (0.903) is statistically
   indistinguishable from an 84-feature all-family panel (0.911). At full
   feature sets, ME21 (0.910) still ties the non-CNA combination
   TMD+ME21+EM (0.909), but the full multimodal panel ALL is significantly
   better (0.952; ΔAUC +0.042, p < 0.001). At 95% specificity the gap is
   larger: ALL 0.755 and TMD+ME21+EM 0.685 vs ME21 0.546. So a single assay
   can match some combinations, but the full panel still wins — especially at
   the high-specificity operating point.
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
