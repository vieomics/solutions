# Review: reproduction and machine-learning design

Paper: Van TTV et al., *Multimodal analysis of cell-free DNA enhances
differentiation of early-stage breast cancer from benign lesions and healthy
individuals*, **BMC Biology** 23, 259 (2025).
<https://doi.org/10.1186/s12915-025-02371-z>

## Bottom line

The headline numbers are reproducible: the test AUC is 0.907 (published 0.90)
and the external-validation sensitivity/specificity are 65.1%/97.4% (published
65.1%/96.1%). The problem is not fabricated data; it is **what the numbers are
claimed to mean**.

* The paper calls the discovery split random, but the released split is
  class-blocked and the train/test sets are not exchangeable (adversarial
  AUC ≈ 0.75). The test result is therefore a later/batch-shifted holdout
  result, not a random-split estimate.
* The training AUC is optimistic because feature selection and CV use the same
  training samples. Nested CV is needed for an unbiased training estimate.
* The 0.88 cutoff is not shown to be pre-specified, so the reported
  sensitivity/specificity at that cutoff may be optimistic.
* The published feature-selection script cannot run as written and does not
  generate the 439-feature list. Re-running the intended procedure on the
  training split gives 441 features with 404/439 overlap, so the list is
  train-only, but the code is not a faithful reproduction.
* The external validation is the strongest evidence, but with 43 cancers its
  confidence interval is wide.

The corrected pipeline finds AUC ≈ 0.90 across designs (nested CV 0.902,
random holdout 0.910, external 0.896), but the high-specificity operating
point is less stable: sensitivity at 95% specificity is 51.3% in nested CV and
42.5% ± 16.5% across five random holdouts. The single seed-2025 random
holdout reaches 69.6% at 92.5% specificity (60.0% at matched 95%
specificity), close to the paper, which is why one split is not enough. At
97.4% specificity the corrected external model reaches 53.5%
sensitivity vs 60.5% for the published model, despite a slightly higher AUC
(0.896 vs 0.874).

In short: the paper’s AUC-level results are substantially reproducible, but
the presentation overstates the strength and stability of the operating point.
The corrected analysis here separates those two issues.

## 1. What the paper does

The study profiles cfDNA from 273 breast-cancer (BC) patients, 108 patients
with benign breast disease and 134 healthy controls. A separate external
validation cohort contains 119 symptomatic patients with BI-RADS 3–5 lesions
(43 BC, 76 benign in the released table). Five feature families are extracted
from targeted and genome-wide sequencing fractions:

| Family | Description | Released columns |
|---|---|---:|
| `CNA_` | genome-wide 1-Mb copy-number bins | 2,691 |
| `T_CNA_` | targeted copy-number regions | 450 |
| `TMD_` | targeted methylation density | 446 |
| `ME` | 21-position cleavage-site PWM (4 × 21) | 84 |
| `MOTIF_END_` | 256 4-mer end motifs | 256 |

The paper reports differential CNA, end-motif and methylation signals, then
trains an XGBoost classifier on a final set of 439 features. Reported
performance: training AUC 0.97/0.95/0.98 (BC vs non-cancer/benign/healthy),
test AUC 0.90/0.88/0.92; at a 0.88 cutoff, test sensitivity 66.2% and
specificity 93.6/91.1/95.7%; external sensitivity 65.1% and specificity 96.1%.

## 2. Reproducibility

The released feature tables, `List 439ft_Model Breast Cancer.csv`, and a pickled
model are public in `tuongvi2259/Breast_Cancer_Project` (commit `5cb176c`),
with raw sequencing under SRA `PRJNA1296750`.

### 2.1 Headline numbers reproduce

After retraining XGBoost on the released 439 features with the paper's settings,
we obtain:

| Cohort | AUC (95% CI) | Sensitivity at 0.88 | Specificity at 0.88 |
|---|---|---:|---:|
| Train, 10-fold OOF | 0.973 (0.955–0.988) | — | — |
| Test | 0.907 (0.866–0.941) | 0.677 | 0.928 |
| External validation | 0.874 (0.785–0.947) | 0.651 | 0.974 |

The test BC-vs-benign and BC-vs-healthy AUCs are 0.887 and 0.923, matching the
published 0.88 and 0.92. The 10-fold algorithm comparison also reproduces the
paper's conclusion that XGBoost is best (XGB 0.956 ± 0.046, random forest
0.907 ± 0.071, logistic regression 0.819 ± 0.090, SVM 0.804 ± 0.130, decision
tree 0.716 ± 0.085).

### 2.2 Stable feature selection is reproducible in spirit

The published `Featureselection.py` cannot run as written:

* `filtered_train = train[...] and train[...]` raises `ValueError` because a
  DataFrame has no single truth value;
* it drops `SampleID`, but the released header is `Patient ID`;
* it filters `Bengin`, but the released class label is `Benign`;
* it writes per-fold feature tables but never combines them into the final
  `List 439ft_Model Breast Cancer.csv`.

Repairing those issues and running the described procedure on the training
split only (Kendall correlation ≥ 0.7, `SelectKBest(f_classif, k=500)` in 10
folds, intersection, then union of the two pairwise comparisons) gives **441**
features. The published list has **439**, with **404** shared features
(Jaccard 0.85). The small difference is consistent with library/version
tie-breaking, not with a different selection philosophy.

Importantly, this also shows that the 439 list was selected on the training
split, **not** on the test split. Feature-selection leakage into the test set is
therefore not the main problem.

## 3. Machine-learning design problems

### 3.1 The train/test sets are not exchangeable (major)

The paper says the discovery cohort was "randomly divided" into training and
test sets. The released `Cohort` column is class-blocked:

| Class | Train patient IDs | Test patient IDs |
|---|---|---|
| BC | 1–143 | 261–390 |
| Benign | 144–195 | 391–446 |
| Healthy | 196–260 | 447–515 |

All training IDs precede all test IDs, and within each class the split is a
single cut point. That is consistent with a chronological/class-blocked split.
The IDs alone are not conclusive (they could have been renumbered after a
random assignment), so we tested exchangeability directly.

A logistic-regression classifier trained to distinguish train from test using
the 3,927 features reaches cross-validated AUC **0.750** overall, **0.804**
within BC, **0.530** within benign and **0.891** within healthy.
**141 / 3,927** features have an absolute standardised mean difference above
0.5 between the splits. A random split should give an adversarial AUC near
0.5.

The ID pattern could in principle be a renumbering artefact, so we tested the
“random split, then renumber by cohort/class” hypothesis directly. A
k-nearest-neighbour adversarial score gives observed AUC **0.740**, against a
random-assignment null of **0.496 ± 0.028** (95th percentile 0.543; empirical
p ≈ **0.0005** over 2,000 permutations). If the split had been random and only
the IDs renumbered, the cohorts would be exchangeable in feature space. They
are not.

A PCA of the standardized features shows only a **modest** shift along PC1
(28.6% of the variance; `docs/figures/pca_split.png`); it does not produce a
clean separation. The k-NN view is clearer (`docs/figures/knn_split.png`):
the observed same-cohort neighbour fraction is **0.601**, vs **0.499 ± 0.008**
under random assignment. Among training samples, 67% of their 10 nearest
neighbours are also training samples; among test samples, 53% are test
samples. The consequence is that the released test set behaves like a
later/batch-shifted holdout, not a random holdout, and its performance cannot
be interpreted as the result of random split-half validation.

This matters because the test set is the main evidence for generalisation. A
class-blocked split can make the test set easier or harder depending on how
batch, recruitment period and class are entangled. It does not estimate the
performance of a random holdout, and it cannot separate biological signal from
batch drift.

### 3.2 Feature selection sits outside the CV loop (moderate)

The released pipeline selects the 439 features on the whole training set and
then uses 10-fold CV on that same training set. The feature list is therefore
informed by every training sample, including the sample that is held out in a
given CV fold. This makes the **training** CV estimate optimistic: it measures
how well a model can use features that were chosen with knowledge of the
held-out fold.

The test set is still untouched by this step (the 439 list is train-only), so
the test numbers themselves are not contaminated by feature selection. But the
paper's training AUCs (and the algorithm comparison) are not unbiased estimates
of generalisation. Nested CV, with selection inside the inner loop, is needed
for an honest training estimate.

### 3.3 Hyperparameters and algorithm choice share the same folds (moderate)

`HyperclassifierSearch` and the later `GridSearchCV` both use the same 10-fold
split on the training set. Selecting the algorithm and tuning its
hyperparameters on the same folds, then reporting the best CV score, is another
source of optimistic bias. A nested loop (inner tuning, outer evaluation) is
the standard correction. The paper's final test evaluation is outside this
loop, so the test AUC is the least affected number, but the reported training
AUC and the "XGBoost is best" comparison are optimistically selected.

### 3.4 The decision threshold is not clearly pre-specified (moderate)

The paper uses a cutoff of 0.88 "to ensure a specificity of at least 95%" and
then reports test and validation sensitivities at that cutoff. The released
code does not contain the threshold-selection step. If 0.88 was chosen by
looking at test or validation performance, the reported sensitivity is
optimistic. If it was chosen from training out-of-fold predictions, it is
legitimate, but that should be stated and the threshold should be frozen before
the external cohort is touched. Our corrected pipeline chooses the threshold
from out-of-fold training predictions only.

### 3.5 The reported training AUC is cross-validated but still optimistic

The paper reports training AUC 0.97/0.95/0.98 and a resubstitution-style
training sensitivity of 80.4% at the 0.88 cutoff. The train OOF AUC does
reproduce (0.973), but the resubstitution AUC is 1.000. Reporting both without
distinguishing them invites over-reading. The gap between train OOF (0.973),
test (0.907) and external validation (0.874) is the more informative result.

### 3.6 No batch/site metadata are released (major for interpretation)

The discovery cohort was recruited from two institutions over more than two
years. The released table contains no collection date, site, batch, age, stage,
subtype or BI-RADS columns. The class-blocked split therefore cannot be
adjusted for batch or recruitment period, and the stage/subtype analyses in
Figures 6–7 cannot be reproduced from the processed data. The raw SRA data
could in principle support a re-analysis, but the paper's processed feature
table does not.

### 3.7 Bootstrap description is inconsistent (minor)

The Methods say "bootstrap resampling with 1000 training epochs" and "10
bootstrap iterations", then describe 10 models monitored across epochs. Those
are different procedures. The released code's confidence intervals use a normal
approximation with the bootstrap standard deviation, not percentile intervals.
This does not invalidate the point estimates but makes the uncertainty
quantification harder to reproduce exactly.

### 3.8 No calibration or clinical-utility analysis (minor/moderate)

The paper reports AUC, sensitivity and specificity. For a triage test intended
to reduce unnecessary biopsies, calibration and decision-curve analysis (net
benefit across threshold probabilities) would be more clinically relevant. A
high-specificity operating point chosen post hoc can look good without being
calibrated in the intended population.

## 4. Data and reporting issues

| Issue | What the released data show | Why it matters |
|---|---|---|
| Targeted-region count | 450 `T_CNA_` columns but 446 `TMD_` columns | The paper says 450 targeted regions; four TMD regions are missing from the release or were never quantified. Do not silently impute them. |
| Validation class counts | Methods say 43 benign + 76 BC; Results and the CSV say 43 BC + 76 benign | The CSV and Results agree, so the Methods sentence is a typo; it should be corrected. |
| Clinical metadata | No age, stage, subtype, BI-RADS or site in the CSV | Stage/subtype/BI-RADS figures cannot be reproduced from the processed data alone. |
| End-motif naming | 4-mers are `MOTIF_END_*`; `ME*` columns are the 84 ME21 values | Easy to confuse the two feature families. |
| Model pickle | Unpickles but was serialised with an older XGBoost | Re-train from the CSV; the pickle is provenance, not a stable artefact. |
| Split labels | `Cohort` is provided, not generated by code | The split cannot be audited from the release as "random" without inspecting the IDs. |

## 5. Corrected design used here

`bin/corrected_pipeline.py` makes the following changes:

1. **Stratified random splits.** The primary analysis uses a stratified random
   255/260 holdout (`random_state=2025`), repeated with five seeds for a
   sensitivity analysis. The original class-blocked split is also analysed, so
   the effect of the split can be seen directly.
2. **In-fold feature selection.** A `CorrelationPruner` (absolute Spearman
   r ≥ 0.7) and `SelectKBest(f_classif, k=500)` are steps in the pipeline, so
   they are refit on every training fold and never see validation/test samples.
3. **Nested CV.** Five outer folds and three inner folds. Hyperparameters are
   tuned in the inner loop; the outer predictions are used for the honest OOF
   estimate.
4. **Threshold from OOF only.** The cutoff is the highest threshold that gives
   at least 95% specificity on out-of-fold training predictions, then frozen for
   test and external validation.
5. **Repeated holdouts.** Five stratified random splits with fixed
   hyperparameters estimate how much the result depends on the split.
6. **External validation as the final test.** A model fit on all discovery
   samples (with inner CV for hyperparameters) is applied once to the external
   cohort.

This is deliberately stricter than the paper. It does not "improve" the
biology; it asks whether the same features and model still work when the
evaluation design is defensible.

## 6. Recommendations

* Re-run the discovery analysis with a **pre-specified stratified random
  split**, or explicitly describe the split as temporal and analyse it as such.
* Move all feature selection, correlation pruning, scaling and threshold
  selection **inside** the training folds; use nested CV for any reported
  training estimate.
* Freeze the operating threshold on training/OOF data before touching the
  external cohort, and report calibration and decision curves.
* Release or model the batch/site/recruitment covariates, and show that the
  signal survives batch adjustment.
* Correct the validation-cohort sentence (43 BC / 76 benign) and the
  450-vs-446 targeted-region discrepancy.
* Treat the external validation as the strongest evidence, but report its
  confidence interval honestly: with 43 cancers, the sensitivity CI is wide.
