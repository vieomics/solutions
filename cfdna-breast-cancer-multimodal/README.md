# cfDNA breast-cancer multimodal reanalysis

Reproduction and machine-learning audit of:

> Van TTV, Tran TH, Nguyen THH, et al. **Multimodal analysis of cell-free DNA
> enhances differentiation of early-stage breast cancer from benign lesions and
> healthy individuals.** *BMC Biology* 23, 259 (2025).
> <https://doi.org/10.1186/s12915-025-02371-z>

The paper reports a SPOT-MAS cfDNA model that combines genome-wide copy-number
aberrations (CNA), 4-mer end motifs (EM), 21-position cleavage motifs (ME21),
targeted methylation density (TMD) and targeted CNA (T_CNA). The released
processed tables and the 439-feature XGBoost model are public, so this folder
does two things:

1. **Reproduce** the published model and the headline metrics from the released
   feature tables.
2. **Audit and correct** the machine-learning design. The released discovery
   split is not the random split described in the paper; it is a class-blocked
   temporal split. The corrected pipeline uses a stratified random split,
   nested cross-validation, in-fold feature selection and a threshold chosen
   from out-of-fold training predictions.

## Reproducibility status

**Reproducible: yes.** Re-training the released 439-feature XGBoost model
reproduces the headline numbers: test AUC 0.907 (published 0.90), external
validation sensitivity/specificity 65.1%/97.4% (published 65.1%/96.1%), and
the BC-vs-benign / BC-vs-healthy test AUCs 0.887/0.923 (published 0.88/0.92).
The authors' intended stable feature selection also reproduces in spirit: 441
features with 404/439 overlap.

**But this is not a minor performance difference.** The paper describes a
random split; the released split is class-blocked and the train/test sets are
not exchangeable (adversarial AUC ≈ 0.75). At the clinically relevant
operating point, the corrected analysis is materially weaker and much more
variable:

| Estimate | Sensitivity | Specificity |
|---|---:|---:|
| Paper, discovery test at 0.88 | 66.2% | 93.6% |
| Paper, external at 0.88 | 65.1% | 96.1% |
| Corrected nested CV, full discovery | 51.3% | 95.0% |
| Corrected model, paper split | 46.9% | 92.0% |
| Corrected model, random holdout | 69.6% | 92.5% |
| Corrected model, external | 46.5% (53.5% at 97.4% spec) | 98.7% |
| Five random holdouts | 42.5% ± 16.5% | 96.0% ± 2.5% |

The AUC is robust around 0.90; the high-specificity sensitivity claim is not.
The external validation (the strongest evidence) reproduces for the published
model but gives 53.5% sensitivity for the corrected model at 97.4% specificity,
vs 60.5% for the published model at the same specificity.

**Verdict: major correction/reanalysis, not a simple erratum.** An outright
retraction would be harsh because the signal and external AUC survive, but
retraction-and-replacement is on the table if the authors cannot show that the
split and the 0.88 cutoff were pre-specified. The decisive questions are: how
was the split generated, how was 0.88 chosen, and can the 65.1%/96.1% external
result be reproduced with a frozen threshold? See [docs/review.md](docs/review.md)
for the full assessment and [docs/results.md](docs/results.md) for the tables.

## Quick start

The processed CSVs are committed in `data/` (about 22 MB), so the analysis can
run offline. `pixi run fetch` re-downloads them from the authors' pinned commit
and verifies SHA256.

```bash
pixi install
pixi run fetch          # optional: re-download and verify the committed CSVs
pixi run all            # audit + paper reproduction + corrected pipeline + figures
pixi run feature-selection   # optional: re-run the authors' stable selection (~8 min)

# Blog benchmark (separate from the paper reproduction)
pixi run blog               # family/top-k ablation + model comparison (~12 min)
pixi run blog-matched-k     # same-feature-budget comparison (~2 min)
pixi run blog-model-paired  # paired model comparisons (~1 min)
pixi run blog-fair          # full-feature vs tuned-k assay comparison (~15 min)
pixi run blog-figures       # blog figures
```

`pixi run all` takes roughly 15–20 minutes: the corrected nested-CV step refits
the correlation filter and feature selector inside every fold. The paper
reproduction alone takes a few minutes; the audit is fast.

Generated tables and predictions land in `results/` (git-ignored). The figures
are committed in `docs/figures/` so the write-up is inspectable without a run:

```text
results/
├── audit.md / audit.json
├── paper_metrics.md / paper_metrics.json
├── paper_predictions.csv
├── corrected_metrics.md / corrected_metrics.json
├── corrected_predictions.csv
├── corrected_stable_features.csv
└── feature_selection_reproduction.json   (after pixi run feature-selection)

docs/figures/
├── split_audit.png
├── knn_split.png
├── pca_split.png
├── roc_comparison.png
├── performance_summary.png
├── feature_families.png
├── shap_top20.png
├── blog_family_ablation.png
├── blog_matched_k.png
├── blog_fair_comparison.png
├── blog_model_comparison.png
└── blog_importance_family.png
```

## What reproduces

Using the released 439 features, the released split and the paper's XGBoost
settings (`learning_rate=0.1`, `max_depth=3`, `n_estimators=1000`):

| Cohort | AUC (95% CI) | Sensitivity at 0.88 | Specificity at 0.88 |
|---|---|---:|---:|
| Discovery train, 10-fold OOF | 0.973 (0.955–0.988) | — | — |
| Discovery test | 0.907 (0.866–0.941) | 0.677 | 0.928 |
| External validation | 0.874 (0.785–0.947) | 0.651 | 0.974 |

These are very close to the published values (test AUC 0.90, sensitivity 66.2%,
specificity 93.6%; validation sensitivity 65.1%, specificity 96.1%). The BC vs
benign and BC vs healthy test AUCs also reproduce (0.887 and 0.923 vs the
published 0.88 and 0.92). Re-running the authors' intended stable selection
gives 441 features, of which 404 overlap the published 439.

## What needed correcting

The released `Cohort` column behaves like a **class-blocked temporal split**,
not a random holdout:

* all 260 training IDs are smaller than all 255 test IDs;
* within every class, the training IDs come before the test IDs
  (BC 1–143 / 261–390, benign 144–195 / 391–446, healthy 196–260 / 447–515);
* a classifier can predict train vs test from the features with AUC ≈ 0.75
  overall, 0.80 within BC and 0.89 within healthy;
* a k-NN permutation test rejects “random split, then renumber”: observed
  AUC 0.740 vs a null of 0.496 ± 0.028 (empirical p ≈ 0.0005); the observed
  same-cohort neighbour fraction is 0.601 vs 0.499 ± 0.008 under the null
  (`docs/figures/knn_split.png`);
* PCA shows only a **modest** shift along PC1 (28.6% variance) and is kept as
  a secondary view (`docs/figures/pca_split.png`), not as the main evidence.

The ID pattern could in principle be a renumbering artefact, but the feature
shift is direct evidence that the two sets are not exchangeable. So the test
set is effectively a later/batch-shifted holdout, not a random holdout. The
corrected pipeline re-splits the discovery cohort with stratification,
performs feature selection and hyperparameter tuning inside nested CV, and
selects the decision threshold from out-of-fold training predictions.

The corrected analysis is more cautious. AUC stays around 0.90 (nested CV
0.902, random holdout 0.910, external 0.896), but sensitivity at a 95%
specificity target is only 51.3% in nested CV and 42.5% ± 16.5% across five
random holdouts. The single seed-2025 random holdout reaches 69.6% at 92.5%
specificity (60.0% at a matched 95% specificity), close to the paper, which is
exactly why one split is not enough.
At 97.4% specificity the corrected external model reaches 53.5% sensitivity
vs 60.5% for the published model, even though its AUC is slightly higher. The
ranking performance is robust; the high-specificity operating point is not.
See [docs/review.md](docs/review.md) for the full review and
[docs/results.md](docs/results.md) for the result tables.

## Blog benchmark: small panels and model choice

The separate blog analysis (`docs/blog_notes.md`) asks how few features are
enough and whether LightGBM/XGBoost change the answer. Headline results:

- **84 ME21 features alone:** AUC 0.903 ± 0.005, sensitivity 0.533 at 95%
  specificity.
- **84 features selected from all families:** AUC 0.911 ± 0.013. Paired ΔAUC
  vs ME21: +0.001 (95% CI −0.029 to +0.032). At that small budget, combining
  assays does not help.
- **Full feature set per assay/combination (fair comparison):** ALL 0.952,
  ME21 0.910, TMD+ME21+EM 0.909, CNA+T_CNA 0.880, T_CNA 0.877, EM 0.858,
  TMD 0.750, CNA 0.742. ME21 ties TMD+ME21+EM on AUC, but the combination has
  much better sensitivity at 95% specificity (0.685 vs 0.546); ALL is
  significantly better than ME21 (ΔAUC +0.042, p < 0.001).
- **200 / 500 / all features:** AUC 0.926 / 0.933 / 0.948. Combining assays
  helps at larger budgets, but with diminishing returns.
- **Model comparison at k=200:** XGBoost 0.926, HistGradientBoosting 0.924,
  LightGBM 0.923. LightGBM vs XGBoost: ΔAUC −0.007 (p = 0.18). Model choice
  is not the main lever.
- **Published 439 features:** 68% CNA, but CNA alone is the weakest family
  (AUC 0.661 at 84 features). XGBoost’s top 20 features are 55% T_CNA, 25%
  CNA, 10% ME21 and 10% EM.

Figures: `docs/figures/blog_family_ablation.png`,
`blog_matched_k.png`, `blog_fair_comparison.png`,
`blog_model_comparison.png`, `blog_importance_family.png`.

## Layout

```text
cfdna-breast-cancer-multimodal/
├── README.md
├── pixi.toml / pixi.lock
├── bin/
│   ├── fetch_data.sh
│   ├── common.py
│   ├── pipeline_components.py
│   ├── audit_data.py
│   ├── reproduce_paper_pipeline.py
│   ├── reproduce_feature_selection.py
│   ├── corrected_pipeline.py
│   ├── make_figures.py
│   ├── blog_benchmark.py
│   ├── blog_matched_k.py
│   ├── blog_model_paired.py
│   ├── blog_fair_comparison.py
│   └── blog_figures.py
├── data/
│   ├── README.md
│   ├── discovery_features.csv
│   ├── validation_features.csv
│   ├── published_439_features.csv
│   └── published_model_439ft.sav
└── docs/
    ├── review.md
    ├── results.md
    ├── blog_notes.md
    └── figures/
        ├── split_audit.png
        ├── knn_split.png
        ├── pca_split.png
        ├── roc_comparison.png
        ├── performance_summary.png
        ├── feature_families.png
        └── shap_top20.png
```

The processed CSVs (about 22 MB) and figures are committed so the result is
inspectable without a run. `bin/fetch_data.sh` still pins the authors' commit
and verifies SHA256 if the files need to be refreshed.
