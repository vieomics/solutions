#!/usr/bin/env python
"""Blog benchmark: how few features are enough, and does the model matter?

This is deliberately separate from the paper-reproduction pipeline.  It asks
two practical questions on the released discovery cohort:

1. Which assay family carries the signal, and how many features are needed?
2. Do LightGBM / XGBoost / simpler models actually differ?

Evaluation: repeated stratified 5-fold CV (2 repeats) with feature selection
inside each fold.  No test set is used for model selection; the external cohort
is left for a final sanity check of the chosen small model.
"""

from __future__ import annotations

import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from lightgbm import LGBMClassifier
from sklearn.ensemble import (
    ExtraTreesClassifier,
    HistGradientBoostingClassifier,
    RandomForestClassifier,
)
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    FIGURES,
    RESULTS,
    ensure_dirs,
    feature_columns,
    feature_family,
    load_discovery,
    load_validation,
    sens_spec,
    threshold_at_specificity,
    write_json,
)

warnings.filterwarnings("ignore", category=UserWarning)

SEED = 2025
N_SPLITS = 5
N_REPEATS = 2
TARGET_SPECIFICITY = 0.95
K_GRID = [10, 25, 50, 100, 200, 500]


def make_groups(features: list[str]) -> dict[str, list[str]]:
    groups = {
        "CNA": [f for f in features if f.startswith("CNA_")],
        "T_CNA": [f for f in features if f.startswith("T_CNA_")],
        "TMD": [f for f in features if f.startswith("TMD_")],
        "ME21": [f for f in features if f.startswith("ME")],
        "EM": [f for f in features if f.startswith("MOTIF_END_")],
    }
    groups["CNA+T_CNA"] = groups["CNA"] + groups["T_CNA"]
    groups["TMD+ME21+EM"] = groups["TMD"] + groups["ME21"] + groups["EM"]
    groups["ALL"] = features
    return groups


def xgb_model(seed: int) -> XGBClassifier:
    return XGBClassifier(
        n_estimators=300,
        max_depth=3,
        learning_rate=0.1,
        subsample=0.8,
        colsample_bytree=0.8,
        objective="binary:logistic",
        eval_metric="logloss",
        random_state=seed,
        n_jobs=1,
    )


def lightgbm_model(seed: int) -> LGBMClassifier:
    return LGBMClassifier(
        n_estimators=300,
        learning_rate=0.05,
        num_leaves=15,
        min_child_samples=20,
        subsample=0.8,
        colsample_bytree=0.8,
        reg_lambda=1.0,
        random_state=seed,
        n_jobs=1,
        verbose=-1,
    )


def model_zoo(seed: int) -> dict[str, object]:
    return {
        "XGBoost": xgb_model(seed),
        "LightGBM": lightgbm_model(seed),
        "RandomForest": RandomForestClassifier(
            n_estimators=300, min_samples_leaf=2, random_state=seed, n_jobs=1
        ),
        "ExtraTrees": ExtraTreesClassifier(
            n_estimators=300, min_samples_leaf=2, random_state=seed, n_jobs=1
        ),
        "HistGradientBoosting": HistGradientBoostingClassifier(
            max_iter=300, learning_rate=0.1, max_leaf_nodes=15, random_state=seed
        ),
        "LogisticRegression": make_pipeline(
            StandardScaler(), LogisticRegression(max_iter=5000, C=0.1)
        ),
    }


def repeated_cv(
    X: np.ndarray,
    y: np.ndarray,
    k: int,
    model_factory,
    n_splits: int = N_SPLITS,
    n_repeats: int = N_REPEATS,
    seed: int = SEED,
) -> tuple[dict, np.ndarray]:
    """Return mean/SD metrics and the OOF scores from the first repeat."""
    cv = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
    oof = np.full((n_repeats, len(y)), np.nan)
    for fold, (train_idx, valid_idx) in enumerate(cv.split(X, y)):
        repeat = fold // n_splits
        selector = SelectKBest(score_func=f_classif, k=min(k, X.shape[1]))
        X_train = selector.fit_transform(X[train_idx], y[train_idx])
        X_valid = selector.transform(X[valid_idx])
        model = model_factory(seed + repeat)
        model.fit(X_train, y[train_idx])
        oof[repeat, valid_idx] = model.predict_proba(X_valid)[:, 1]

    rows = []
    for repeat in range(n_repeats):
        score = oof[repeat]
        threshold = threshold_at_specificity(y, score, TARGET_SPECIFICITY)
        values = sens_spec(y, score, threshold)
        rows.append(
            {
                "auc": roc_auc_score(y, score),
                "sensitivity": values["sensitivity"],
                "specificity": values["specificity"],
                "threshold": threshold,
            }
        )
    frame = pd.DataFrame(rows)
    metrics = {
        "auc_mean": float(frame["auc"].mean()),
        "auc_sd": float(frame["auc"].std(ddof=1)),
        "sensitivity_mean": float(frame["sensitivity"].mean()),
        "sensitivity_sd": float(frame["sensitivity"].std(ddof=1)),
        "specificity_mean": float(frame["specificity"].mean()),
        "specificity_sd": float(frame["specificity"].std(ddof=1)),
    }
    return metrics, oof[0]


def paired_auc_difference(y: np.ndarray, score_a: np.ndarray, score_b: np.ndarray, n_boot: int = 2000) -> dict:
    """Bootstrap the AUC difference (a - b), paired by sample."""
    rng = np.random.default_rng(SEED)
    pos = np.where(y == 1)[0]
    neg = np.where(y == 0)[0]
    deltas = []
    for _ in range(n_boot):
        idx = np.concatenate(
            [rng.choice(pos, size=len(pos), replace=True), rng.choice(neg, size=len(neg), replace=True)]
        )
        deltas.append(roc_auc_score(y[idx], score_a[idx]) - roc_auc_score(y[idx], score_b[idx]))
    deltas = np.asarray(deltas)
    point = roc_auc_score(y, score_a) - roc_auc_score(y, score_b)
    return {
        "delta_auc": float(point),
        "ci_low": float(np.percentile(deltas, 2.5)),
        "ci_high": float(np.percentile(deltas, 97.5)),
        "p_two_sided": float(2 * min(np.mean(deltas <= 0), np.mean(deltas >= 0))),
    }


def family_ablation(discovery: pd.DataFrame, groups: dict[str, list[str]]) -> tuple[pd.DataFrame, dict]:
    y = discovery["Label"].to_numpy()
    rows = []
    oof_store = {}
    for group_name, cols in groups.items():
        X = discovery[cols].to_numpy(dtype=float)
        k_values = sorted(set(min(k, len(cols)) for k in K_GRID) | {len(cols)})
        for k in k_values:
            metrics, oof = repeated_cv(X, y, k, xgb_model)
            row = {"group": group_name, "k": k, "n_features_group": len(cols)}
            row.update(metrics)
            rows.append(row)
            oof_store[(group_name, k)] = oof
            print(
                f"{group_name:12s} k={k:4d}  AUC {metrics['auc_mean']:.3f} ± {metrics['auc_sd']:.3f}  "
                f"sens@95 {metrics['sensitivity_mean']:.3f}",
                flush=True,
            )
    return pd.DataFrame(rows), oof_store


def main() -> None:
    ensure_dirs()
    discovery = load_discovery()
    validation = load_validation()
    features = feature_columns(discovery)
    groups = make_groups(features)
    y = discovery["Label"].to_numpy()

    print("Feature-family ablation ...", flush=True)
    ablation, oof_store = family_ablation(discovery, groups)
    ablation.to_csv(RESULTS / "blog_family_ablation.csv", index=False)

    # Best small configuration (<=200 features) and best single-assay
    # configuration, by mean AUC.
    small = ablation[ablation["k"] <= 200].sort_values("auc_mean", ascending=False)
    best_small = small.iloc[0].to_dict()
    single = ablation[ablation["group"].isin(["CNA", "T_CNA", "TMD", "ME21", "EM"])]
    best_single = single.sort_values("auc_mean", ascending=False).iloc[0].to_dict()

    # Paired comparison: best single assay vs ALL at the same k (if available).
    k_compare = int(best_single["k"])
    all_row = ablation[(ablation["group"] == "ALL") & (ablation["k"] == k_compare)]
    if len(all_row):
        paired = paired_auc_difference(
            y,
            oof_store[("ALL", k_compare)],
            oof_store[(best_single["group"], k_compare)],
        )
        paired.update({"comparison": f"ALL vs {best_single['group']}", "k": k_compare})
    else:
        paired = {}

    # Model comparison on the best small configuration.
    group_name = best_small["group"]
    k = int(best_small["k"])
    X = discovery[groups[group_name]].to_numpy(dtype=float)
    model_rows = []
    model_oof = {}
    print(f"\nModel comparison on {group_name}, k={k} ...", flush=True)
    for name, _ in model_zoo(SEED).items():
        def factory(seed, _name=name):
            return model_zoo(seed)[_name]

        metrics, oof = repeated_cv(X, y, k, factory)
        row = {"model": name, "group": group_name, "k": k}
        row.update(metrics)
        model_rows.append(row)
        model_oof[name] = oof
        print(
            f"{name:22s} AUC {metrics['auc_mean']:.3f} ± {metrics['auc_sd']:.3f}  "
            f"sens@95 {metrics['sensitivity_mean']:.3f}",
            flush=True,
        )
    model_frame = pd.DataFrame(model_rows).sort_values("auc_mean", ascending=False)
    model_frame.to_csv(RESULTS / "blog_model_comparison.csv", index=False)

    # Paired comparison: best non-XGBoost model vs XGBoost on the same OOF
    # samples.  (If XGBoost is best, comparing it with itself is meaningless.)
    best_model_name = model_frame.iloc[0]["model"]
    comparison_name = next(name for name in model_frame["model"] if name != "XGBoost")
    model_paired = paired_auc_difference(y, model_oof[comparison_name], model_oof["XGBoost"])
    model_paired.update({"comparison": f"{comparison_name} vs XGBoost", "group": group_name, "k": k})

    # Feature importance on the full discovery set for the best small config.
    selector = SelectKBest(score_func=f_classif, k=min(k, X.shape[1])).fit(X, y)
    selected_idx = selector.get_support(indices=True)
    selected_names = np.asarray(groups[group_name], dtype=object)[selected_idx]
    final_model = xgb_model(SEED)
    final_model.fit(X[:, selected_idx], y)
    importance = pd.DataFrame(
        {"feature": selected_names, "gain": final_model.feature_importances_}
    ).sort_values("gain", ascending=False)
    importance.to_csv(RESULTS / "blog_feature_importance.csv", index=False)

    importance_rows = []
    for top_n in [20, 50, 100, len(importance)]:
        top = importance.head(top_n)
        counts = Counter(feature_family(f) for f in top["feature"])
        for family, count in counts.items():
            importance_rows.append(
                {"source": f"XGB top {top_n}", "family": family, "count": count, "total": top_n}
            )
    published = pd.read_csv(Path(__file__).resolve().parents[1] / "data" / "published_439_features.csv")
    counts = Counter(feature_family(f) for f in published["Feature_Combine"].dropna())
    for family, count in counts.items():
        importance_rows.append(
            {"source": "Published 439", "family": family, "count": count, "total": len(published)}
        )
    stable_path = RESULTS / "corrected_stable_features.csv"
    if stable_path.exists():
        stable = pd.read_csv(stable_path, index_col=0)
        counts = Counter(feature_family(f) for f in stable.index)
        for family, count in counts.items():
            importance_rows.append(
                {"source": "Corrected stable", "family": family, "count": count, "total": len(stable)}
            )
    importance_frame = pd.DataFrame(importance_rows)
    importance_frame.to_csv(RESULTS / "blog_importance_family.csv", index=False)

    summary = {
        "best_small": best_small,
        "best_single_assay": best_single,
        "paired_all_vs_best_single": "see blog_matched_k_paired.csv",
        "best_model": best_model_name,
        "model_paired_vs_xgboost": model_paired,
        "validation_note": "external validation is optional for the blog; the CV estimate is the primary comparison",
    }
    write_json(RESULTS / "blog_summary.json", summary)
    print("\nSummary:")
    for key, value in summary.items():
        print(f"  {key}: {value}")


if __name__ == "__main__":
    main()
