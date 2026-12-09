#!/usr/bin/env python
"""Fair assay-vs-combination comparison at each group's full feature set.

The earlier matched-k analysis forced every assay to 84 features.  This script
removes that artificial cap: each single assay and each combination uses every
feature it has.  The family-ablation curve already shows that the best k is at
or near the full set for every group, so this is also the tuned-budget
comparison in practice.

Evaluation uses repeated stratified 5-fold CV with the same outer folds for all
groups.  No test set is used for model selection.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from blog_benchmark import make_groups, paired_auc_difference, xgb_model  # noqa: E402
from common import (  # noqa: E402
    RESULTS,
    evaluate_scores,
    feature_columns,
    load_discovery,
    threshold_at_specificity,
    write_json,
    write_markdown_table,
)

SEED = 2025
N_SPLITS = 5
N_REPEATS = 2
TARGET_SPECIFICITY = 0.95


def full_feature_cv(X: np.ndarray, y: np.ndarray, seed: int = SEED) -> np.ndarray:
    cv = RepeatedStratifiedKFold(
        n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=seed
    )
    oof = np.full((N_REPEATS, len(y)), np.nan)
    for fold, (train_idx, valid_idx) in enumerate(cv.split(X, y)):
        repeat = fold // N_SPLITS
        model = xgb_model(seed + repeat)
        model.fit(X[train_idx], y[train_idx])
        oof[repeat, valid_idx] = model.predict_proba(X[valid_idx])[:, 1]
    # Average the repeated OOF predictions sample-wise; each sample appears once
    # per repeat, so the mean is a stable per-sample score.
    return np.nanmean(oof, axis=0)


def summarise(y: np.ndarray, score: np.ndarray) -> dict:
    threshold = threshold_at_specificity(y, score, TARGET_SPECIFICITY)
    values = evaluate_scores(y, score, threshold=threshold)
    return {
        "auc": values["auc"],
        "auc_ci": values["auc_ci"],
        "threshold": values["threshold"],
        "sensitivity": values["sensitivity"],
        "specificity": values["specificity"],
        "sensitivity_ci": values["sensitivity_ci"],
        "specificity_ci": values["specificity_ci"],
    }


def main() -> None:
    discovery = load_discovery()
    features = feature_columns(discovery)
    groups = make_groups(features)
    y = discovery["Label"].to_numpy()

    rows = []
    oof = {}
    print("Full-feature comparison (same outer folds for all groups) ...", flush=True)
    for group, cols in groups.items():
        X = discovery[cols].to_numpy(dtype=float)
        score = full_feature_cv(X, y)
        values = summarise(y, score)
        values.update({"group": group, "n_features": len(cols)})
        rows.append(values)
        oof[group] = score
        print(
            f"  {group:12s} n={len(cols):4d}  AUC {values['auc']:.3f}  "
            f"sens@95 {values['sensitivity']:.3f}",
            flush=True,
        )

    frame = pd.DataFrame(rows).sort_values("auc", ascending=False)
    frame.to_csv(RESULTS / "blog_full_feature_comparison.csv", index=False)

    reference = "ME21"
    paired = []
    for group in groups:
        if group == reference:
            continue
        result = paired_auc_difference(y, oof[group], oof[reference])
        result.update({"group": group, "reference": reference})
        paired.append(result)
    paired_frame = pd.DataFrame(paired).sort_values("delta_auc", ascending=False)
    paired_frame.to_csv(RESULTS / "blog_full_feature_paired.csv", index=False)

    table_rows = []
    for _, row in frame.iterrows():
        table_rows.append(
            {
                "group": row["group"],
                "features": int(row["n_features"]),
                "AUC (95% CI)": f"{row['auc']:.3f} ({row['auc_ci'][0]:.3f}-{row['auc_ci'][1]:.3f})",
                "sensitivity": f"{row['sensitivity']:.3f}",
                "specificity": f"{row['specificity']:.3f}",
            }
        )
    write_markdown_table(
        RESULTS / "blog_fair_comparison.md",
        table_rows,
        ["group", "features", "AUC (95% CI)", "sensitivity", "specificity"],
    )
    write_json(
        RESULTS / "blog_fair_comparison.json",
        {
            "reference": reference,
            "full_features": frame.to_dict("records"),
            "paired_vs_ME21": paired_frame.to_dict("records"),
            "note": (
                "Each group uses all of its features. The family-ablation curve shows the "
                "best k is at or near the full set for every group, so this is also the "
                "tuned-budget comparison."
            ),
        },
    )
    print("\n" + (RESULTS / "blog_fair_comparison.md").read_text())
    print("\nPaired AUC difference vs ME21:")
    print(paired_frame.to_string(index=False))


if __name__ == "__main__":
    main()
