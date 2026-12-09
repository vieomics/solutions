#!/usr/bin/env python
"""Reproduce the published model exactly as described (with fatal code bugs fixed).

This script deliberately keeps the authors' design choices:

* the released 439-feature list,
* the provided `Cohort` train/test split,
* XGBoost with learning_rate=0.1, max_depth=3, n_estimators=1000,
* the paper's 0.88 cutoff,
* the external-validation table.

It is the reference point for the corrected pipeline, not the corrected
analysis.  The train score is cross-validated (out-of-fold), because the
resubstitution score is 1.0 and is not informative.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict, cross_val_score
from sklearn.svm import SVC
from sklearn.tree import DecisionTreeClassifier
from xgboost import XGBClassifier

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    RESULTS,
    ensure_dirs,
    evaluate_scores,
    load_discovery,
    load_published_features,
    load_validation,
    sens_spec,
    subset_auc,
    threshold_at_specificity,
    write_json,
    write_markdown_table,
)

SEED = 1
PAPER_CUTOFF = 0.88


def main() -> None:
    ensure_dirs()
    discovery = load_discovery()
    validation = load_validation()
    features = load_published_features()

    train = discovery[discovery["Cohort"] == "train"].reset_index(drop=True)
    test = discovery[discovery["Cohort"] == "test"].reset_index(drop=True)

    X_train, y_train = train[features].to_numpy(), train["Label"].to_numpy()
    X_test, y_test = test[features].to_numpy(), test["Label"].to_numpy()
    X_val, y_val = validation[features].to_numpy(), validation["Label"].to_numpy()

    params = dict(
        learning_rate=0.1,
        max_depth=3,
        n_estimators=1000,
        objective="binary:logistic",
        random_state=SEED,
        n_jobs=4,
    )
    cv = StratifiedKFold(n_splits=10, shuffle=True, random_state=SEED)

    # Ten-fold out-of-fold predictions on the training split.
    oof = cross_val_predict(XGBClassifier(**params), X_train, y_train, cv=cv, method="predict_proba")[:, 1]

    model = XGBClassifier(**params).fit(X_train, y_train)
    train_resub = model.predict_proba(X_train)[:, 1]
    test_score = model.predict_proba(X_test)[:, 1]
    val_score = model.predict_proba(X_val)[:, 1]

    oof_threshold = threshold_at_specificity(y_train, oof, target=0.95)

    cohorts = {
        "train_oof": evaluate_scores(y_train, oof, threshold=oof_threshold),
        "train_resubstitution": evaluate_scores(y_train, train_resub, threshold=PAPER_CUTOFF),
        "test": evaluate_scores(y_test, test_score, threshold=PAPER_CUTOFF),
        "validation": evaluate_scores(y_val, val_score, threshold=PAPER_CUTOFF),
    }

    # Also report test/validation at the cutoff chosen from training OOF.
    cohorts["test_at_oof_cutoff"] = evaluate_scores(y_test, test_score, threshold=oof_threshold)
    cohorts["validation_at_oof_cutoff"] = evaluate_scores(y_val, val_score, threshold=oof_threshold)

    subsets = {
        "train": {
            "BC_vs_benign": subset_auc(train, oof, "Benign"),
            "BC_vs_healthy": subset_auc(train, oof, "Healthy"),
        },
        "test": {
            "BC_vs_benign": subset_auc(test, test_score, "Benign"),
            "BC_vs_healthy": subset_auc(test, test_score, "Healthy"),
        },
        "validation": {"BC_vs_benign": subset_auc(validation, val_score, "Benign")},
    }

    # Reproduce the algorithm comparison behind Additional file Fig. S1.
    algorithms = {
        "LogisticRegression": LogisticRegression(max_iter=5000),
        "SVM": SVC(),
        "DecisionTree": DecisionTreeClassifier(random_state=SEED),
        "RandomForest": RandomForestClassifier(n_estimators=100, random_state=SEED),
        "XGBoost": XGBClassifier(random_state=SEED, n_jobs=4),
    }
    algorithm_scores = {}
    for name, estimator in algorithms.items():
        scores = cross_val_score(estimator, X_train, y_train, cv=cv, scoring="roc_auc", n_jobs=1)
        algorithm_scores[name] = {
            "mean_auc": float(scores.mean()),
            "std_auc": float(scores.std()),
            "fold_auc": scores.tolist(),
        }

    metrics = {
        "design": "published 439 features, provided split, paper XGBoost parameters, paper cutoff 0.88",
        "n_features": len(features),
        "params": params,
        "paper_cutoff": PAPER_CUTOFF,
        "oof_cutoff_for_95pct_specificity": oof_threshold,
        "cohorts": cohorts,
        "subset_auc": subsets,
        "algorithm_comparison_cv_auc": algorithm_scores,
        "warning": (
            "The provided split is a class-blocked temporal split, not the random split claimed in the paper. "
            "See results/audit.md."
        ),
    }
    write_json(RESULTS / "paper_metrics.json", metrics)

    predictions = pd.concat(
        [
            pd.DataFrame(
                {
                    "Patient": train["Patient ID"],
                    "Cohort": "train",
                    "Class": train["Class"],
                    "Label": y_train,
                    "score": oof,
                    "score_oof": oof,
                    "score_resubstitution": train_resub,
                }
            ),
            pd.DataFrame(
                {
                    "Patient": test["Patient ID"],
                    "Cohort": "test",
                    "Class": test["Class"],
                    "Label": y_test,
                    "score": test_score,
                    "score_oof": np.nan,
                    "score_resubstitution": test_score,
                }
            ),
            pd.DataFrame(
                {
                    "Patient": validation["Patient"],
                    "Cohort": "validation",
                    "Class": validation["Class"],
                    "Label": y_val,
                    "score": val_score,
                    "score_oof": np.nan,
                    "score_resubstitution": val_score,
                }
            ),
        ],
        ignore_index=True,
    )
    predictions.to_csv(RESULTS / "paper_predictions.csv", index=False)

    rows = []
    for name, values in cohorts.items():
        rows.append(
            {
                "cohort": name,
                "n": values["n"],
                "AUC (95% CI)": f"{values['auc']:.3f} ({values['auc_ci'][0]:.3f}-{values['auc_ci'][1]:.3f})",
                "threshold": f"{values['threshold']:.3f}",
                "sensitivity": f"{values['sensitivity']:.3f}",
                "specificity": f"{values['specificity']:.3f}",
            }
        )
    write_markdown_table(
        RESULTS / "paper_metrics.md",
        rows,
        ["cohort", "n", "AUC (95% CI)", "threshold", "sensitivity", "specificity"],
    )

    print((RESULTS / "paper_metrics.md").read_text())
    print("\nAUC by comparison:")
    for cohort, values in subsets.items():
        for comparison, result in values.items():
            print(f"  {cohort:10s} {comparison:14s} {result['auc']:.3f}")
    print("\nAlgorithm comparison (10-fold CV AUC):")
    for name, values in algorithm_scores.items():
        print(f"  {name:20s} {values['mean_auc']:.3f} +/- {values['std_auc']:.3f}")


if __name__ == "__main__":
    main()
