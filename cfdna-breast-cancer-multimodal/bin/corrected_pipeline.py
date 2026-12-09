#!/usr/bin/env python
"""Leakage-free re-analysis of the cfDNA breast-cancer model.

What is corrected relative to the published design:

1. The discovery cohort is re-split with a *stratified random* split.  The
   released split is a class-blocked temporal split (see results/audit.md).
2. Feature selection (correlation pruning + SelectKBest) is refit inside every
   cross-validation training fold.  No test sample influences selection.
3. Hyperparameters are tuned in an inner loop (nested CV), so the outer
   performance estimate is not contaminated by model selection.
4. The decision threshold is chosen from out-of-fold training predictions at a
   target specificity of 95%, then applied unchanged to test and external
   validation.
5. The external validation table is used only for final evaluation.
"""

from __future__ import annotations

import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold, train_test_split
from sklearn.pipeline import Pipeline
from xgboost import XGBClassifier

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    RESULTS,
    ensure_dirs,
    evaluate_scores,
    feature_columns,
    load_discovery,
    load_validation,
    subset_auc,
    threshold_at_specificity,
    write_json,
    write_markdown_table,
)
from pipeline_components import (  # noqa: E402
    CORR_THRESHOLD,
    K_BEST,
    PARAM_GRID,
    SEED,
    make_pipeline,
    selected_names,
)

TARGET_SPECIFICITY = 0.95
N_OUTER = 5
N_INNER = 3

FIXED_PARAMS = dict(
    n_estimators=1000,
    max_depth=3,
    learning_rate=0.1,
    objective="binary:logistic",
    random_state=SEED,
    n_jobs=1,
)


def nested_oof(X: np.ndarray, y: np.ndarray, random_state: int = SEED) -> tuple[np.ndarray, list[dict]]:
    outer = StratifiedKFold(n_splits=N_OUTER, shuffle=True, random_state=random_state)
    oof = np.zeros(len(y), dtype=float)
    folds = []
    for fold, (train_idx, valid_idx) in enumerate(outer.split(X, y), start=1):
        inner = StratifiedKFold(n_splits=N_INNER, shuffle=True, random_state=random_state + fold)
        search = GridSearchCV(
            make_pipeline(random_state),
            PARAM_GRID,
            cv=inner,
            scoring="roc_auc",
            n_jobs=1,
            error_score=0.0,
        )
        search.fit(X[train_idx], y[train_idx])
        oof[valid_idx] = search.predict_proba(X[valid_idx])[:, 1]
        folds.append(
            {
                "fold": fold,
                "n_train": int(len(train_idx)),
                "n_valid": int(len(valid_idx)),
                "best_params": {k.replace("classifier__", ""): v for k, v in search.best_params_.items()},
                "best_inner_auc": float(search.best_score_),
                "valid_auc": float(roc_auc_score(y[valid_idx], oof[valid_idx])),
            }
        )
    return oof, folds


def fit_final(X: np.ndarray, y: np.ndarray, random_state: int = SEED) -> tuple[Pipeline, dict, float]:
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=random_state)
    search = GridSearchCV(
        make_pipeline(random_state),
        PARAM_GRID,
        cv=cv,
        scoring="roc_auc",
        n_jobs=1,
        error_score=0.0,
    )
    search.fit(X, y)
    model = search.best_estimator_  # already refitted on the full training set
    params = {k.replace("classifier__", ""): v for k, v in search.best_params_.items()}
    return model, params, float(search.best_score_)


def fit_fixed(X: np.ndarray, y: np.ndarray) -> Pipeline:
    pipeline = make_pipeline(SEED)
    pipeline.set_params(
        classifier__n_estimators=FIXED_PARAMS["n_estimators"],
        classifier__max_depth=FIXED_PARAMS["max_depth"],
        classifier__learning_rate=FIXED_PARAMS["learning_rate"],
    )
    pipeline.fit(X, y)
    return pipeline


def summarise_cohort(name: str, y: np.ndarray, score: np.ndarray, threshold: float) -> dict:
    values = evaluate_scores(y, score, threshold=threshold)
    values["cohort"] = name
    return values


def checkpoint(metrics: dict) -> None:
    """Persist completed sections so a late failure does not lose the run."""
    write_json(RESULTS / "corrected_metrics_partial.json", metrics)


def main() -> None:
    ensure_dirs()
    discovery = load_discovery()
    validation = load_validation()
    features = feature_columns(discovery)

    y_all = discovery["Label"].to_numpy()
    X_all = discovery[features].to_numpy()
    X_val = validation[features].to_numpy()
    y_val = validation["Label"].to_numpy()

    metrics: dict[str, object] = {
        "design": (
            "stratified random splits, nested CV, feature selection inside folds, "
            "threshold from OOF training predictions at 95% specificity"
        ),
        "settings": {
            "seed": SEED,
            "target_specificity": TARGET_SPECIFICITY,
            "outer_folds": N_OUTER,
            "inner_folds": N_INNER,
            "k_best": K_BEST,
            "correlation_threshold": CORR_THRESHOLD,
            "param_grid": PARAM_GRID,
        },
    }

    # 1. Honest cross-validated estimate on the whole discovery cohort.
    print("nested CV on full discovery ...", flush=True)
    oof_all, folds_all = nested_oof(X_all, y_all)
    threshold_all = threshold_at_specificity(y_all, oof_all, TARGET_SPECIFICITY)
    metrics["nested_cv_full_discovery"] = summarise_cohort("nested_cv_full_discovery", y_all, oof_all, threshold_all)
    metrics["nested_cv_full_discovery"]["folds"] = folds_all
    metrics["nested_cv_full_discovery"]["threshold"] = threshold_all
    metrics["nested_cv_full_discovery"]["subset_auc"] = {
        "BC_vs_benign": subset_auc(discovery, oof_all, "Benign"),
        "BC_vs_healthy": subset_auc(discovery, oof_all, "Healthy"),
    }
    checkpoint(metrics)

    # 2. Corrected analysis on the paper's (non-random) split, for comparison.
    print("nested CV on the paper split ...", flush=True)
    train_paper = discovery[discovery["Cohort"] == "train"].reset_index(drop=True)
    test_paper = discovery[discovery["Cohort"] == "test"].reset_index(drop=True)
    Xt, yt = train_paper[features].to_numpy(), train_paper["Label"].to_numpy()
    Xs, ys = test_paper[features].to_numpy(), test_paper["Label"].to_numpy()
    oof_paper, folds_paper = nested_oof(Xt, yt)
    thr_paper = threshold_at_specificity(yt, oof_paper, TARGET_SPECIFICITY)
    model_paper, params_paper, inner_paper = fit_final(Xt, yt)
    score_paper = model_paper.predict_proba(Xs)[:, 1]
    metrics["paper_split_corrected"] = {
        "train_oof": summarise_cohort("paper_split_train_oof", yt, oof_paper, thr_paper),
        "test": summarise_cohort("paper_split_test", ys, score_paper, thr_paper),
        "threshold": thr_paper,
        "best_params": params_paper,
        "best_inner_auc": inner_paper,
        "folds": folds_paper,
        "subset_auc_test": {
            "BC_vs_benign": subset_auc(test_paper, score_paper, "Benign"),
            "BC_vs_healthy": subset_auc(test_paper, score_paper, "Healthy"),
        },
    }
    checkpoint(metrics)

    # 3. Primary corrected result: stratified random holdout.
    print("stratified random holdout ...", flush=True)
    train_rand, test_rand = train_test_split(
        discovery,
        test_size=255,
        stratify=discovery["Class"],
        random_state=SEED,
    )
    train_rand = train_rand.reset_index(drop=True)
    test_rand = test_rand.reset_index(drop=True)
    Xr, yr = train_rand[features].to_numpy(), train_rand["Label"].to_numpy()
    Xrt, yrt = test_rand[features].to_numpy(), test_rand["Label"].to_numpy()
    oof_rand, folds_rand = nested_oof(Xr, yr)
    thr_rand = threshold_at_specificity(yr, oof_rand, TARGET_SPECIFICITY)
    model_rand, params_rand, inner_rand = fit_final(Xr, yr)
    score_rand = model_rand.predict_proba(Xrt)[:, 1]
    metrics["random_holdout"] = {
        "train_oof": summarise_cohort("random_train_oof", yr, oof_rand, thr_rand),
        "test": summarise_cohort("random_test", yrt, score_rand, thr_rand),
        "threshold": thr_rand,
        "best_params": params_rand,
        "best_inner_auc": inner_rand,
        "folds": folds_rand,
        "subset_auc_test": {
            "BC_vs_benign": subset_auc(test_rand, score_rand, "Benign"),
            "BC_vs_healthy": subset_auc(test_rand, score_rand, "Healthy"),
        },
    }
    checkpoint(metrics)

    # 4. Repeated random holdouts with fixed hyperparameters, to show how much
    #    the result depends on which samples land in the test set.
    print("repeated random holdouts ...", flush=True)
    repeats = []
    for offset in range(5):
        seed = SEED + offset
        tr, te = train_test_split(
            discovery,
            test_size=255,
            stratify=discovery["Class"],
            random_state=seed,
        )
        tr, te = tr.reset_index(drop=True), te.reset_index(drop=True)
        Xtr, ytr = tr[features].to_numpy(), tr["Label"].to_numpy()
        Xte, yte = te[features].to_numpy(), te["Label"].to_numpy()
        # OOF threshold from a 5-fold CV on the training split.
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        oof = np.zeros(len(ytr), dtype=float)
        for fold_train, fold_valid in cv.split(Xtr, ytr):
            model = fit_fixed(Xtr[fold_train], ytr[fold_train])
            oof[fold_valid] = model.predict_proba(Xtr[fold_valid])[:, 1]
        thr = threshold_at_specificity(ytr, oof, TARGET_SPECIFICITY)
        final = fit_fixed(Xtr, ytr)
        score = final.predict_proba(Xte)[:, 1]
        values = evaluate_scores(yte, score, threshold=thr)
        values["seed"] = seed
        repeats.append(values)
    metrics["random_holdout_repeats_fixed_params"] = repeats
    metrics["random_holdout_repeats_summary"] = {
        "auc_mean": float(np.mean([r["auc"] for r in repeats])),
        "auc_sd": float(np.std([r["auc"] for r in repeats], ddof=1)),
        "sensitivity_mean": float(np.mean([r["sensitivity"] for r in repeats])),
        "sensitivity_sd": float(np.std([r["sensitivity"] for r in repeats], ddof=1)),
        "specificity_mean": float(np.mean([r["specificity"] for r in repeats])),
        "specificity_sd": float(np.std([r["specificity"] for r in repeats], ddof=1)),
    }
    checkpoint(metrics)

    # 5. External validation with a model trained on all discovery samples.
    print("external validation ...", flush=True)
    model_full, params_full, inner_full = fit_final(X_all, y_all)
    score_val = model_full.predict_proba(X_val)[:, 1]
    metrics["external_validation"] = summarise_cohort("external_validation", y_val, score_val, threshold_all)
    metrics["external_validation"]["best_params"] = params_full
    metrics["external_validation"]["best_inner_auc"] = inner_full
    metrics["external_validation"]["subset_auc"] = {"BC_vs_benign": subset_auc(validation, score_val, "Benign")}
    checkpoint(metrics)

    # 6. Stability selection on the full discovery cohort for interpretation.
    print("stability selection ...", flush=True)
    kf = StratifiedKFold(n_splits=10, shuffle=True, random_state=SEED)
    counts = pd.Series(0, index=features, dtype=int)
    for fold_train, _ in kf.split(X_all, y_all):
        selector = SelectKBest(score_func=f_classif, k=K_BEST).fit(X_all[fold_train], y_all[fold_train])
        counts.iloc[selector.get_support(indices=True)] += 1
    stable = counts[counts >= 8].sort_values(ascending=False)
    stable.rename("folds_selected").to_csv(RESULTS / "corrected_stable_features.csv", header=True)
    metrics["stability_selection"] = {
        "folds": 10,
        "k_best": K_BEST,
        "min_folds": 8,
        "n_stable": int(len(stable)),
        "family_counts": {
            family: int(sum(1 for f in stable.index if _family(f) == family))
            for family in ["CNA", "T_CNA", "TMD", "ME21", "EM"]
        },
    }
    checkpoint(metrics)

    # 7. Persist predictions and the final model.
    predictions = pd.concat(
        [
            pd.DataFrame(
                {
                    "Patient": discovery["Patient ID"],
                    "Cohort": "discovery_nested_oof",
                    "Class": discovery["Class"],
                    "Label": y_all,
                    "score": oof_all,
                }
            ),
            pd.DataFrame(
                {
                    "Patient": test_rand["Patient ID"],
                    "Cohort": "random_holdout_test",
                    "Class": test_rand["Class"],
                    "Label": yrt,
                    "score": score_rand,
                }
            ),
            pd.DataFrame(
                {
                    "Patient": test_paper["Patient ID"],
                    "Cohort": "paper_split_test",
                    "Class": test_paper["Class"],
                    "Label": ys,
                    "score": score_paper,
                }
            ),
            pd.DataFrame(
                {
                    "Patient": validation["Patient"],
                    "Cohort": "external_validation",
                    "Class": validation["Class"],
                    "Label": y_val,
                    "score": score_val,
                }
            ),
        ],
        ignore_index=True,
    )
    predictions.to_csv(RESULTS / "corrected_predictions.csv", index=False)
    joblib.dump(model_full, RESULTS / "corrected_model.joblib")

    metrics["final_model"] = {
        "n_features_selected": len(selected_names(model_full, features)),
        "selected_features": selected_names(model_full, features),
        "best_params": params_full,
    }
    write_json(RESULTS / "corrected_metrics.json", metrics)

    rows = []
    for key, label in [
        ("nested_cv_full_discovery", "nested CV, full discovery"),
        ("paper_split_corrected", "corrected model, paper split (test)"),
        ("random_holdout", "corrected model, random holdout (test)"),
        ("external_validation", "external validation"),
    ]:
        entry = metrics[key]
        if key in {"paper_split_corrected", "random_holdout"}:
            entry = entry["test"]
        rows.append(
            {
                "analysis": label,
                "n": entry["n"],
                "AUC (95% CI)": f"{entry['auc']:.3f} ({entry['auc_ci'][0]:.3f}-{entry['auc_ci'][1]:.3f})",
                "threshold": f"{entry['threshold']:.3f}",
                "sensitivity": f"{entry['sensitivity']:.3f}",
                "specificity": f"{entry['specificity']:.3f}",
            }
        )
    summary = metrics["random_holdout_repeats_summary"]
    rows.append(
        {
            "analysis": "5 random holdouts, mean +/- sd",
            "n": 255,
            "AUC (95% CI)": f"{summary['auc_mean']:.3f} +/- {summary['auc_sd']:.3f}",
            "threshold": "",
            "sensitivity": f"{summary['sensitivity_mean']:.3f} +/- {summary['sensitivity_sd']:.3f}",
            "specificity": f"{summary['specificity_mean']:.3f} +/- {summary['specificity_sd']:.3f}",
        }
    )
    write_markdown_table(
        RESULTS / "corrected_metrics.md",
        rows,
        ["analysis", "n", "AUC (95% CI)", "threshold", "sensitivity", "specificity"],
    )
    print((RESULTS / "corrected_metrics.md").read_text())


def _family(name: str) -> str:
    if name.startswith("T_CNA_"):
        return "T_CNA"
    if name.startswith("CNA_"):
        return "CNA"
    if name.startswith("TMD_"):
        return "TMD"
    if name.startswith("ME"):
        return "ME21"
    if name.startswith("MOTIF_END_"):
        return "EM"
    return "other"


if __name__ == "__main__":
    main()
