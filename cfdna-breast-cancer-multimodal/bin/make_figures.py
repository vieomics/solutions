#!/usr/bin/env python
"""Figures for the audit and the corrected model."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import joblib
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pipeline_components  # noqa: F401,E402  (needed to unpickle CorrelationPruner)
from common import FIGURES, RESULTS, ensure_dirs, feature_columns, load_discovery, load_validation, patient_number  # noqa: E402

plt.rcParams.update({"figure.dpi": 150, "savefig.bbox": "tight", "font.size": 9})


def load_json(path: Path) -> dict:
    return json.loads(path.read_text())


def roc_panel(ax, predictions: pd.DataFrame, cohort: str, label: str, color: str) -> None:
    sub = predictions[predictions["Cohort"] == cohort]
    score_column = "score" if "score" in sub.columns else "score_resubstitution"
    fpr, tpr, _ = roc_curve(sub["Label"], sub[score_column])
    from sklearn.metrics import roc_auc_score

    auc = roc_auc_score(sub["Label"], sub[score_column])
    ax.plot(fpr, tpr, label=f"{label} (AUC {auc:.3f})", color=color, linewidth=2)


def figure_split_audit() -> None:
    discovery = load_discovery()
    audit = load_json(RESULTS / "audit.json")
    discovery = discovery.copy()
    discovery["pid"] = patient_number(discovery["Patient ID"])
    colors = {"train": "#2c7fb8", "test": "#d95f0e"}

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [1.4, 1]})
    ax = axes[0]
    # Three proper categorical rows; train and test are offset slightly so the
    # two cohorts are distinguishable even when they overlap in x.
    y_positions = {"Healthy": 0.0, "Benign": 1.0, "BC": 2.0}
    offsets = {"train": -0.13, "test": 0.13}
    for cohort, marker in [("train", "o"), ("test", "s")]:
        for cls, y in y_positions.items():
            sub = discovery[(discovery["Cohort"] == cohort) & (discovery["Class"] == cls)]
            ax.scatter(
                sub["pid"],
                [y + offsets[cohort]] * len(sub),
                s=14,
                marker=marker,
                color=colors[cohort],
                label=cohort if cls == "BC" else None,
                alpha=0.8,
            )
    ax.set_yticks([0.0, 1.0, 2.0])
    ax.set_yticklabels(["Healthy", "Benign", "BC"])
    for label in ax.get_yticklabels():
        label.set_horizontalalignment("left")
    ax.tick_params(axis="y", length=0, pad=55)
    ax.set_ylim(-0.6, 2.6)
    ax.set_xlabel("Patient number")
    ax.set_title("Released split is class-blocked, not random")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        frameon=False,
        ncol=2,
    )
    ax.spines[["top", "right", "left"]].set_visible(False)

    ax = axes[1]
    split = audit["split"]
    labels = ["all", "BC", "Benign", "Healthy"]
    values = [
        split["adversarial_auc_overall"],
        split["adversarial_auc_within_class"]["BC"],
        split["adversarial_auc_within_class"]["Benign"],
        split["adversarial_auc_within_class"]["Healthy"],
    ]
    bars = ax.bar(labels, values, color=["#6a51a3", "#bcbddc", "#bcbddc", "#bcbddc"])
    ax.axhline(0.5, color="black", linestyle="--", linewidth=1)
    ax.set_ylim(0.4, 1.0)
    ax.set_ylabel("Adversarial AUC")
    ax.set_title("Train vs test is predictable")
    for bar, value in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, value + 0.015, f"{value:.2f}", ha="center", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "split_audit.png")
    plt.close(fig)


def figure_roc() -> None:
    paper = pd.read_csv(RESULTS / "paper_predictions.csv")
    corrected = pd.read_csv(RESULTS / "corrected_predictions.csv")
    fig, ax = plt.subplots(figsize=(5.2, 4.8))
    roc_panel(ax, paper, "test", "Published model, released test split", "#1f78b4")
    roc_panel(ax, paper, "validation", "Published model, external validation", "#33a02c")
    roc_panel(ax, corrected, "discovery_nested_oof", "Corrected nested CV, discovery", "#e31a1c")
    roc_panel(ax, corrected, "random_holdout_test", "Corrected model, random holdout", "#ff7f00")
    roc_panel(ax, corrected, "external_validation", "Corrected model, external validation", "#6a3d9a")
    ax.plot([0, 1], [0, 1], linestyle="--", color="grey", linewidth=1)
    ax.set_xlabel("1 - specificity")
    ax.set_ylabel("Sensitivity")
    ax.set_title("ROC curves")
    ax.legend(loc="lower right", fontsize=7, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "roc_comparison.png")
    plt.close(fig)


def figure_performance_summary() -> None:
    paper = load_json(RESULTS / "paper_metrics.json")
    corrected = load_json(RESULTS / "corrected_metrics.json")
    rows = [
        ("Published test", paper["cohorts"]["test"]),
        ("Published validation", paper["cohorts"]["validation"]),
        ("Corrected nested CV", corrected["nested_cv_full_discovery"]),
        ("Corrected random test", corrected["random_holdout"]["test"]),
        ("Corrected external", corrected["external_validation"]),
    ]
    labels = [r[0] for r in rows]
    auc = [r[1]["auc"] for r in rows]
    sens = [r[1]["sensitivity"] for r in rows]
    spec = [r[1]["specificity"] for r in rows]
    x = np.arange(len(rows))
    width = 0.26
    fig, ax = plt.subplots(figsize=(8.6, 3.8))
    ax.bar(x - width, auc, width, label="AUC", color="#1f78b4")
    ax.bar(x, sens, width, label="Sensitivity", color="#33a02c")
    ax.bar(x + width, spec, width, label="Specificity", color="#e31a1c")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=18, ha="right")
    ax.set_ylim(0.5, 1.02)
    ax.set_ylabel("Value")
    ax.set_title("Published vs leakage-free performance")
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.32))
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "performance_summary.png", bbox_inches="tight")
    plt.close(fig)


def figure_feature_families() -> None:
    from common import feature_family, load_published_features

    published = load_published_features()
    stable_path = RESULTS / "corrected_stable_features.csv"
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    pub_counts = pd.Series([feature_family(f) for f in published]).value_counts()
    order = ["CNA", "T_CNA", "TMD", "ME21", "EM", "other"]
    pub_counts = pub_counts.reindex(order, fill_value=0)
    x = np.arange(len(order))
    ax.bar(x - 0.18, pub_counts.values, 0.36, label="Published 439", color="#7570b3")
    if stable_path.exists():
        stable = pd.read_csv(stable_path, index_col=0)
        stable_counts = pd.Series([feature_family(f) for f in stable.index]).value_counts().reindex(order, fill_value=0)
        ax.bar(x + 0.18, stable_counts.values, 0.36, label="Corrected stable", color="#1b9e77")
    ax.set_xticks(x)
    ax.set_xticklabels(order)
    ax.set_ylabel("Features")
    ax.set_title("Feature families")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "feature_families.png")
    plt.close(fig)


def figure_shap() -> None:
    model_path = RESULTS / "corrected_model.joblib"
    if not model_path.exists():
        return
    import shap

    discovery = load_discovery()
    features = feature_columns(discovery)
    model = joblib.load(model_path)
    prune = model.named_steps["prune"]
    select = model.named_steps["select"]
    X = select.transform(prune.transform(discovery[features].to_numpy()))
    names = np.asarray(features, dtype=object)[prune.support_]
    names = names[select.get_support()]
    explainer = shap.TreeExplainer(model.named_steps["classifier"])
    values = explainer.shap_values(X)
    mean_abs = np.abs(values).mean(axis=0)
    top = np.argsort(mean_abs)[-20:][::-1]
    top_names = names[top]
    top_values = mean_abs[top]
    table = pd.DataFrame({"feature": top_names, "mean_abs_shap": top_values})
    table.to_csv(RESULTS / "shap_top20.csv", index=False)

    from common import feature_family

    color_map = {
        "CNA": "#ff7f0e",
        "T_CNA": "#2ca02c",
        "TMD": "#d62728",
        "ME21": "#1f77b4",
        "EM": "#9467bd",
        "other": "#7f7f7f",
    }
    fig, ax = plt.subplots(figsize=(6.2, 5.0))
    y = np.arange(len(top_names))
    ax.barh(y, top_values, color=[color_map[feature_family(n)] for n in top_names])
    ax.set_yticks(y)
    ax.set_yticklabels(top_names, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Mean |SHAP value|")
    ax.set_title("Corrected model: top 20 features")
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "shap_top20.png")
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    figure_split_audit()
    figure_roc()
    figure_performance_summary()
    figure_feature_families()
    figure_shap()
    print("figures written to", FIGURES)


if __name__ == "__main__":
    main()
