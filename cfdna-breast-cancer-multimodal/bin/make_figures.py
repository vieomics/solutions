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
from sklearn.decomposition import PCA
from sklearn.metrics import roc_curve
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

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


def figure_pca_split() -> None:
    discovery = load_discovery()
    audit = load_json(RESULTS / "audit.json")
    features = feature_columns(discovery)
    scaled = StandardScaler().fit_transform(discovery[features].to_numpy(dtype=float))
    pca = PCA(n_components=2).fit(scaled)
    scores = pca.transform(scaled)
    explained = pca.explained_variance_ratio_ * 100
    pids = patient_number(discovery["Patient ID"])
    colors = {"train": "#2c7fb8", "test": "#d95f0e"}

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.0))

    ax = axes[0]
    for cohort in ["train", "test"]:
        mask = discovery["Cohort"] == cohort
        ax.scatter(
            scores[mask, 0],
            scores[mask, 1],
            s=16,
            color=colors[cohort],
            alpha=0.75,
            label=cohort,
        )
    ax.set_xlabel(f"PC1 ({explained[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({explained[1]:.1f}% variance)")
    ax.set_title("PCA: only a modest cohort shift")
    ax.set_ylim(-45, 90)  # a few high-PC2 outliers are clipped for visibility
    ax.legend(frameon=True, framealpha=0.9, loc="upper left")
    ax.axhline(0, color="grey", linewidth=0.5, alpha=0.4)
    ax.axvline(0, color="grey", linewidth=0.5, alpha=0.4)
    knn = audit["split"]["knn_adversarial"]
    ax.text(
        0.98,
        0.98,
        f"adversarial AUC {audit['split']['adversarial_auc_overall']:.2f}\n"
        f"k-NN permutation p = {knn['empirical_p']:.4f}",
        transform=ax.transAxes,
        fontsize=7,
        ha="right",
        va="top",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="grey", alpha=0.8),
    )
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    for cohort in ["train", "test"]:
        mask = discovery["Cohort"] == cohort
        ax.scatter(pids[mask], scores[mask, 0], s=16, color=colors[cohort], alpha=0.75, label=cohort)
    ax.set_xlabel("Patient number")
    ax.set_ylabel(f"PC1 ({explained[0]:.1f}% variance)")
    ax.set_title("PC1 tracks the patient/cohort order")
    ax.legend(frameon=False, loc="upper right")
    ax.axhline(0, color="grey", linewidth=0.5, alpha=0.4)
    ax.axvline(260, color="black", linestyle="--", linewidth=0.9)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[2]
    for cohort in ["train", "test"]:
        mask = (discovery["Cohort"] == cohort).to_numpy()
        values = scores[mask, 0]
        ax.hist(values, bins=30, density=True, alpha=0.45, color=colors[cohort], label=cohort)
        ax.axvline(values.mean(), color=colors[cohort], linewidth=1.5, linestyle="--")
    ax.set_xlabel(f"PC1 ({explained[0]:.1f}% variance)")
    ax.set_ylabel("Density")
    ax.set_title("PC1 distribution by cohort")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(FIGURES / "pca_split.png")
    plt.close(fig)


def figure_knn_split() -> None:
    discovery = load_discovery()
    audit = load_json(RESULTS / "audit.json")
    features = feature_columns(discovery)
    cohort = (discovery["Cohort"] == "test").to_numpy(dtype=int)
    scaled = StandardScaler().fit_transform(discovery[features].to_numpy(dtype=float))
    k = 10
    neighbours = (
        NearestNeighbors(n_neighbors=k + 1)
        .fit(scaled)
        .kneighbors(scaled, return_distance=False)[:, 1:]
    )
    same_count = (cohort[neighbours] == cohort[:, None]).sum(axis=1)
    knn = audit["split"]["knn_adversarial"]

    colors = {0: "#2c7fb8", 1: "#d95f0e"}
    labels = {0: "train", 1: "test"}
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.0))

    ax = axes[0]
    bins = np.arange(-0.5, k + 1.5, 1)
    for value in [0, 1]:
        ax.hist(
            same_count[cohort == value],
            bins=bins,
            density=True,
            alpha=0.55,
            color=colors[value],
            label=labels[value],
        )
    ax.axvline(k / 2, color="black", linestyle="--", linewidth=1, label="null (k/2)")
    ax.set_xlabel(f"same-cohort neighbours (of {k})")
    ax.set_ylabel("Density")
    ax.set_title("k-NN: neighbour enrichment")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    composition = np.zeros((2, 2))
    for sample_cohort in [0, 1]:
        mask = cohort == sample_cohort
        for neighbour_cohort in [0, 1]:
            composition[sample_cohort, neighbour_cohort] = (
                cohort[neighbours[mask]] == neighbour_cohort
            ).mean()
    image = ax.imshow(composition, cmap="RdBu_r", vmin=0.3, vmax=0.7)
    for i in range(2):
        for j in range(2):
            ax.text(j, i, f"{composition[i, j]:.2f}", ha="center", va="center", fontsize=10)
    ax.set_xticks([0, 1], ["train", "test"])
    ax.set_yticks([0, 1], ["train", "test"])
    ax.set_xlabel("neighbour cohort")
    ax.set_ylabel("sample cohort")
    ax.set_title("Neighbour composition (null = 0.50)")
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04)

    ax = axes[2]
    observed = knn["observed_same_cohort_fraction"]
    null_mean = knn["null_same_cohort_fraction_mean"]
    null_sd = knn["null_same_cohort_fraction_sd"]
    ax.bar(
        [0, 1],
        [observed, null_mean],
        yerr=[0, null_sd],
        color=["#6a51a3", "#bdbdbd"],
        capsize=5,
    )
    ax.set_xticks([0, 1], ["observed", "random\nassignment"])
    ax.set_ylabel("same-cohort neighbour fraction")
    ax.set_ylim(0.4, 0.7)
    ax.set_title("Observed vs permutation null")
    for i, value in enumerate([observed, null_mean]):
        ax.text(i, value + 0.01, f"{value:.3f}", ha="center", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(FIGURES / "knn_split.png")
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
    figure_knn_split()
    figure_pca_split()
    figure_roc()
    figure_performance_summary()
    figure_feature_families()
    figure_shap()
    print("figures written to", FIGURES)


if __name__ == "__main__":
    main()
