#!/usr/bin/env python
"""Figures for the blog benchmark."""

from __future__ import annotations

import ast
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIGURES, RESULTS, ensure_dirs  # noqa: E402

plt.rcParams.update({"figure.dpi": 150, "savefig.bbox": "tight", "font.size": 9})

FAMILY_ORDER = ["CNA", "T_CNA", "TMD", "ME21", "EM", "other"]
FAMILY_COLORS = {
    "CNA": "#ff7f0e",
    "T_CNA": "#2ca02c",
    "TMD": "#d62728",
    "ME21": "#1f77b4",
    "EM": "#9467bd",
    "other": "#7f7f7f",
}


def family_ablation() -> None:
    frame = pd.read_csv(RESULTS / "blog_family_ablation.csv")
    single = ["CNA", "T_CNA", "TMD", "ME21", "EM"]
    combos = ["CNA+T_CNA", "TMD+ME21+EM", "ALL"]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2), sharey=True)

    combo_colors = {
        "CNA+T_CNA": "#6a3d9a",
        "TMD+ME21+EM": "#e31a1c",
        "ALL": "#33a02c",
    }
    for panel, (ax, groups, title) in enumerate(
        [(axes[0], single, "Single assay families"), (axes[1], combos, "Combinations")]
    ):
        for group in groups:
            sub = frame[frame["group"] == group].sort_values("k")
            ax.errorbar(
                sub["k"],
                sub["auc_mean"],
                yerr=sub["auc_sd"],
                marker="o",
                markersize=4,
                capsize=3,
                linewidth=1.4,
                label=group,
                color=combo_colors.get(group) if panel == 1 else None,
            )
        ax.set_xscale("log")
        ax.set_xlabel("Top-k features (selected inside each fold)")
        ax.set_title(title)
        ax.grid(alpha=0.25)
        ax.legend(
            frameon=False,
            fontsize=7,
            ncol=5 if panel == 0 else 3,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.28),
        )
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("AUC (repeated 5-fold CV)")
    fig.suptitle("How many features and which assay family?", y=1.03)
    fig.tight_layout()
    fig.savefig(FIGURES / "blog_family_ablation.png")
    plt.close(fig)


def matched_k() -> None:
    frame = pd.read_csv(RESULTS / "blog_matched_k.csv").sort_values("auc_mean", ascending=False)
    x = np.arange(len(frame))
    width = 0.36
    fig, ax = plt.subplots(figsize=(9.0, 4.0))
    ax.bar(x - width / 2, frame["auc_mean"], width, yerr=frame["auc_sd"], label="AUC", color="#1f78b4", capsize=3)
    ax.bar(
        x + width / 2,
        frame["sensitivity_mean"],
        width,
        yerr=frame["sensitivity_sd"],
        label="Sensitivity at 95% specificity",
        color="#33a02c",
        capsize=3,
    )
    ax.set_xticks(x)
    ax.set_xticklabels(frame["group"], rotation=20, ha="right")
    ax.set_ylim(0.0, 1.0)
    ax.set_ylabel("Value")
    k = int(frame["k"].iloc[0])
    ax.set_title(f"Same ~{k}-feature budget: single assay vs combinations")
    ax.legend(frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.28))
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "blog_matched_k.png")
    plt.close(fig)


def fair_comparison() -> None:
    frame = pd.read_csv(RESULTS / "blog_full_feature_comparison.csv")
    frame = frame.sort_values("auc", ascending=False).reset_index(drop=True)
    reference = frame[frame["group"] == "ME21"].iloc[0]
    x = np.arange(len(frame))

    def errors(column):
        low = np.array([ast.literal_eval(v)[0] for v in frame[column]])
        high = np.array([ast.literal_eval(v)[1] for v in frame[column]])
        values = frame[column.replace("_ci", "")].to_numpy()
        return np.vstack([values - low, high - values])

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.4), sharex=True)
    labels = [f"{row.group}\n({int(row.n_features)} features)" for row in frame.itertuples()]

    axes[0].bar(
        x,
        frame["auc"],
        yerr=errors("auc_ci"),
        capsize=3,
        color=["#d95f0e" if g == "ALL" else "#1f78b4" for g in frame["group"]],
    )
    axes[0].axhline(reference["auc"], color="black", linestyle="--", linewidth=1)
    axes[0].text(len(frame) - 0.5, reference["auc"] + 0.01, "ME21", ha="right", fontsize=8)
    axes[0].set_ylabel("AUC")
    axes[0].set_title("AUC with the full feature set of each assay/combination")
    axes[0].set_ylim(0.65, 1.0)

    axes[1].bar(
        x,
        frame["sensitivity"],
        yerr=errors("sensitivity_ci"),
        capsize=3,
        color=["#d95f0e" if g == "ALL" else "#33a02c" for g in frame["group"]],
    )
    axes[1].axhline(reference["sensitivity"], color="black", linestyle="--", linewidth=1)
    axes[1].text(len(frame) - 0.5, reference["sensitivity"] + 0.02, "ME21", ha="right", fontsize=8)
    axes[1].set_ylabel("Sensitivity at 95% specificity")
    axes[1].set_title("Operating point at 95% specificity")
    axes[1].set_ylim(0.0, 1.0)

    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=25, ha="right", fontsize=7)
        ax.grid(axis="y", alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Single assay vs combinations: no fixed feature cap", y=1.02)
    fig.tight_layout()
    fig.savefig(FIGURES / "blog_fair_comparison.png")
    plt.close(fig)


def model_comparison() -> None:
    frame = pd.read_csv(RESULTS / "blog_model_comparison.csv").sort_values("auc_mean", ascending=False)
    x = np.arange(len(frame))
    width = 0.36
    fig, ax = plt.subplots(figsize=(9.0, 4.0))
    ax.bar(x - width / 2, frame["auc_mean"], width, yerr=frame["auc_sd"], label="AUC", color="#1f78b4", capsize=3)
    ax.bar(
        x + width / 2,
        frame["sensitivity_mean"],
        width,
        yerr=frame["sensitivity_sd"],
        label="Sensitivity at 95% specificity",
        color="#33a02c",
        capsize=3,
    )
    ax.set_xticks(x)
    ax.set_xticklabels(frame["model"], rotation=20, ha="right")
    ax.set_ylim(0.3, 1.0)
    ax.set_ylabel("Value")
    ax.set_title(f"Model comparison on {frame.iloc[0]['group']}, k={int(frame.iloc[0]['k'])}")
    ax.legend(frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.28))
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "blog_model_comparison.png")
    plt.close(fig)


def importance_family() -> None:
    frame = pd.read_csv(RESULTS / "blog_importance_family.csv")
    pivot = (
        frame.pivot_table(index="source", columns="family", values="count", fill_value=0)
        .reindex(columns=FAMILY_ORDER, fill_value=0)
    )
    totals = pivot.sum(axis=1)
    share = pivot.div(totals, axis=0)
    desired = ["Published 439", "Corrected stable", "XGB top 20", "XGB top 50", "XGB top 100"]
    share = share.reindex([s for s in desired if s in share.index])

    fig, ax = plt.subplots(figsize=(9.0, 3.8))
    left = np.zeros(len(share))
    for family in FAMILY_ORDER:
        values = share[family].to_numpy()
        ax.barh(share.index, values, left=left, color=FAMILY_COLORS[family], label=family)
        left += values
    ax.set_xlim(0, 1)
    ax.set_xlabel("Share of selected features")
    ax.set_title("Which assay families dominate the feature ranking?")
    ax.legend(frameon=False, ncol=6, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIGURES / "blog_importance_family.png")
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    family_ablation()
    matched_k()
    fair_comparison()
    model_comparison()
    importance_family()
    print("blog figures written to", FIGURES)


if __name__ == "__main__":
    main()
