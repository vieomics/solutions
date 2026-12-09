"""Shared helpers for the cfDNA breast-cancer multimodal reproduction."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
# Figures are committed (they are small and are part of the write-up), unlike
# the other generated result tables.
FIGURES = ROOT / "docs" / "figures"


def ensure_dirs() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)


def load_discovery() -> pd.DataFrame:
    return pd.read_csv(DATA / "discovery_features.csv")


def load_validation() -> pd.DataFrame:
    return pd.read_csv(DATA / "validation_features.csv")


def load_published_features() -> list[str]:
    table = pd.read_csv(DATA / "published_439_features.csv")
    return table["Feature_Combine"].dropna().astype(str).tolist()


def feature_columns(df: pd.DataFrame) -> list[str]:
    meta = {"Patient ID", "Patient", "Cohort", "Class", "Label"}
    return [c for c in df.columns if c not in meta]


def feature_family(name: str) -> str:
    # Order matters: T_CNA_ must be checked before CNA_.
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


def patient_number(series: pd.Series) -> pd.Series:
    return series.astype(str).str.extract(r"(\d+)")[0].astype(int)


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------
def sens_spec(y_true, y_score, threshold: float) -> dict:
    y_true = np.asarray(y_true).astype(int)
    y_score = np.asarray(y_score, dtype=float)
    pred = (y_score >= threshold).astype(int)
    tp = int(((pred == 1) & (y_true == 1)).sum())
    fn = int(((pred == 0) & (y_true == 1)).sum())
    tn = int(((pred == 0) & (y_true == 0)).sum())
    fp = int(((pred == 1) & (y_true == 0)).sum())
    return {
        "threshold": float(threshold),
        "sensitivity": tp / (tp + fn) if tp + fn else float("nan"),
        "specificity": tn / (tn + fp) if tn + fp else float("nan"),
        "tp": tp,
        "fn": fn,
        "tn": tn,
        "fp": fp,
        "n_positive": tp + fn,
        "n_negative": tn + fp,
    }


def threshold_at_specificity(y_true, y_score, target: float = 0.95) -> float:
    fpr, tpr, thresholds = roc_curve(y_true, y_score)
    finite = np.isfinite(thresholds)
    valid = np.where(((1.0 - fpr) >= target) & finite)[0]
    if len(valid) == 0:
        return float("inf")
    # roc_curve returns increasing FPR / decreasing thresholds.  Among the
    # points that meet the specificity target, take the one with the largest
    # sensitivity (the last point before specificity drops below target).
    best = valid[np.argmax(tpr[valid])]
    return float(thresholds[best])


def bootstrap_auc_ci(y_true, y_score, n_boot: int = 2000, seed: int = 1) -> tuple[float, float, float]:
    y_true = np.asarray(y_true).astype(int)
    y_score = np.asarray(y_score, dtype=float)
    rng = np.random.default_rng(seed)
    pos = np.where(y_true == 1)[0]
    neg = np.where(y_true == 0)[0]
    values = []
    for _ in range(n_boot):
        idx = np.concatenate(
            [rng.choice(pos, size=len(pos), replace=True), rng.choice(neg, size=len(neg), replace=True)]
        )
        if len(np.unique(y_true[idx])) < 2:
            continue
        values.append(roc_auc_score(y_true[idx], y_score[idx]))
    values = np.asarray(values)
    point = roc_auc_score(y_true, y_score)
    return point, float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))


def bootstrap_sens_spec_ci(
    y_true, y_score, threshold: float, n_boot: int = 2000, seed: int = 1
) -> dict:
    y_true = np.asarray(y_true).astype(int)
    y_score = np.asarray(y_score, dtype=float)
    rng = np.random.default_rng(seed)
    pos = np.where(y_true == 1)[0]
    neg = np.where(y_true == 0)[0]
    sens, spec = [], []
    for _ in range(n_boot):
        idx = np.concatenate(
            [rng.choice(pos, size=len(pos), replace=True), rng.choice(neg, size=len(neg), replace=True)]
        )
        m = sens_spec(y_true[idx], y_score[idx], threshold)
        sens.append(m["sensitivity"])
        spec.append(m["specificity"])
    return {
        "sensitivity_ci": [float(np.percentile(sens, 2.5)), float(np.percentile(sens, 97.5))],
        "specificity_ci": [float(np.percentile(spec, 2.5)), float(np.percentile(spec, 97.5))],
    }


def evaluate_scores(y_true, y_score, threshold: float | None = None, n_boot: int = 2000) -> dict:
    point, lo, hi = bootstrap_auc_ci(y_true, y_score, n_boot=n_boot)
    out = {"auc": point, "auc_ci": [lo, hi], "n": int(len(y_true)), "n_positive": int(np.sum(y_true))}
    if threshold is None:
        threshold = threshold_at_specificity(y_true, y_score, 0.95)
    m = sens_spec(y_true, y_score, threshold)
    m.update(bootstrap_sens_spec_ci(y_true, y_score, threshold, n_boot=n_boot))
    out.update(m)
    return out


def subset_auc(df: pd.DataFrame, score: np.ndarray, class_name: str) -> dict:
    mask = df["Class"].isin(["BC", class_name]).to_numpy()
    y = df.loc[mask, "Label"].to_numpy()
    s = np.asarray(score)[mask]
    point, lo, hi = bootstrap_auc_ci(y, s, n_boot=1000)
    return {"auc": point, "auc_ci": [lo, hi], "n": int(mask.sum())}


# ---------------------------------------------------------------------------
# Serialisation
# ---------------------------------------------------------------------------
def _to_py(value):
    if isinstance(value, dict):
        return {str(k): _to_py(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_to_py(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    return value


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_to_py(payload), indent=2, sort_keys=True) + "\n")


def write_markdown_table(path: Path, rows: list[dict], columns: list[str]) -> None:
    lines = ["| " + " | ".join(columns) + " |", "|" + "|".join(["---"] * len(columns)) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(str(row.get(c, "")) for c in columns) + " |")
    path.write_text("\n".join(lines) + "\n")


def format_float(x, digits: int = 3) -> str:
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "NA"
    return f"{x:.{digits}f}"
