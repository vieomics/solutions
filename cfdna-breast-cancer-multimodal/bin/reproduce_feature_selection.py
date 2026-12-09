#!/usr/bin/env python
"""Repair and re-run the authors' intended stable feature selection.

The published `Featureselection.py` cannot run as written:

* `train[...] and train[...]` raises `ValueError` because a DataFrame has no
  single truth value;
* it drops a `SampleID` column that does not exist (the header is
  `Patient ID`);
* it filters `Bengin` instead of `Benign`;
* it never combines the two per-comparison fold tables into the final list.

This script performs the described procedure on the *training split only*:
positive Kendall correlations >= 0.7 are pruned, `SelectKBest(f_classif, 500)`
is applied in each of 10 folds, and features selected in all 10 folds are kept.
The two pairwise lists are then combined.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, ensure_dirs, feature_columns, feature_family, load_discovery, load_published_features, write_json  # noqa: E402


def stable_features(frame: pd.DataFrame, features: list[str], method: str) -> dict:
    X = frame[features]
    y = frame["Label"].to_numpy()

    correlation = X.corr(method=method).to_numpy()
    keep = np.ones(correlation.shape[0], dtype=bool)
    for i in range(correlation.shape[0]):
        if not keep[i]:
            continue
        redundant = correlation[i] >= 0.7
        redundant[: i + 1] = False
        keep[redundant] = False
    kept_features = X.columns[keep]
    X = X[kept_features]

    cv = StratifiedKFold(n_splits=10, shuffle=True, random_state=1)
    sets = []
    counts = pd.Series(0, index=kept_features, dtype=int)
    for train_idx, _ in cv.split(X, y):
        selector = SelectKBest(score_func=f_classif, k=500).fit(X.iloc[train_idx], y[train_idx])
        selected = list(X.columns[selector.get_support(indices=True)])
        sets.append(set(selected))
        counts.loc[selected] += 1
    intersection = set.intersection(*sets)
    union = set.union(*sets)
    return {
        "kept_after_correlation": len(kept_features),
        "intersection": intersection,
        "union": union,
        "counts": counts,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--method",
        default="kendall",
        choices=["kendall", "spearman"],
        help="rank-correlation method for the redundancy filter (paper used Kendall)",
    )
    args = parser.parse_args()
    ensure_dirs()

    discovery = load_discovery()
    train = discovery[discovery["Cohort"] == "train"]
    features = feature_columns(discovery)
    published = load_published_features()

    out = {}
    combined = set()
    for name, classes in [("BC_vs_benign", ["BC", "Benign"]), ("BC_vs_healthy", ["BC", "Healthy"])]:
        frame = train[train["Class"].isin(classes)]
        result = stable_features(frame, features, args.method)
        combined |= result["intersection"]
        out[name] = {k: v for k, v in result.items() if k not in {"intersection", "union", "counts"}}
        out[name]["n_intersection"] = len(result["intersection"])
        out[name]["n_union"] = len(result["union"])
        result["counts"].sort_values(ascending=False).rename("folds_selected").to_csv(
            RESULTS / f"feature_selection_{name}_counts.csv", header=True
        )

    published_set = set(published)
    overlap = combined & published_set
    families = {}
    for name in ["CNA", "T_CNA", "TMD", "ME21", "EM", "other"]:
        families[name] = int(sum(feature_family(f) == name for f in combined))

    summary = {
        "method": args.method,
        "train_only": True,
        "combined_stable_features": len(combined),
        "published_features": len(published_set),
        "overlap": len(overlap),
        "jaccard": len(overlap) / len(combined | published_set),
        "published_not_recovered": len(published_set - combined),
        "recovered_not_published": len(combined - published_set),
        "family_counts": families,
        "comparisons": out,
    }
    write_json(RESULTS / "feature_selection_reproduction.json", summary)
    pd.DataFrame({"Feature_Combine": sorted(combined)}).to_csv(
        RESULTS / "feature_selection_train_intersection.csv", index=False
    )
    print(summary)


if __name__ == "__main__":
    main()
