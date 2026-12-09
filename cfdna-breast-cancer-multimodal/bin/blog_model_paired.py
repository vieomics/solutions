#!/usr/bin/env python
"""Paired model comparisons on the blog's best small configuration."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from blog_benchmark import make_groups, model_zoo, paired_auc_difference, repeated_cv  # noqa: E402
from common import RESULTS, feature_columns, load_discovery, write_json  # noqa: E402


def main() -> None:
    discovery = load_discovery()
    features = feature_columns(discovery)
    groups = make_groups(features)
    y = discovery["Label"].to_numpy()
    group, k = "ALL", 200
    X = discovery[groups[group]].to_numpy(dtype=float)

    rows = []
    oof = {}
    for name in model_zoo(0):
        def factory(seed, _name=name):
            return model_zoo(seed)[_name]

        metrics, score = repeated_cv(X, y, k, factory)
        row = {"model": name, "group": group, "k": k}
        row.update(metrics)
        rows.append(row)
        oof[name] = score
    frame = pd.DataFrame(rows).sort_values("auc_mean", ascending=False)
    frame.to_csv(RESULTS / "blog_model_comparison.csv", index=False)

    paired = []
    for name in frame["model"]:
        if name == "XGBoost":
            continue
        result = paired_auc_difference(y, oof[name], oof["XGBoost"])
        result.update({"model": name, "reference": "XGBoost", "group": group, "k": k})
        paired.append(result)
    paired_frame = pd.DataFrame(paired).sort_values("delta_auc", ascending=False)
    paired_frame.to_csv(RESULTS / "blog_model_paired.csv", index=False)
    print(paired_frame.to_string(index=False))

    summary_path = RESULTS / "blog_summary.json"
    summary = json.loads(summary_path.read_text())
    best_non_xgb = frame[frame["model"] != "XGBoost"].iloc[0]
    best_row = paired_frame[paired_frame["model"] == best_non_xgb["model"]].iloc[0]
    summary["best_model"] = frame.iloc[0]["model"]
    summary["model_paired_vs_xgboost"] = best_row.to_dict()
    summary["paired_all_vs_best_single"] = "see blog_matched_k_paired.csv"
    write_json(summary_path, summary)


if __name__ == "__main__":
    main()
