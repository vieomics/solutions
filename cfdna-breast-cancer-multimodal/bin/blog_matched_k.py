#!/usr/bin/env python
"""Matched-feature-budget comparison: one assay vs combinations at the same k.

The main ablation uses different k grids per family.  This script answers the
fair question: at the best single-assay budget (ME21, 84 features), how do the
other families and combinations compare?
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from blog_benchmark import make_groups, paired_auc_difference, repeated_cv, xgb_model  # noqa: E402
from common import RESULTS, feature_columns, load_discovery  # noqa: E402


def main() -> None:
    discovery = load_discovery()
    features = feature_columns(discovery)
    groups = make_groups(features)
    y = discovery["Label"].to_numpy()

    ablation = pd.read_csv(RESULTS / "blog_family_ablation.csv")
    single = ablation[ablation["group"].isin(["CNA", "T_CNA", "TMD", "ME21", "EM"])]
    best_single = single.sort_values("auc_mean", ascending=False).iloc[0]
    k = int(best_single["k"])
    print(f"Matched budget: best single assay = {best_single['group']}, k={k}", flush=True)

    rows = []
    oof_store = {}
    for group, cols in groups.items():
        k_use = min(k, len(cols))
        X = discovery[cols].to_numpy(dtype=float)
        metrics, oof = repeated_cv(X, y, k_use, xgb_model)
        row = {"group": group, "k": k_use, "n_features_group": len(cols)}
        row.update(metrics)
        rows.append(row)
        oof_store[group] = oof
        print(
            f"{group:12s} k={k_use:4d}  AUC {metrics['auc_mean']:.3f} ± {metrics['auc_sd']:.3f}  "
            f"sens@95 {metrics['sensitivity_mean']:.3f}",
            flush=True,
        )
    frame = pd.DataFrame(rows).sort_values("auc_mean", ascending=False)
    frame.to_csv(RESULTS / "blog_matched_k.csv", index=False)

    paired_rows = []
    reference = best_single["group"]
    for group in groups:
        if group == reference:
            continue
        result = paired_auc_difference(y, oof_store[group], oof_store[reference])
        result.update({"group": group, "reference": reference, "k": min(k, len(groups[group]))})
        paired_rows.append(result)
    paired_frame = pd.DataFrame(paired_rows).sort_values("delta_auc", ascending=False)
    paired_frame.to_csv(RESULTS / "blog_matched_k_paired.csv", index=False)
    print("\nPaired AUC difference vs", reference)
    print(paired_frame.to_string(index=False))


if __name__ == "__main__":
    main()
