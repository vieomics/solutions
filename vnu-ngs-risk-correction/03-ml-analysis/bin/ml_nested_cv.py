#!/usr/bin/env python3
"""Leakage-free nested CV on the nf-variants cohort matrix.

Uses ALL cohort SNPs (no selection toward the original paper). Feature selection
and hyperparameters are tuned inside each training fold; metrics are computed on
held-out folds.

Usage: ml_nested_cv.py <matrix.tsv> <samples.tsv> [out.txt]
"""
import sys
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold, GridSearchCV
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, recall_score, roc_auc_score, confusion_matrix


def load(matrix_path, samples_path):
    X = pd.read_csv(matrix_path, sep="\t", index_col=0)
    s = pd.read_csv(samples_path, sep="\t")
    y = (s["phenotype"].values == "obese").astype(int)
    X = X.T
    X = X.loc[s["sample"].values]
    # drop constant features
    keep = X.columns[X.nunique() > 1]
    return X[keep].astype(float).values, y, list(keep)


def make_pipeline(model, k):
    return Pipeline([
        ("scale", StandardScaler()),
        ("select", SelectKBest(f_classif, k=k)),
        ("model", model),
    ])


def grids():
    ks = [10, 20, 50, "all"]
    out = {}
    for k in ks:
        out[("svm", k)] = (make_pipeline(SVC(probability=True, random_state=0), k),
                           {"model__C": [0.1, 1, 10]})
        out[("knn", k)] = (make_pipeline(KNeighborsClassifier(), k),
                           {"model__n_neighbors": [3, 5, 7, 11]})
        out[("dt", k)] = (make_pipeline(DecisionTreeClassifier(random_state=0), k),
                          {"model__max_depth": [3, 5, 7, None]})
        out[("lr", k)] = (make_pipeline(LogisticRegression(max_iter=3000), k),
                          {"model__C": [0.1, 1, 10]})
    return out


def nested_cv(X, y, name, pipe, grid, seeds=range(5)):
    accs, sens, spec, aucs = [], [], [], []
    for seed in seeds:
        outer = StratifiedKFold(5, shuffle=True, random_state=seed)
        for tr, te in outer.split(X, y):
            gs = GridSearchCV(pipe, grid, cv=3, scoring="roc_auc", n_jobs=-1)
            gs.fit(X[tr], y[tr])
            p = gs.predict(X[te])
            prob = gs.predict_proba(X[te])[:, 1]
            tn, fp, fn, tp = confusion_matrix(y[te], p, labels=[0, 1]).ravel()
            accs.append(accuracy_score(y[te], p))
            sens.append(tp / (tp + fn) if (tp + fn) else 0)
            spec.append(tn / (tn + fp) if (tn + fp) else 0)
            aucs.append(roc_auc_score(y[te], prob))
    f = lambda v: f"{100*np.mean(v):.1f}±{100*np.std(v):.1f}"
    return f(accs), f(sens), f(spec), f(aucs)


def main():
    X, y, feats = load(sys.argv[1], sys.argv[2])
    print(f"n={len(y)} (obese={y.sum()}) features={len(feats)}")
    g = grids()
    rows = []
    for (model, k), (pipe, grid) in g.items():
        acc, sens, spec, auc = nested_cv(X, y, model, pipe, grid)
        rows.append((model, str(k), acc, sens, spec, auc))
        print(f"{model:3s} k={str(k):4s} acc={acc} sens={sens} spec={spec} auc={auc}")

    # label-shuffle control for SVM/all
    rng = np.random.default_rng(0)
    ys = rng.permutation(y)
    pipe, grid = g[("svm", "all")]
    acc, sens, spec, auc = nested_cv(X, ys, "svm", pipe, grid)
    print(f"SHUFFLE svm k=all acc={acc} sens={sens} spec={spec} auc={auc}")

    if len(sys.argv) > 3:
        with open(sys.argv[3], "w") as fh:
            fh.write("model\tk\taccuracy\tsensitivity\tspecificity\tauc\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
            fh.write(f"SHUFFLE\tsvm_all\t{acc}\t{sens}\t{spec}\t{auc}\n")
            fh.write("\n# Wang 2018 reference (SVM, 5-fold): acc=70.8 sens=80.1 spec=63.0\n")
        print(f"wrote {sys.argv[3]}")


if __name__ == "__main__":
    main()
