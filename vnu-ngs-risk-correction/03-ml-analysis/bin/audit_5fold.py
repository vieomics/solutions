#!/usr/bin/env python3
"""Leakage-free 5-fold CV audit of the VNU obesity ML matrix.

Compares honest cross-validation (no test peeking) with:
  - the paper's committed 8-feature set (selected WITH test peeking)
  - a label-shuffle control
and reports Wang 2018-comparable metrics (accuracy / sensitivity / specificity).

Usage: audit_5fold.py
"""
import numpy as np, pandas as pd
from pathlib import Path
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVC
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, recall_score, roc_auc_score, confusion_matrix
from sklearn.feature_selection import SelectKBest, f_classif

D = str(Path(__file__).resolve().parents[1] / "data" / "paper")
Xtr = pd.read_csv(f"{D}/X_train.csv").set_index("Unnamed: 0")
Xte = pd.read_csv(f"{D}/X_test.csv").set_index("Unnamed: 0")
ytr = pd.read_csv(f"{D}/y_train.csv")["PHENOTYPE"].to_numpy()
yte = pd.read_csv(f"{D}/y_test.csv")["PHENOTYPE"].to_numpy()
X = pd.concat([Xtr, Xte], axis=0).reset_index(drop=True)
y = np.concatenate([ytr, yte])
cols = list(X.columns)
print(f"n={len(y)}  features={len(cols)}  pos={int(y.sum())}/{len(y)}")

def model(name, seed=0):
    if name == "knn":  return make_pipeline(StandardScaler(), KNeighborsClassifier())
    if name == "dt":   return make_pipeline(StandardScaler(), DecisionTreeClassifier(random_state=seed))
    if name == "svm":  return make_pipeline(StandardScaler(), SVC(probability=True, random_state=seed))
    if name == "lr":   return make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000))

def cv_metrics(name, Xuse, yuse, seeds=range(5), nested_k=None):
    accs=[]; sens=[]; spec=[]; aucs=[]
    for s in seeds:
        skf = StratifiedKFold(5, shuffle=True, random_state=s)
        for tr, te in skf.split(Xuse, yuse):
            if nested_k:
                pipe = make_pipeline(StandardScaler(), SelectKBest(f_classif, k=nested_k), model(name, s))
            else:
                pipe = model(name, s)
            pipe.fit(Xuse.iloc[tr], yuse[tr])
            p = pipe.predict(Xuse.iloc[te])
            prob = pipe.predict_proba(Xuse.iloc[te])[:,1]
            tn, fp, fn, tp = confusion_matrix(yuse[te], p, labels=[0,1]).ravel()
            accs.append(accuracy_score(yuse[te], p))
            sens.append(tp/(tp+fn) if (tp+fn) else 0)
            spec.append(tn/(tn+fp) if (tn+fp) else 0)
            aucs.append(roc_auc_score(yuse[te], prob))
    f = lambda v: f"{np.mean(v)*100:.1f}±{np.std(v)*100:.1f}"
    return f(accs), f(sens), f(spec), f(aucs)

sel = [int(i) for i in pd.read_csv(f"{D}/sfe_knn_features.csv")["features"]]
Xsel = X.iloc[:, sel]
print(f"\nPaper 'selected' 8 features: {[cols[i] for i in sel]}")

print("\n=== Honest 5-fold CV (all 136 features) ===")
for m in ["svm","knn","dt","lr"]:
    a,se,sp,au = cv_metrics(m, X, y)
    print(f"  {m:3s}  acc={a}  sens={se}  spec={sp}  auc={au}")

print("\n=== 5-fold CV on paper's 8 selected features (selection already leaked) ===")
for m in ["svm","knn","dt"]:
    a,se,sp,au = cv_metrics(m, Xsel, y)
    print(f"  {m:3s}  acc={a}  sens={se}  spec={sp}  auc={au}")

print("\n=== Nested selection (SelectKBest k=8 inside folds) ===")
for m in ["svm","knn","dt"]:
    a,se,sp,au = cv_metrics(m, X, y, nested_k=8)
    print(f"  {m:3s}  acc={a}  sens={se}  spec={sp}  auc={au}")

print("\n=== Label-shuffle control (all features, 5 seeds) ===")
rng = np.random.default_rng(0)
ys = rng.permutation(y)
for m in ["svm","knn","dt"]:
    a,se,sp,au = cv_metrics(m, X, ys)
    print(f"  {m:3s}  acc={a}  sens={se}  spec={sp}  auc={au}")

print("\nWang 2018 reference (SVM, 5-fold): acc=70.77  sens=80.09  spec=63.02")
