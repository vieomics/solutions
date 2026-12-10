#!/usr/bin/env python3
"""Reproduce Wang 2018's final model as closely as the public data allow.

Wang's final model: 9 published SNPs + sex + age, SVM, repeated 5-fold CV.
This script builds those features from observed nf-variants genotypes at the 9
sites, adds sex/age, and runs repeated stratified 5-fold CV for SVM variants.

Usage: reproduce_wang.py <wang9.vcf.gz> <wang9.bed> <SraRunTable.txt> <phenotypes.csv> <out.txt>
"""
import sys
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.metrics import accuracy_score, recall_score, confusion_matrix
import gzip


def open_text(p):
    with open(p, "rb") as fh:
        m = fh.read(2)
    return gzip.open(p, "rt") if m == b"\x1f\x8b" else open(p)


def load_wang9(vcf, bed):
    names = {}
    for l in open(bed):
        f = l.rstrip("\n").split("\t")
        names[(f[0], int(f[1]) + 1)] = f[3]
    sites, rows = [], []
    samples = None
    for l in open_text(vcf):
        if l.startswith("##"):
            continue
        if l.startswith("#CHROM"):
            samples = l.rstrip("\n").split("\t")[9:]
            continue
        f = l.rstrip("\n").split("\t")
        rs = names.get((f[0], int(f[1])), f[0] + ":" + f[1])
        vals = []
        for g in f[9:]:
            gt = g.split(":")[0].replace("|", "/").split("/")
            vals.append(np.nan if "." in gt else min(int(gt[0]) + int(gt[1]), 2))
        sites.append(rs)
        rows.append(vals)
    X = pd.DataFrame(np.array(rows, dtype=float).T, columns=sites, index=samples)
    return X


def main():
    vcf, bed, sra, pheno, out = sys.argv[1:6]
    X = load_wang9(vcf, bed)
    meta = pd.read_csv(sra, sep=",")
    meta["Run"] = meta["Run"].astype(str)
    meta = meta.set_index("Run")
    ph = pd.read_csv(pheno)
    ph["run"] = ph["run"].astype(str)
    ph = ph.set_index("run")

    X["sex"] = [1 if str(meta.loc[s, "sex"]).lower().startswith("m") else 0 for s in X.index]
    X["age"] = [float(meta.loc[s, "Age"]) for s in X.index]
    y = np.array([1 if ph.loc[s, "phenotype"] == "obese" else 0 for s in X.index])

    print(f"n={len(y)} (obese={y.sum()}) features={X.shape[1]}: {list(X.columns)}")

    results = []
    for kernel in ["rbf", "linear"]:
        for C in [0.1, 1, 10]:
            accs, sens, spec = [], [], []
            for seed in range(100):
                skf = StratifiedKFold(5, shuffle=True, random_state=seed)
                for tr, te in skf.split(X, y):
                    sc = StandardScaler().fit(X.values[tr])
                    clf = SVC(kernel=kernel, C=C, probability=False, random_state=0)
                    clf.fit(sc.transform(X.values[tr]), y[tr])
                    p = clf.predict(sc.transform(X.values[te]))
                    tn, fp, fn, tp = confusion_matrix(y[te], p, labels=[0, 1]).ravel()
                    accs.append(accuracy_score(y[te], p))
                    sens.append(tp / (tp + fn) if tp + fn else 0)
                    spec.append(tn / (tn + fp) if tn + fp else 0)
            r = (kernel, C, 100*np.mean(accs), 100*np.std(accs),
                 100*np.mean(sens), 100*np.mean(spec))
            results.append(r)
            print(f"SVM {kernel:6s} C={C:<4} acc={r[2]:.1f}±{r[3]:.1f} sens={r[4]:.1f} spec={r[5]:.1f}")

    # SNPs only (no sex/age)
    Xs = X.drop(columns=["sex", "age"])
    accs, sens, spec = [], [], []
    for seed in range(100):
        skf = StratifiedKFold(5, shuffle=True, random_state=seed)
        for tr, te in skf.split(Xs, y):
            sc = StandardScaler().fit(Xs.values[tr])
            clf = SVC(kernel="rbf", C=1).fit(sc.transform(Xs.values[tr]), y[tr])
            p = clf.predict(sc.transform(Xs.values[te]))
            tn, fp, fn, tp = confusion_matrix(y[te], p, labels=[0, 1]).ravel()
            accs.append(accuracy_score(y[te], p)); sens.append(tp/(tp+fn) if tp+fn else 0); spec.append(tn/(tn+fp) if tn+fp else 0)
    print(f"SVM rbf C=1 SNPs-only acc={100*np.mean(accs):.1f} sens={100*np.mean(sens):.1f} spec={100*np.mean(spec):.1f}")

    with open(out, "w") as fh:
        fh.write("kernel,C,accuracy_mean,accuracy_sd,sensitivity,specificity\n")
        for r in results:
            fh.write(f"{r[0]},{r[1]},{r[2]:.1f},{r[3]:.1f},{r[4]:.1f},{r[5]:.1f}\n")
        fh.write(f"rbf,1_snps_only,{100*np.mean(accs):.1f},,{100*np.mean(sens):.1f},{100*np.mean(spec):.1f}\n")
        fh.write("\n# Wang 2018 reported: accuracy 70.77, sensitivity 80.09, specificity 63.02\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
