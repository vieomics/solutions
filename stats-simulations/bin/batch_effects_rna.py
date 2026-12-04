#!/usr/bin/env python3
"""Batch effect in a small expression table: PC1 before and after centering.

6 genes x 8 samples, two batches of 4, treatment balanced within each
batch. Genes 1-3 respond to treatment (+1.0); every gene carries a
+1.5 shift in batch B. PC1 is computed by power iteration on the
sample covariance; the reported gap is the difference in mean PC1
score between batches (or groups).
"""
import random

random.seed(5)
GENES, SAMPLES = 6, 8
BATCH = [0, 0, 0, 0, 1, 1, 1, 1]
GROUP = [0, 1, 0, 1, 0, 1, 0, 1]
SHIFT, EFFECT, NOISE = 1.5, 1.0, 0.3


def data():
    table = []
    for i in range(SAMPLES):
        row = [5.0 + j * 0.1 for j in range(GENES)]
        for j in range(GENES):
            row[j] += SHIFT * BATCH[i]
            if j < 3:
                row[j] += EFFECT * GROUP[i]
            row[j] += random.gauss(0, NOISE)
        table.append(row)
    return table


def center_per_batch(table):
    out = []
    for i in range(SAMPLES):
        batch_rows = [r for k, r in enumerate(table) if BATCH[k] == BATCH[i]]
        means = [sum(col) / len(col) for col in zip(*batch_rows)]
        out.append([v - m for v, m in zip(table[i], means)])
    return out


def pc1_scores(table):
    means = [sum(col) / SAMPLES for col in zip(*table)]
    rows = [[v - m for v, m in zip(r, means)] for r in table]
    cov = [[sum(rows[i][a] * rows[i][b] for i in range(SAMPLES)) / SAMPLES
            for b in range(GENES)] for a in range(GENES)]
    v = [1.0] * GENES
    for _ in range(200):
        w = [sum(cov[a][j] * v[j] for j in range(GENES)) for a in range(GENES)]
        norm = max(abs(x) for x in w)
        v = [x / norm for x in w]
    return [sum(r[j] * v[j] for j in range(GENES)) for r in rows]


def gap(scores, labels):
    a = [s for s, l in zip(scores, labels) if l == 0]
    b = [s for s, l in zip(scores, labels) if l == 1]
    return abs(sum(a) / len(a) - sum(b) / len(b))


tbl = data()
for label, table in (("before", tbl), ("after", center_per_batch(tbl))):
    sc = pc1_scores(table)
    print(f"{label}: batch gap={gap(sc, BATCH):.2f}  group gap={gap(sc, GROUP):.2f}")
