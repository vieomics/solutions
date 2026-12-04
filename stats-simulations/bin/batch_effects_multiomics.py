#!/usr/bin/env python3
"""A shared batch effect across two omics layers.

8 samples in two batches, measured in two layers (expression and
metabolites). Both layers carry the same +1.0 batch shift plus a group
effect. Each layer score is the mean of its centred features; the gaps
are differences in mean score between batches (or groups), before and
after per-layer batch centering.
"""
import random

random.seed(9)
SAMPLES, BATCH, GROUP = 8, [0, 0, 0, 0, 1, 1, 1, 1], [0, 1, 0, 1, 0, 1, 0, 1]
LAYERS = {"expression": (10, 1.0, 10.0), "metabolites": (15, 0.6, 5.0)}
SHIFT, NOISE = 1.0, 0.3


def make_layer(n_feat, effect, base):
    table = []
    for i in range(SAMPLES):
        row = []
        for _ in range(n_feat):
            row.append(base + effect * GROUP[i] + SHIFT * BATCH[i] + random.gauss(0, NOISE))
        table.append(row)
    return table


def score(table):
    return [sum(row) / len(row) for row in table]


def gap(sc, labels):
    a = [s for s, l in zip(sc, labels) if l == 0]
    b = [s for s, l in zip(sc, labels) if l == 1]
    return abs(sum(a) / len(a) - sum(b) / len(b))


def center_per_batch(sc):
    out = []
    for i in range(SAMPLES):
        mates = [s for k, s in enumerate(sc) if BATCH[k] == BATCH[i]]
        out.append(sc[i] - sum(mates) / len(mates))
    return out


print("layer        batch_gap before->after   group_gap before->after")
for name, spec in LAYERS.items():
    sc = score(make_layer(*spec))
    adj = center_per_batch(sc)
    print(f"{name:<12}   {gap(sc, BATCH):.2f} -> {gap(adj, BATCH):.2f}"
          f"          {gap(sc, GROUP):.2f} -> {gap(adj, GROUP):.2f}")
