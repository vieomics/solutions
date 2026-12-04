#!/usr/bin/env python3
"""Compositional constraint: raw proportions vs CLR log-ratios.

Three groups x 5 samples of counts over 4 taxa. Group B doubles taxon 1
in absolute terms (real biology); group C doubles every taxon (more
biomass, no biology). Raw proportions shift for taxa that did not change
in absolute terms; CLR log-ratios separate real ratio changes from the
closure artefact.
"""
import math
import random

random.seed(11)
TAXA = ["t1", "t2", "t3", "t4"]
BASE = [100, 100, 100, 100]
GROUPS = {"A": [1, 1, 1, 1], "B": [2, 1, 1, 1], "C": [2, 2, 2, 2]}


def sample(group):
    counts = []
    for base, mult in zip(BASE, GROUPS[group]):
        lam = base * mult
        counts.append(max(1, round(random.gauss(lam, 0.2 * math.sqrt(lam)))))
    return counts


def clr(counts):
    logs = [math.log(c) for c in counts]
    g = sum(logs) / len(logs)
    return [v - g for v in logs]


def mean(xs):
    xs = list(xs)
    return sum(xs) / len(xs)


props = {g: [] for g in GROUPS}
clrs = {g: [] for g in GROUPS}
for g in GROUPS:
    for _ in range(5):
        c = sample(g)
        props[g].append([v / sum(c) for v in c])
        clrs[g].append(clr(c))

print("taxon   prop_A  prop_B  prop_C    clr_A   clr_B   clr_C")
for i, t in enumerate(TAXA):
    p = [mean(props[g][s][i] for s in range(5)) for g in GROUPS]
    c = [mean(clrs[g][s][i] for s in range(5)) for g in GROUPS]
    print(f"{t:<6} " + "".join(f"{v:8.3f}" for v in p) + "   " + "".join(f"{v:7.3f}" for v in c))
print()
print(f"CLR gap A->B, t1-t2: {mean(s[0] - s[1] for s in clrs['B']) - mean(s[0] - s[1] for s in clrs['A']):.3f} "
      f"(expected ln 2 = {math.log(2):.3f})")
print(f"CLR gap A->B, t2-t3: {mean(s[1] - s[2] for s in clrs['B']) - mean(s[1] - s[2] for s in clrs['A']):.3f} "
      f"(expected 0.000, unchanged pair)")
print(f"prop gap A->B, t2-t3: {mean(p[1] for p in props['B']) - mean(p[1] for p in props['A']):+.3f} "
      f"(proportions move although t2 and t3 did not change)")
