#!/usr/bin/env python3
"""Power vs confounding: what extra "power" is worth in a multi-omics design.

Two-group comparison at a true effect of 0.8. A batch shift of +1.0 sits
on some of the samples. Three designs are simulated at each sample size:
balanced (batch independent of group), imbalanced (75% of treated in the
shifted batch) and confounded (batch = group). Power uses a normal
approximation, optimistic at n = 3.
"""
import math
import random

random.seed(13)
EFFECT, SHIFT = 0.8, 1.0


def sim(n, treated_in_shift):
    """Returns (observed diff, significant?) for one two-group dataset."""
    ys = {0: [], 1: []}
    for g in (0, 1):
        for _ in range(n):
            in_shift = random.random() < treated_in_shift[g]
            ys[g].append(EFFECT * g + SHIFT * in_shift + random.gauss(0, 1))
    m1, m0 = sum(ys[1]) / n, sum(ys[0]) / n
    v1 = sum((y - m1) ** 2 for y in ys[1]) / (n - 1)
    v0 = sum((y - m0) ** 2 for y in ys[0]) / (n - 1)
    se = math.sqrt(v1 / n + v0 / n)
    p = 2 * (1 - 0.5 * (1 + math.erf(abs(m1 - m0) / se / math.sqrt(2))))
    return m1 - m0, p < 0.05


def run(n, share):
    """share: fraction of each group sitting in the shifted batch."""
    diffs, hits = [], 0
    for _ in range(500):
        d, sig = sim(n, share)
        diffs.append(d)
        hits += sig
    return sum(diffs) / len(diffs), hits / 500


print("true effect = 0.80, batch shift = +1.00; observed group difference and power")
print("n/group   balanced          imbalanced (75%)      confounded (100%)")
print(f"{'':<9} diff    power     diff     power       diff     power")
for n in (3, 5, 8, 12):
    row = f"{n:<9}"
    for share in ((0.5, 0.5), (0.25, 0.75), (0.0, 1.0)):
        d, p = run(n, share)
        row += f"{d:5.2f}   {p:5.2f}     "
    print(row)
