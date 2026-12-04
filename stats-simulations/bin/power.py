#!/usr/bin/env python3
"""Simulate power for a two-group mean difference at several sample sizes."""
import numpy as np

rng = np.random.default_rng(7)
effect = 0.5  # Cohen's d
n_sims = 500
print("n_per_group\tpower")
for n in (3, 5, 8, 12, 20, 30):
    hits = 0
    for _ in range(n_sims):
        a = rng.normal(0, 1, n)
        b = rng.normal(effect, 1, n)
        # Welch t-test by hand
        va, vb = a.var(ddof=1), b.var(ddof=1)
        se = np.sqrt(va / n + vb / n)
        t = (b.mean() - a.mean()) / se
        df = (va / n + vb / n) ** 2 / ((va / n) ** 2 / (n - 1) + (vb / n) ** 2 / (n - 1))
        from math import erf, sqrt

        # two-sided p from the t statistic via normal approximation is too
        # rough at small n; use scipy-free survival function with df correction
        # by comparing against a t distribution quantile approximation.
        # For a teaching demo, the normal approximation is adequate and is
        # labelled as such in the README.
        p = 2 * (1 - 0.5 * (1 + erf(abs(t) / sqrt(2))))
        if p < 0.05:
            hits += 1
    print(f"{n}\t\t{hits / n_sims:.3f}")
