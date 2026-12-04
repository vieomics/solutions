#!/usr/bin/env python3
"""Simulate many tests and apply Benjamini-Hochberg.

1000 tests, 100 with a real effect. Reports how many are declared significant
at q < 0.05 with and without correction, and the observed false-discovery
proportion among the raw hits.
"""
import numpy as np

rng = np.random.default_rng(42)
n_tests = 1000
n_true = 100
pvals = rng.uniform(size=n_tests)
pvals[:n_true] = 10 ** (-rng.uniform(2, 8, size=n_true))  # true effects: small p-values


def bh(p: np.ndarray, q: float = 0.05) -> np.ndarray:
    order = np.argsort(p)
    ranked = p[order]
    thresholds = q * np.arange(1, len(p) + 1) / len(p)
    passed = ranked <= thresholds
    cutoff = np.max(np.where(passed)[0]) + 1 if passed.any() else 0
    keep = np.zeros(len(p), dtype=bool)
    keep[order[:cutoff]] = True
    return keep


raw = pvals < 0.05
corrected = bh(pvals)
false_raw = raw[n_true:].sum()
false_corrected = corrected[n_true:].sum()
print(f"tests={n_tests} true_effects={n_true}")
print(f"raw_significant={raw.sum()} raw_false={false_raw} raw_fdp={false_raw / max(raw.sum(), 1):.3f}")
print(f"bh_significant={corrected.sum()} bh_false={false_corrected} bh_fdp={false_corrected / max(corrected.sum(), 1):.3f}")
print(f"true_positive_rate_bh={corrected[:n_true].mean():.3f}")
