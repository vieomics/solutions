#!/usr/bin/env python3
"""Batch centering: fixes imbalance, erases a confounded group signal.

Two batches; batch B carries a +1.0 shift. True treatment effect 1.0.
Three designs are compared: balanced batches, imbalanced batches
(treated concentrated in batch B), and a fully confounded design where
batch B holds only treated samples. "Centered" subtracts the batch mean
from every value before the group comparison.
"""
import random

random.seed(7)
EFFECT, SHIFT, NOISE = 1.0, 1.0, 0.3


def make(batches):
    """batches: list of (n_control, n_treated) per batch; batch B shifted."""
    out = []
    for bi, (n0, n1) in enumerate(batches):
        shift = SHIFT if bi == 1 else 0.0
        for g in (0, 1):
            for _ in range((n0, n1)[g]):
                out.append((g, bi, shift + EFFECT * g + random.gauss(0, NOISE)))
    return out


def naive(vals):
    t = [y for g, b, y in vals if g == 1]
    c = [y for g, b, y in vals if g == 0]
    return sum(t) / len(t) - sum(c) / len(c)


def centered(vals):
    adj = []
    for bi in (0, 1):
        ys = [y for g, b, y in vals if b == bi]
        m = sum(ys) / len(ys)
        adj += [(g, bi, y - m) for g, b, y in vals if b == bi]
    return naive(adj)


DESIGNS = [
    ("balanced   (8c+8t in each batch)", [(8, 8), (8, 8)]),
    ("imbalanced (batch B: 4c+12t)*", [(12, 4), (4, 12)]),
    ("confounded (batch B: treated only)", [(16, 0), (0, 16)]),
]

print("true effect = 1.00, batch-B shift = +1.00 (* treated concentrated in batch B)")
print("design                               naive   centered")
for name, spec in DESIGNS:
    vals = make(spec)
    print(f"{name:<38}{naive(vals):6.2f}  {centered(vals):8.2f}")
