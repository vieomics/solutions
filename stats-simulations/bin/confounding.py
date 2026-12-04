#!/usr/bin/env python3
"""Naive vs adjusted effect under confounding.

A covariate z (batch, age, sequencing depth) shifts both the probability
of being in the treated group and the outcome. The true treatment effect
is 1.0. The naive group difference absorbs the confounder; a regression
of y on [treatment, z] recovers it.
"""
import math
import random

random.seed(7)
N = 400
B_TRUE, C_CONF = 1.0, 1.5

rows = []
for _ in range(N):
    z = random.gauss(0, 1)
    treat = 1 if random.random() < 1 / (1 + math.exp(-1.2 * z)) else 0
    y = B_TRUE * treat + C_CONF * z + random.gauss(0, 1)
    rows.append((treat, z, y))


def mean(xs):
    return sum(xs) / len(xs)


naive = mean([y for t, z, y in rows if t == 1]) - mean([y for t, z, y in rows if t == 0])
z_t = mean([z for t, z, y in rows if t == 1])
z_c = mean([z for t, z, y in rows if t == 0])

# OLS of y on [1, treat, z]: solve the 3x3 normal equations by elimination.
X = [[1.0, float(t), z] for t, z, y in rows]
yv = [float(y) for t, z, y in rows]
A = [[sum(X[i][a] * X[i][b] for i in range(N)) for b in range(3)] for a in range(3)]
b = [sum(X[i][a] * yv[i] for i in range(N)) for a in range(3)]
for col in range(3):
    piv = max(range(col, 3), key=lambda r: abs(A[r][col]))
    A[col], A[piv] = A[piv], A[col]
    b[col], b[piv] = b[piv], b[col]
    for r in range(col + 1, 3):
        f = A[r][col] / A[col][col]
        for k in range(col, 3):
            A[r][k] -= f * A[col][k]
        b[r] -= f * b[col]
beta = [0.0] * 3
for col in (2, 1, 0):
    beta[col] = (b[col] - sum(A[col][k] * beta[k] for k in range(col + 1, 3))) / A[col][col]

print(f"n={N}  mean z in treated={z_t:+.2f}  in control={z_c:+.2f}")
print("estimate        effect")
print(f"naive (group only)  {naive:6.2f}")
print(f"adjusted (+ z)      {beta[1]:6.2f}")
print(f"true                {B_TRUE:6.2f}")
