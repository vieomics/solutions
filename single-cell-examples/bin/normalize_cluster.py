#!/usr/bin/env python3
"""CP10K + log1p normalisation and a small k-means on the log profiles.

Replicates the default single-cell transform (counts per 10,000, then
log1p) and clusters cells with plain Lloyd k-means on Euclidean distance,
using only the Python standard library. In a real analysis the distance
would be computed on principal components of a neighbourhood graph; the
point here is that every ingredient is checkable by hand.
"""

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from counts_qc import DATA, load_counts, qc_metrics, qc_pass  # noqa: E402

N_CLUSTERS = 4
SEED_GENE_START = 0


def normalise(counts, total):
    """CP10K + log1p for one cell's count vector."""
    return {g: math.log1p(c / total * 10000) for g, c in counts.items()}


def dist(a, b, genes):
    """Squared Euclidean distance between two normalised cells."""
    return sum((a[g] - b[g]) ** 2 for g in genes)


def kmeans(vectors, genes, k):
    """Deterministic k-means: farthest-point seeding, then Lloyd iterations."""
    ids = list(vectors)
    chosen = [ids[0]]
    while len(chosen) < k:
        chosen.append(max(ids, key=lambda c: min(dist(vectors[c], vectors[s], genes)
                                                 for s in chosen)))
    centers = {i: dict(vectors[c]) for i, c in enumerate(chosen)}
    assign = {}
    for _ in range(50):
        new_assign = {c: min(centers, key=lambda i: dist(vectors[c], centers[i], genes))
                      for c in ids}
        if new_assign == assign:
            break
        assign = new_assign
        for i in centers:
            members = [c for c in ids if assign[c] == i]
            if not members:
                continue
            centers[i] = {g: sum(vectors[c][g] for c in members) / len(members)
                          for g in genes}
    return assign


def main():
    genes, cells = load_counts()
    metrics = qc_metrics(genes, cells)
    kept = [c for c in cells if not qc_pass(metrics[c])]

    vectors = {c: normalise(cells[c], metrics[c]["total"]) for c in kept}
    assign = kmeans(vectors, genes, N_CLUSTERS)

    print(f"QC kept {len(kept)} cells; CP10K + log1p; k-means k={N_CLUSTERS}\n")
    print(f"{'cluster':>7}  cells")
    for i in sorted(set(assign.values())):
        members = [c for c in kept if assign[c] == i]
        print(f"{i:>7}  {', '.join(members)}")

    print(f"\nmean log1p(CP10K) per cluster:")
    header = f"{'gene':<8}" + "".join(f"{'c' + str(i):>8}" for i in sorted(set(assign.values())))
    print(header)
    for g in ("PTPRC", "CD3D", "CD8A", "MS4A1", "LYZ", "EPCAM", "MT-CO1"):
        row = f"{g:<8}"
        for i in sorted(set(assign.values())):
            members = [c for c in kept if assign[c] == i]
            row += f"{sum(vectors[c][g] for c in members) / len(members):>8.1f}"
        print(row)


if __name__ == "__main__":
    main()
