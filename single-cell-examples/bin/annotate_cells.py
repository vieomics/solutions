#!/usr/bin/env python3
"""Marker-score annotation of the k-means clusters.

For every cluster, averages the log-normalised expression of each cell
type's markers, keeps the best-scoring type, and compares it with the
majority cell type recorded in metadata.csv. Standard library only.
"""

import csv
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from counts_qc import DATA, load_counts, qc_metrics, qc_pass  # noqa: E402
from normalize_cluster import normalise, kmeans  # noqa: E402

N_CLUSTERS = 4


def load_markers():
    with open(os.path.join(DATA, "markers.csv"), newline="") as fh:
        table = defaultdict(list)
        for row in csv.DictReader(fh):
            table[row["cell_type"]].append(row["gene"])
    return dict(table)


def load_metadata():
    with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
        return {row["cell_id"]: row["cell_type"] for row in csv.DictReader(fh)}


def main():
    genes, cells = load_counts()
    metrics = qc_metrics(genes, cells)
    kept = [c for c in cells if not qc_pass(metrics[c])]

    vectors = {c: normalise(cells[c], metrics[c]["total"]) for c in kept}
    assign = kmeans(vectors, genes, N_CLUSTERS)

    markers = load_markers()
    truth = load_metadata()

    print(f"{N_CLUSTERS} clusters scored against {sum(len(g) for g in markers.values())} markers\n")
    print(f"{'cluster':>7}{'n':>4}  {'best_match':<11}{'score':>7} {'runner_up':<11}"
          f"{'truth_majority':<16}agree")
    clusters = sorted(set(assign.values()))
    for i in clusters:
        members = [c for c in kept if assign[c] == i]
        mean_expr = {g: sum(vectors[c][g] for c in members) / len(members) for g in genes}
        scores = sorted(((sum(mean_expr[g] for g in gs) / len(gs), t)
                         for t, gs in markers.items()), reverse=True)
        best, runner = scores[0], scores[1]
        majority = Counter(truth[c] for c in members).most_common(1)[0][0]
        agree = "yes" if best[1] == majority else "no"
        print(f"{i:>7}{len(members):>4}  {best[1]:<11}{best[0]:>7.1f} {runner[1]:<11}"
              f"{majority:<16}{agree}")

    print("\nmarker means per cluster (log1p CP10K):")
    print(f"{'cluster':>7}" + "".join(f"{g:>8}" for g in
          ["CD3D", "CD8A", "NKG7", "MS4A1", "LYZ", "EPCAM"]))
    for i in clusters:
        members = [c for c in kept if assign[c] == i]
        row = f"{i:>7}"
        for g in ("CD3D", "CD8A", "NKG7", "MS4A1", "LYZ", "EPCAM"):
            row += f"{sum(vectors[c][g] for c in members) / len(members):>8.1f}"
        print(row)


if __name__ == "__main__":
    main()
