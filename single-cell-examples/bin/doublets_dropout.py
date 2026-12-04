#!/usr/bin/env python3
"""Flag doublets, measure dropout under downsampling, and build pseudobulk.

Doublets are flagged by a simple heuristic: a cell expressing markers of
two different cell types. Dropout is shown by binomial downsampling of the
counts to 50% and 25% depth. Pseudobulk aggregates counts per donor to
show how few independent replicates the dataset really contains.
"""

import os
import random
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from counts_qc import DATA, load_counts, qc_metrics, qc_pass  # noqa: E402

THRESHOLD = 5       # a gene counts as expressed above this
DEPTHS = [1.00, 0.50, 0.25]


def load_metadata():
    import csv
    with open(os.path.join(DATA, "metadata.csv"), newline="") as fh:
        return {r["cell_id"]: r for r in csv.DictReader(fh)}


def load_markers():
    import csv
    with open(os.path.join(DATA, "markers.csv"), newline="") as fh:
        table = defaultdict(list)
        for row in csv.DictReader(fh):
            table[row["cell_type"]].append(row["gene"])
    return dict(table)


def main():
    genes, cells = load_counts()
    metrics = qc_metrics(genes, cells)
    kept = [c for c in cells if not qc_pass(metrics[c])]
    meta = load_metadata()
    markers = load_markers()

    # --- doublet heuristic -----------------------------------------------
    print("doublet check (markers of >=2 cell types expressed):\n")
    flagged = 0
    for c in kept:
        expressed = {t: [g for g in gs if cells[c][g] >= THRESHOLD]
                     for t, gs in markers.items()}
        hit = {t: gs for t, gs in expressed.items() if gs}
        if len(hit) >= 2:
            flagged += 1
            detail = "; ".join(f"{t} ({', '.join(gs)})" for t, gs in hit.items())
            print(f"{c:<5} {detail:<40} metadata says: {meta[c]['cell_type']}")
    if not flagged:
        print("none flagged")
    print(f"\n{flagged} of {len(kept)} cells flagged as candidate doublets\n")

    # --- dropout under downsampling ---------------------------------------
    rng = random.Random(7)
    print("dropout (binomial downsampling of the counts):\n")
    print(f"{'depth':>6}{'mean genes/cell':>17}{'zero fraction':>15}{'LYZ detected in T cells':>25}")
    t_cells = [c for c in kept if meta[c]["cell_type"] == "T cell"]
    for depth in DEPTHS:
        thinned = {c: {g: rng.binomialvariate(cells[c][g], depth) if depth < 1 else cells[c][g]
                       for g in genes} for c in kept}
        per_cell = [sum(1 for g in genes if thinned[c][g] > 0) for c in kept]
        entries = sum(len(genes) for c in kept)
        zeros = sum(1 for c in kept for g in genes if thinned[c][g] == 0)
        lyz = sum(1 for c in t_cells if thinned[c]["LYZ"] > 0)
        print(f"{depth:>6.0%}{sum(per_cell) / len(kept):>17.1f}{zeros / entries:>15.1%}"
              f"{lyz:>17}/{len(t_cells)}")

    # --- pseudobulk per donor ----------------------------------------------
    print("\npseudobulk per donor (counts summed over cells):\n")
    print(f"{'donor':>6}{'cells':>6}{'total_counts':>14}{'top_gene':>10}")
    donors = defaultdict(list)
    for c in kept:
        donors[meta[c]["donor"]].append(c)
    for donor in sorted(donors):
        members = donors[donor]
        bulk = {g: sum(cells[c][g] for c in members) for g in genes}
        top = max(bulk, key=bulk.get)
        print(f"{donor:>6}{len(members):>6}{sum(bulk.values()):>14}{top:>10}")
    print(f"\ncell-level n = {len(kept)}, donor-level n = {len(donors)};"
          " tests across donors use 3 replicates, not 18 cells.")


if __name__ == "__main__":
    main()
