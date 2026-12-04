#!/usr/bin/env python3
"""Per-cell quality control on a tiny synthetic count matrix.

Computes library size, genes detected and mitochondrial fraction per cell,
then applies three thresholds and reports which cells pass. Standard
library only, so the arithmetic can be checked by hand.
"""

import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")

MIN_COUNTS = 50    # minimum total counts per cell
MIN_GENES = 3      # minimum genes with a non-zero count
MAX_MITO = 0.20    # maximum mitochondrial fraction


def load_counts(path=None):
    """Read counts.csv into {cell_id: {gene: count}} plus the gene list."""
    path = path or os.path.join(DATA, "counts.csv")
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    genes = [g for g in rows[0] if g != "cell_id"]
    cells = {row["cell_id"]: {g: int(row[g]) for g in genes} for row in rows}
    return genes, cells


def qc_metrics(genes, cells):
    """Per-cell metrics: total counts, genes detected, mitochondrial fraction."""
    mito = [g for g in genes if g.startswith("MT-")]
    metrics = {}
    for cell, counts in cells.items():
        total = sum(counts.values())
        detected = [g for g in genes if counts[g] > 0]
        metrics[cell] = {
            "total": total,
            "n_genes": len(detected),
            "mito_counts": sum(counts[g] for g in mito),
            "mito_frac": sum(counts[g] for g in mito) / total if total else 0.0,
        }
    return metrics


def qc_pass(metrics):
    """Return the list of failure reasons for one cell (empty if it passes)."""
    reasons = []
    if metrics["total"] < MIN_COUNTS:
        reasons.append("low counts")
    if metrics["n_genes"] < MIN_GENES:
        reasons.append("low genes")
    if metrics["mito_frac"] > MAX_MITO:
        reasons.append("high mito")
    return reasons


def main():
    genes, cells = load_counts()
    metrics = qc_metrics(genes, cells)

    print(f"thresholds: counts>={MIN_COUNTS}  genes>={MIN_GENES}  mito<={MAX_MITO:.2f}\n")
    print(f"{'cell':<6}{'total':>6}{'genes':>6}{'mito':>6}{'mito_frac':>10}  status")
    kept, removed = [], []
    for cell in cells:
        m = metrics[cell]
        reasons = qc_pass(m)
        status = "pass" if not reasons else "FAIL: " + ", ".join(reasons)
        print(f"{cell:<6}{m['total']:>6}{m['n_genes']:>6}{m['mito_counts']:>6}"
              f"{m['mito_frac']:>10.2f}  {status}")
        (kept if not reasons else removed).append(cell)

    print(f"\nkept {len(kept)}/{len(cells)} cells")
    for cell in removed:
        m = metrics[cell]
        print(f"removed {cell}: {', '.join(qc_pass(m))} "
              f"(total={m['total']}, genes={m['n_genes']}, mito={m['mito_frac']:.2f})")


if __name__ == "__main__":
    main()
