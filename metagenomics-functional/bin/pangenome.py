#!/usr/bin/env python3
"""Split a gene presence/absence matrix into core and accessory genes.

Rows are genes, columns are genomes, cells are 1 (present) or 0 (absent).
The categories follow the definitions used in the post: core in every
genome, soft core in at least 95% of genomes, shell in 15-95%, cloud below
15%.
"""
import argparse
import csv
import math

DEFAULT = "data/pangenome_presence.tsv"
SOFT_CORE = 0.95
SHELL = 0.15


def print_table(headers: list[str], rows: list[list[str]]) -> None:
    cols = list(zip(*([headers] + rows)))
    widths = [max(len(c) for c in col) for col in cols]

    def fmt(row: list[str]) -> str:
        return "  ".join(str(v).ljust(w) for v, w in zip(row, widths)).rstrip()

    print(fmt(headers))
    print("  ".join("-" * w for w in widths))
    for row in rows:
        print(fmt(row))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("table", nargs="?", default=DEFAULT)
    args = ap.parse_args()

    with open(args.table, encoding="ascii", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        genome_columns = [c for c in reader.fieldnames if c != "gene"]
        counts = [
            (r["gene"], sum(int(r[c]) for c in genome_columns)) for r in reader
        ]

    n_genomes = len(genome_columns)
    categories = {"core": [], "soft-core": [], "shell": [], "cloud": []}
    for gene, carried in counts:
        share = carried / n_genomes
        if share == 1:
            categories["core"].append(gene)
        elif share >= SOFT_CORE:
            categories["soft-core"].append(gene)
        elif share >= SHELL:
            categories["shell"].append(gene)
        else:
            categories["cloud"].append(gene)

    total = len(counts)
    rows = [
        [name, str(len(genes)), f"{100 * len(genes) / total:.1f}"]
        for name, genes in categories.items()
    ]
    rows.append(["pangenome", str(total), "100.0"])
    print_table(["category", "genes", "share_%"], rows)
    print()

    singletons = [gene for gene, carried in counts if carried == 1]
    print(f"genomes: {n_genomes} | genes: {total} | unique to one genome: {len(singletons)}")
    print(
        "example genes: core "
        + ", ".join(categories["core"][:3])
        + "; shell "
        + ", ".join(categories["shell"])
    )
    if categories["soft-core"]:
        carried = dict(counts)
        needed = math.ceil(SOFT_CORE * n_genomes)
        genes = ", ".join(categories["soft-core"])
        counts_text = ", ".join(
            f"{gene} {carried[gene]}/{n_genomes}" for gene in categories["soft-core"]
        )
        print(
            f"soft-core: >= {SOFT_CORE * 100:g}% of {n_genomes} genomes = "
            f"{needed} genomes -> {genes} ({counts_text})"
        )


if __name__ == "__main__":
    main()
