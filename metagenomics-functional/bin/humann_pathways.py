#!/usr/bin/env python3
"""Aggregate gene-family abundances into pathways, HUMAnN style.

Each row is one gene family (one pathway step) attributed to one species.
The script reports, per pathway, how many of its steps were seen (coverage),
the abundance of the least-covered step (the value a minimum-pathway rule
uses) and the plain sum, then splits the abundance by contributing species.
"""
import argparse
import csv
from collections import defaultdict

DEFAULT = "data/humann_gene_families.tsv"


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
        records = list(csv.DictReader(handle, delimiter="\t"))

    steps: dict[str, dict[str, int]] = defaultdict(dict)
    by_species: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    totals: dict[str, int] = defaultdict(int)

    for r in records:
        pathway, step, species = r["pathway"], r["step"], r["species"]
        abundance = int(r["abundance"])
        # Two species can carry the same step: sum them, count the step once.
        steps[pathway][step] = steps[pathway].get(step, 0) + abundance
        by_species[pathway][species] += abundance
        totals[pathway] += abundance

    rows = []
    for pathway in totals:
        detected = steps[pathway]
        required = int(next(r["pathway_steps"] for r in records if r["pathway"] == pathway))
        coverage = len(detected) / required
        rows.append(
            [
                pathway,
                f"{len(detected)}/{required}",
                f"{coverage:.2f}",
                str(min(detected.values())),
                str(totals[pathway]),
            ]
        )
    print_table(["pathway", "steps", "coverage", "min_step", "sum"], rows)
    print()

    stratified = []
    for pathway, species_abundances in by_species.items():
        for species, abundance in sorted(
            species_abundances.items(), key=lambda kv: -kv[1]
        ):
            stratified.append(
                [
                    pathway,
                    species,
                    str(abundance),
                    f"{100 * abundance / totals[pathway]:.1f}",
                ]
            )
    print_table(["pathway", "species", "abundance", "share_%"], stratified)


if __name__ == "__main__":
    main()
