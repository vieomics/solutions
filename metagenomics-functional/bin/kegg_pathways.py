#!/usr/bin/env python3
"""Map KO hits to KEGG pathways and score pathway completeness.

Two tables are read: the KO assigned to each predicted gene, and the KO
members of each pathway (a small hand-made subset, not the full KEGG
mapping). Completeness is the fraction of a pathway's KOs found in the hits.
"""
import argparse
import csv
from collections import defaultdict

DEFAULT_HITS = "data/kegg_ko_hits.tsv"
DEFAULT_PATHWAYS = "data/kegg_pathways.tsv"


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
    ap.add_argument("hits", nargs="?", default=DEFAULT_HITS)
    ap.add_argument("pathways", nargs="?", default=DEFAULT_PATHWAYS)
    args = ap.parse_args()

    with open(args.hits, encoding="ascii", newline="") as handle:
        genes = list(csv.DictReader(handle, delimiter="\t"))
    with open(args.pathways, encoding="ascii", newline="") as handle:
        membership = list(csv.DictReader(handle, delimiter="\t"))

    found = {r["ko"] for r in genes if r["ko"]}
    assigned = sum(1 for r in genes if r["ko"])

    required: dict[str, list[str]] = defaultdict(list)
    for r in membership:
        if r["ko"] not in required[r["pathway"]]:
            required[r["pathway"]].append(r["ko"])

    rows, missing = [], []
    for pathway, kos in required.items():
        present = [ko for ko in kos if ko in found]
        absent = [ko for ko in kos if ko not in found]
        rows.append(
            [
                pathway,
                str(len(present)),
                str(len(kos)),
                f"{100 * len(present) / len(kos):.0f}%",
            ]
        )
        if absent:
            missing.append(f"{pathway} ({', '.join(absent)})")
    print_table(["pathway", "found", "required", "completeness"], rows)
    print()

    used = {ko for kos in required.values() for ko in kos if ko in found}
    print(
        f"genes: {len(genes)} | KO assigned: {assigned} ({100 * assigned / len(genes):.0f}%) "
        f"| assigned KO in these pathways: {len(used)}"
    )
    print(f"assigned KO outside these pathways: {', '.join(sorted(found - used))}")
    for item in missing:
        print(f"missing: {item}")


if __name__ == "__main__":
    main()
