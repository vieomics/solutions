#!/usr/bin/env python3
"""Summarise VFDB hits by mechanism after applying search thresholds.

Each row is one protein hit against the VFDB set. The script applies an
identity and an alignment-coverage threshold, then reports how many hits
each virulence category keeps and which hits were dropped and why.
"""
import argparse
import csv
from collections import defaultdict

DEFAULT = "data/vfdb_hits.tsv"
MIN_IDENTITY = 80.0
MIN_COVERAGE = 70.0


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
    ap.add_argument("--min-identity", type=float, default=MIN_IDENTITY)
    ap.add_argument("--min-coverage", type=float, default=MIN_COVERAGE)
    args = ap.parse_args()

    with open(args.table, encoding="ascii", newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))

    hits: dict[str, int] = defaultdict(int)
    passing: dict[str, int] = defaultdict(int)
    rejected = []
    for r in records:
        identity = float(r["pct_identity"])
        coverage = float(r["pct_coverage"])
        hits[r["vf_category"]] += 1
        if identity < args.min_identity:
            rejected.append([r["gene"], f"identity {identity:g} < {args.min_identity:g}"])
        elif coverage < args.min_coverage:
            rejected.append([r["gene"], f"coverage {coverage:g} < {args.min_coverage:g}"])
        else:
            passing[r["vf_category"]] += 1

    rows = []
    for category in sorted(hits):
        rows.append([category, str(hits[category]), str(passing[category])])
    rows.append(["total", str(sum(hits.values())), str(sum(passing.values()))])
    print_table(["vf_category", "hits", "passing"], rows)
    print()
    if rejected:
        print_table(["rejected_gene", "reason"], rejected)
        print()

    kept_core = sum(
        1
        for r in records
        if float(r["pct_identity"]) >= args.min_identity
        and float(r["pct_coverage"]) >= args.min_coverage
        and r["dataset"] == "core"
    )
    kept_backup = sum(passing.values()) - kept_core
    print(
        f"thresholds: identity >={args.min_identity:g}, coverage >={args.min_coverage:g} | "
        f"core set {kept_core}, backup set {kept_backup}"
    )


if __name__ == "__main__":
    main()
