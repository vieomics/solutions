#!/usr/bin/env python3
"""Filter AMR search hits and report one call per gene.

Hits come from a search of assembled contigs against a resistance database.
The script applies identity and coverage thresholds, keeps the best hit per
gene when the same gene is found on more than one contig, and marks genes
that are expected in the species rather than acquired.
"""
import argparse
import csv

DEFAULT = "data/amr_hits.tsv"
MIN_IDENTITY = 90.0
MIN_COVERAGE = 80.0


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

    passing, rejected = [], []
    for r in records:
        identity = float(r["pct_identity"])
        coverage = float(r["pct_coverage"])
        if identity < args.min_identity:
            rejected.append([r["gene"], f"identity {identity:g} < {args.min_identity:g}"])
        elif coverage < args.min_coverage:
            rejected.append([r["gene"], f"coverage {coverage:g} < {args.min_coverage:g}"])
        else:
            passing.append(r)

    # One call per gene: keep the hit with the highest identity, then coverage.
    best: dict[str, dict] = {}
    for r in passing:
        gene = r["gene"]
        if gene not in best or (
            float(r["pct_identity"]),
            float(r["pct_coverage"]),
        ) > (float(best[gene]["pct_identity"]), float(best[gene]["pct_coverage"])):
            best[gene] = r

    kept = [
        [
            gene,
            r["contig"],
            r["pct_identity"],
            r["pct_coverage"],
            r["intrinsic"],
        ]
        for gene, r in best.items()
    ]
    print_table(["gene", "contig", "identity", "coverage", "intrinsic"], kept)
    print()
    if rejected:
        print_table(["rejected_gene", "reason"], rejected)
        print()
    print(
        f"summary: {len(records)} raw hits -> {len(passing)} pass thresholds -> "
        f"{len(kept)} reported ({len(passing) - len(kept)} duplicate removed)"
    )
    intrinsic = [g for g, r in best.items() if r["intrinsic"] == "yes"]
    print(f"intrinsic, expected in this species: {', '.join(intrinsic) or 'none'}")


if __name__ == "__main__":
    main()
