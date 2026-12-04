#!/usr/bin/env python3
"""Star allele -> diplotype -> phenotype, standard library only.

Looks each star allele up in the definition table, sums the activity of the
two alleles in a diplotype, and maps the total to a phenotype with simple
CPIC-style thresholds:
    0        -> poor metabolizer
    0 < a < 2 -> intermediate metabolizer
    2 <= a < 3 -> normal metabolizer
    3 <= a < 4 -> rapid metabolizer
    a >= 4    -> ultrarapid metabolizer

Usage:
    python bin/pgx_diplotype.py --call CYP2C19:*1/*2 --call CYP2D6:*4/*10
    (defaults to three example calls when --call is not given)
"""
import argparse
import pathlib
import sys
from collections import defaultdict

DEFAULT_TABLE = pathlib.Path(__file__).resolve().parent.parent / "data" / "pgx_star_alleles.tsv"
DEFAULT_CALLS = ["CYP2C19:*1/*2", "CYP2D6:*4/*10", "DPYD:*1/*2A"]


def phenotype(score: float) -> str:
    if score == 0:
        return "poor metabolizer"
    if score < 2:
        return "intermediate metabolizer"
    if score < 3:
        return "normal metabolizer"
    if score < 4:
        return "rapid metabolizer"
    return "ultrarapid metabolizer"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table", type=pathlib.Path, default=DEFAULT_TABLE)
    ap.add_argument("--call", action="append", metavar="GENE:ALLELE/ALLELE",
                    help="diplotype to resolve; repeatable")
    args = ap.parse_args()
    calls = args.call or DEFAULT_CALLS

    if not args.table.exists():
        print(f"file not found: {args.table}", file=sys.stderr)
        return 1

    alleles: dict[str, dict[str, tuple[str, float]]] = defaultdict(dict)
    with open(args.table, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            alleles[row["gene"]][row["star_allele"]] = (
                row["function"],
                float(row["activity"]),
            )

    out = f"{'GENE':<10}{'DIPLOTYPE':<14}{'ALLELES':<48}{'ACTIVITY':<10}PHENOTYPE"
    print(out)
    print("-" * len(out))
    ok = True
    for call in calls:
        gene, sep, diplotype = call.partition(":")
        if not sep or gene not in alleles:
            print(f"{gene:<10}{diplotype:<14}unknown gene", file=sys.stderr)
            ok = False
            continue
        names = diplotype.split("/")
        if len(names) != 2 or any(n not in alleles[gene] for n in names):
            print(f"{gene:<10}{diplotype:<14}unknown allele", file=sys.stderr)
            ok = False
            continue
        functions = [alleles[gene][n][0] for n in names]
        score = sum(alleles[gene][n][1] for n in names)
        func_txt = ", ".join(
            f"{n}={f}" for n, f in zip(names, functions)
        )
        print(
            f"{gene:<10}{diplotype:<14}{func_txt:<48}{score:<10g}"
            f"{phenotype(score)}"
        )

    print("\nactivity = sum of the two allele activities (simplified CPIC-style)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
