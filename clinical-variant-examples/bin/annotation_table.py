#!/usr/bin/env python3
"""Build a VEP/SnpEff-style consequence table, standard library only.

Reads a small annotation table, ranks each variant by the severity of its
consequence (splice and frameshift/stop first, then missense, then the rest),
and prints the table sorted from most to least severe with a severity rank.

Usage:
    python bin/annotation_table.py [--table data/annotation.tsv]
"""
import argparse
import pathlib
import sys

DEFAULT_TABLE = pathlib.Path(__file__).resolve().parent.parent / "data" / "annotation.tsv"

# Severity order used by VEP's "most severe consequence" ranking, reduced to
# the consequence types present in this example (lower = more severe).
SEVERITY = {
    "splice_acceptor_variant": 1,
    "splice_donor_variant": 2,
    "frameshift_variant": 3,
    "stop_gained": 4,
    "missense_variant": 5,
    "inframe_indel": 6,
    "synonymous_variant": 7,
    "5_prime_UTR_variant": 8,
    "3_prime_UTR_variant": 9,
    "intron_variant": 10,
    "intergenic_variant": 11,
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table", type=pathlib.Path, default=DEFAULT_TABLE)
    args = ap.parse_args()

    if not args.table.exists():
        print(f"file not found: {args.table}", file=sys.stderr)
        return 1

    with open(args.table, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle]

    for row in rows:
        row["rank"] = SEVERITY.get(row["consequence"], len(SEVERITY) + 1)
    rows.sort(key=lambda r: (r["rank"], r["gene"]))

    out = (
        f"{'RANK':<6}{'VARIANT':<24}{'GENE':<8}{'CONSEQUENCE':<22}"
        f"{'IMPACT':<10}{'HGVS_C':<16}HGVS_P"
    )
    print(out)
    print("-" * len(out))
    for row in rows:
        variant = f"{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}"
        print(
            f"{row['rank']:<6}{variant:<24}{row['gene']:<8}"
            f"{row['consequence']:<22}{row['impact']:<10}"
            f"{row['hgvs_c']:<16}{row['hgvs_p']}"
        )

    impact_counts: dict[str, int] = {}
    for row in rows:
        impact_counts[row["impact"]] = impact_counts.get(row["impact"], 0) + 1
    tally = ", ".join(f"{k}={v}" for k, v in sorted(impact_counts.items()))
    print(f"\n{len(rows)} annotated variants: {tally}")
    print("impact is the tool's label; rank is the consequence severity order")
    return 0


if __name__ == "__main__":
    sys.exit(main())
