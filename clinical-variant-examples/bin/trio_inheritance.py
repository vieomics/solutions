#!/usr/bin/env python3
"""Trio inheritance logic: de novo, recessive, compound heterozygous.

Reads a small table with father/mother/child genotypes and classifies each
variant present in the child:
  - de novo:             child carries the allele, both parents are 0/0
  - recessive hom:       child is 1/1, both parents are carriers (0/1)
  - compound het (in trans): two heterozygous variants in the same gene,
    one inherited from each parent
  - inherited:           present in the child and in at least one parent
  - not in child / uninformative otherwise

Usage:
    python bin/trio_inheritance.py [--table data/trio.tsv]
"""
import argparse
import pathlib
import sys
from collections import defaultdict

DEFAULT_TABLE = pathlib.Path(__file__).resolve().parent.parent / "data" / "trio.tsv"


def carrier_count(parents: list[str]) -> int:
    return sum(1 for g in parents if g == "0/1")


def classify(row: dict) -> str | None:
    """Classify a single variant; returns None when a parent must be named."""
    father, mother, child = row["father"], row["mother"], row["child"]
    if child == "./.":
        return "uninformative (no call in child)"
    if child == "0/0":
        return "not in child"
    parents = [father, mother]
    if child == "1/1":
        if parents == ["0/1", "0/1"]:
            return "recessive homozygous (both parents carriers)"
        return "homozygous, parents do not fit recessive model"
    # child is heterozygous
    if parents == ["0/0", "0/0"]:
        return "de novo"
    return None  # resolved by the compound-het pass below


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

    # Compound het: heterozygous child, exactly one carrier parent, two such
    # variants in the same gene -> in trans if the carriers differ.
    het_by_gene = defaultdict(list)
    for row in rows:
        if row["child"] == "0/1" and carrier_count([row["father"], row["mother"]]) == 1:
            het_by_gene[row["gene"]].append(row)

    compound: dict[str, str] = {}
    for gene, group in het_by_gene.items():
        if len(group) < 2:
            continue
        carriers = {"father" if r["father"] == "0/1" else "mother" for r in group}
        if len(carriers) > 1:
            for r in group:
                compound[r["variant"]] = "compound het (in trans, one per parent)"

    out_header = f"{'VARIANT':<8}{'GENE':<10}{'FATHER':<8}{'MOTHER':<8}{'CHILD':<8}CLASSIFICATION"
    print(out_header)
    print("-" * len(out_header))
    for row in rows:
        verdict = compound.get(row["variant"]) or classify(row)
        if verdict is None:
            parent = "father" if row["father"] == "0/1" else "mother"
            verdict = f"inherited from {parent}"
        print(
            f"{row['variant']:<8}{row['gene']:<10}{row['father']:<8}"
            f"{row['mother']:<8}{row['child']:<8}{verdict}"
        )

    de_novo = sum(1 for r in rows if r["child"] != "./." and r["child"] != "0/0"
                  and r["father"] == "0/0" and r["mother"] == "0/0")
    print(f"\n{len(rows)} variants, {de_novo} de novo, {len(compound)} compound het")
    return 0


if __name__ == "__main__":
    sys.exit(main())
