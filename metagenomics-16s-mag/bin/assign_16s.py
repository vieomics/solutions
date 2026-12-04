#!/usr/bin/env python3
"""Assign amplicon sequences to SILVA-like references.

Toy stand-in for a naive Bayes classifier such as q2-feature-classifier:
each ASV is compared with every reference sequence, the best match wins,
and the taxonomy is truncated to the rank the identity supports.

Identity is the difflib sequence ratio on the toy region; real classifiers
use alignment scores and confidence models. The reporting logic is the same:
report the rank the match supports, never the rank you would like.

Usage:
    python bin/assign_16s.py --refs data/silva_refs.tsv --asvs data/asvs.tsv
"""
import argparse
import csv
import difflib

# identity -> (rank reported, how many taxonomy fields to keep)
# taxonomy field order: domain;phylum;class;order;family;genus;species
THRESHOLDS = [
    (1.00, "species", 7),
    (0.98, "genus", 6),
    (0.95, "family", 5),
    (0.92, "order", 4),
    (0.88, "phylum", 2),
]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def classify(query, refs):
    best = None
    for ref in refs:
        ratio = difflib.SequenceMatcher(None, query, ref["sequence"]).ratio()
        if best is None or ratio > best[1]:
            best = (ref, ratio)
    ref, identity = best
    for cutoff, rank, keep in THRESHOLDS:
        if identity >= cutoff:
            fields = ref["taxonomy"].split(";")[:keep]
            return ref, identity, rank, ";".join(fields)
    return ref, identity, "unassigned", "Unassigned"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", default="data/silva_refs.tsv")
    ap.add_argument("--asvs", default="data/asvs.tsv")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    refs = read_tsv(args.refs)
    asvs = read_tsv(args.asvs)

    lines = []
    lines.append("asv\treads\tbest_ref\tidentity\tassigned_at\ttaxonomy_assigned")
    assigned_reads = 0
    total_reads = 0
    for asv in asvs:
        reads = int(asv["reads"])
        total_reads += reads
        ref, identity, rank, taxon = classify(asv["sequence"], refs)
        if rank != "unassigned":
            assigned_reads += reads
        lines.append(f"{asv['asv_id']}\t{reads}\t{ref['ref_id']}\t"
                     f"{identity:.3f}\t{rank}\t{taxon}")
    lines.append("")
    pct = 100.0 * assigned_reads / total_reads
    lines.append(f"reads assigned\t{assigned_reads}\t{total_reads - assigned_reads}"
                 f"\tunassigned\t{pct:.1f}%")
    out = "\n".join(lines) + "\n"
    if args.out:
        with open(args.out, "w") as f:
            f.write(out)
    print(out, end="")


if __name__ == "__main__":
    main()
