#!/usr/bin/env python3
"""Cluster metagenome contigs into bins, composition plus coverage.

Toy stand-in for MetaBAT2/CONCOCT: each contig is reduced to a feature
vector (G+C, three tetranucleotide frequencies, coverage in three samples),
features are standardized across the assembly, and contigs are merged by
single-linkage Euclidean distance under a cutoff.

The resulting bins have no guarantee of being genomes: a contig can join a
bin on composition while its coverage says otherwise, which is exactly the
check a refinement step has to perform.

Usage:
    python bin/bin_contigs.py --contigs data/contigs.tsv --cutoff 2.2
"""
import argparse
import csv
import math
from collections import defaultdict

FEATURES = ["gc", "tn_GATA", "tn_CCGG", "tn_AATC", "cov_s1", "cov_s2", "cov_s3"]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def zscore(rows):
    norm = {}
    for feat in FEATURES:
        values = [float(r[feat]) for r in rows]
        mean = sum(values) / len(values)
        var = sum((v - mean) ** 2 for v in values) / len(values)
        sd = math.sqrt(var) or 1.0
        norm[feat] = (mean, sd)
    return [[(float(r[f]) - norm[f][0]) / norm[f][1] for f in FEATURES]
            for r in rows]


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


class Union:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, i, j):
        self.parent[self.find(i)] = self.find(j)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contigs", default="data/contigs.tsv")
    ap.add_argument("--cutoff", type=float, default=2.2)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    rows = read_tsv(args.contigs)
    feats = zscore(rows)
    n = len(rows)
    uf = Union(n)
    for i in range(n):
        for j in range(i + 1, n):
            if distance(feats[i], feats[j]) <= args.cutoff:
                uf.union(i, j)

    clusters = defaultdict(list)
    for i in range(n):
        clusters[uf.find(i)].append(i)

    groups = sorted(clusters.values(),
                    key=lambda g: -sum(int(rows[i]["length_bp"]) for i in g))
    lines = []
    bin_no = 0
    singles = []
    for group in groups:
        if len(group) == 1:
            singles.append(group[0])
            continue
        bin_no += 1
        total = sum(int(rows[i]["length_bp"]) for i in group)
        ids = ",".join(rows[i]["contig_id"] for i in group)
        mean_cov = [sum(float(rows[i][c]) for i in group) / len(group)
                    for c in ("cov_s1", "cov_s2", "cov_s3")]
        cov_txt = "/".join(f"{v:.1f}" for v in mean_cov)
        gc = sum(float(rows[i]["gc"]) for i in group) / len(group)
        lines.append(f"bin_{bin_no}\t{len(group)}\t{total}\t{gc:.3f}\t{cov_txt}\t{ids}")
    lines.append("")
    for i in singles:
        lines.append(f"unassigned\t{rows[i]['contig_id']}"
                     f"\tno contig within cutoff\t{args.cutoff}")
    out = "\n".join(lines) + "\n"
    header = "bin\tn_contigs\ttotal_length\tmean_gc\tcov_s1/s2/s3\tcontigs"
    text = header + "\n" + out
    if args.out:
        with open(args.out, "w") as f:
            f.write(text)
    print(text, end="")


if __name__ == "__main__":
    main()
