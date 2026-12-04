#!/usr/bin/env python3
"""Count k-mers in a FASTA and print the top 20 by frequency."""
import argparse
from collections import Counter


def read_fasta(path: str) -> str:
    parts: list[str] = []
    with open(path, encoding="ascii") as handle:
        for line in handle:
            if not line.startswith(">"):
                parts.append(line.strip())
    return "".join(parts)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("--k", type=int, default=15)
    args = ap.parse_args()

    seq = read_fasta(args.fasta)
    counts = Counter(seq[i : i + args.k] for i in range(len(seq) - args.k + 1))
    print("kmer\tcount")
    for kmer, count in counts.most_common(20):
        print(f"{kmer}\t{count}")


if __name__ == "__main__":
    main()
