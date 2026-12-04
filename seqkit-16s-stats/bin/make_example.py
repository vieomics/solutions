#!/usr/bin/env python3
"""Write 50 full-length 16S-like sequences with variable length.

The sequences are random, not biological: the point is to show how to read
length and N50 statistics, not to classify anything.
"""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(37)
    with open(args.out, "w", encoding="ascii") as out:
        for i in range(50):
            length = rng.randint(1200, 1600)
            seq = "".join(rng.choice(BASES) for _ in range(length))
            out.write(f">amplicon_{i} length={length}\n")
            for j in range(0, length, 60):
                out.write(seq[j : j + 60] + "\n")


if __name__ == "__main__":
    main()
