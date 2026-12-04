#!/usr/bin/env python3
"""Write a small FASTQ with an adapter so fastp produces a report."""
import argparse
import random

ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(17)
    with open(args.out, "w", encoding="ascii") as out:
        for i in range(300):
            insert = "".join(rng.choice(BASES) for _ in range(60))
            seq = (insert + ADAPTER)[:95]
            out.write(f"@r{i}\n{seq}\n+\n{'I' * 60}{'#' * (len(seq) - 60)}\n")


if __name__ == "__main__":
    main()
