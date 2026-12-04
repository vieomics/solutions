#!/usr/bin/env python3
"""Write a small FASTQ so a streaming pipeline has something to read."""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(5)
    with open(args.out, "w", encoding="ascii") as handle:
        for i in range(500):
            length = rng.choice([50, 75, 100, 150])
            seq = "".join(rng.choice(BASES) for _ in range(length))
            handle.write(f"@read_{i}\n{seq}\n+\n{'I' * length}\n")


if __name__ == "__main__":
    main()
