#!/usr/bin/env python3
"""Write a small FASTQ for the pipeline."""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(41)
    with open(args.out, "w", encoding="ascii") as out:
        for i in range(300):
            seq = "".join(rng.choice(BASES) for _ in range(100))
            out.write(f"@read_{i}\n{seq}\n+\n{'I' * 100}\n")


if __name__ == "__main__":
    main()
