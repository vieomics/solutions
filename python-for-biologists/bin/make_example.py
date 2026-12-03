#!/usr/bin/env python3
"""Write a small FASTQ with two GC classes for the GC script to summarise."""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(31)
    with open(args.out, "w", encoding="ascii") as out:
        for i in range(200):
            gc_bias = 0.3 if i % 2 == 0 else 0.6
            seq = "".join(
                rng.choices("GCAT", weights=[gc_bias, gc_bias, 1 - gc_bias, 1 - gc_bias])[0]
                for _ in range(100)
            )
            out.write(f"@read_{i}\n{seq}\n+\n{'I' * len(seq)}\n")


if __name__ == "__main__":
    main()
