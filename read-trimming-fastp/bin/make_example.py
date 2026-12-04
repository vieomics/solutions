#!/usr/bin/env python3
"""Generate a tiny FASTQ with a known adapter and low-quality 3' bases."""
import argparse
import random

ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(11)
    with open(args.out, "w", encoding="ascii") as out:
        for i in range(300):
            insert = "".join(rng.choice(BASES) for _ in range(60))
            seq = (insert + ADAPTER)[:95]
            qual = "I" * 60 + "#" * (len(seq) - 60)
            out.write(f"@raw_{i}\n{seq}\n+\n{qual}\n")


if __name__ == "__main__":
    main()
