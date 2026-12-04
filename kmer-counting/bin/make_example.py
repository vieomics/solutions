#!/usr/bin/env python3
"""Write a sequence with a repeated motif so k-mer counts are not uniform."""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(43)
    motif = "ACGTACGTACGTACGT"
    seq = "".join(rng.choice(BASES) for _ in range(500)) + motif * 20 + "".join(
        rng.choice(BASES) for _ in range(500)
    )
    with open(args.out, "w", encoding="ascii") as out:
        out.write(">example\n")
        for i in range(0, len(seq), 60):
            out.write(seq[i : i + 60] + "\n")


if __name__ == "__main__":
    main()
