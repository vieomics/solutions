#!/usr/bin/env python3
"""Write a 1 kb reference and 300 reads (100 bp) mapped every 10 bp.

Gives roughly 30x mean coverage with an even profile, so the mosdepth summary
has a number you can check by hand: 300 reads * 100 bp / 1000 bp = 30x.
"""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--sam", required=True)
    args = ap.parse_args()

    rng = random.Random(3)
    ref = "".join(rng.choice(BASES) for _ in range(1000))
    with open(args.ref, "w", encoding="ascii") as handle:
        handle.write(">ref\n")
        for i in range(0, len(ref), 60):
            handle.write(ref[i : i + 60] + "\n")

    with open(args.sam, "w", encoding="ascii") as sam:
        sam.write("@HD\tVN:1.6\tSO:unsorted\n")
        sam.write("@SQ\tSN:ref\tLN:1000\n")
        for i in range(300):
            pos = (i * 3) % 900 + 1
            seq = ref[pos - 1 : pos - 1 + 100]
            sam.write(f"read_{i}\t0\tref\t{pos}\t60\t100M\t*\t0\t0\t{seq}\t{'I' * 100}\n")


if __name__ == "__main__":
    main()
