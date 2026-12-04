#!/usr/bin/env python3
"""Write a tiny SAM where half the reads are PCR duplicates.

Every pair shares a start position and sequence with an earlier read, so
samtools markdup should flag roughly half the alignments as duplicates.
"""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rng = random.Random(13)
    ref = "".join(rng.choice(BASES) for _ in range(2000))
    with open(args.out, "w", encoding="ascii") as sam:
        sam.write("@HD\tVN:1.6\tSO:unsorted\n")
        sam.write("@SQ\tSN:ref\tLN:2000\n")
        originals = []
        for i in range(100):
            pos = 100 + i * 10
            seq = ref[pos - 1 : pos - 1 + 100]
            originals.append((pos, seq))
            sam.write(f"orig_{i}\t99\tref\t{pos}\t60\t100M\t=\t{pos + 200}\t300\t{seq}\t{'I' * 100}\n")
            sam.write(f"orig_{i}\t147\tref\t{pos + 200}\t60\t100M\t=\t{pos}\t-300\t{seq}\t{'I' * 100}\n")
        for i, (pos, seq) in enumerate(originals):
            sam.write(f"dup_{i}\t99\tref\t{pos}\t60\t100M\t=\t{pos + 200}\t300\t{seq}\t{'I' * 100}\n")
            sam.write(f"dup_{i}\t147\tref\t{pos + 200}\t60\t100M\t=\t{pos}\t-300\t{seq}\t{'I' * 100}\n")


if __name__ == "__main__":
    main()
