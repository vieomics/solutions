#!/usr/bin/env python3
"""Write a 2 kb reference and reads carrying one SNP at position 1000."""
import argparse
import random

BASES = "ACGT"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--sam", required=True)
    args = ap.parse_args()

    rng = random.Random(29)
    ref = "".join(rng.choice(BASES) for _ in range(2000))
    variant_pos = 1000
    alt = "A" if ref[variant_pos - 1] != "A" else "C"

    with open(args.ref, "w", encoding="ascii") as out:
        out.write(">ref\n")
        for i in range(0, len(ref), 60):
            out.write(ref[i : i + 60] + "\n")

    with open(args.sam, "w", encoding="ascii") as sam:
        sam.write("@HD\tVN:1.6\tSO:unsorted\n")
        sam.write("@SQ\tSN:ref\tLN:2000\n")
        for i in range(300):
            pos = (i * 6) % 1800 + 1
            seq = ref[pos - 1 : pos - 1 + 100]
            if pos <= variant_pos <= pos + 99:
                offset = variant_pos - pos
                seq = seq[:offset] + alt + seq[offset + 1 :]
            sam.write(f"read_{i}\t0\tref\t{pos}\t60\t100M\t*\t0\t0\t{seq}\t{'I' * 100}\n")


if __name__ == "__main__":
    main()
