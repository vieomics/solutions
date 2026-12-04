#!/usr/bin/env python3
"""Write a 5 kb reference and a draft assembly with two contigs.

One contig introduces a SNP and a deletion against the reference, so QUAST
reports mismatches and indels instead of a perfect assembly. The point is to
have something to read in the report, not to model a real error profile.
"""
import argparse
import random

BASES = "ACGT"


def mutate(seq: str, position: int, base: str) -> str:
    return seq[:position] + base + seq[position + 1 :]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--assembly", required=True)
    args = ap.parse_args()

    rng = random.Random(23)
    ref = "".join(rng.choice(BASES) for _ in range(5000))
    with open(args.ref, "w", encoding="ascii") as out:
        out.write(">ref\n")
        for i in range(0, len(ref), 60):
            out.write(ref[i : i + 60] + "\n")

    contig1 = mutate(ref[:2500], 1200, "A" if ref[1200] != "A" else "C")
    contig1 = contig1[:1800] + contig1[1805:]  # 5 bp deletion
    contig2 = ref[2500:5000]
    with open(args.assembly, "w", encoding="ascii") as out:
        out.write(">contig_1\n" + "\n".join(contig1[i : i + 60] for i in range(0, len(contig1), 60)) + "\n")
        out.write(">contig_2\n" + "\n".join(contig2[i : i + 60] for i in range(0, len(contig2), 60)) + "\n")


if __name__ == "__main__":
    main()
