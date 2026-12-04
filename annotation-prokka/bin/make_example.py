#!/usr/bin/env python3
"""Write a 9 kb contig with five bacterial-style ORFs and spacers."""
import argparse
import random

STOPS = {"TAA", "TAG", "TGA"}
CODONS = [
    a + b + c
    for a in "ACGT"
    for b in "ACGT"
    for c in "ACGT"
    if a + b + c not in STOPS
]


def orf(rng: random.Random, codons: int) -> str:
    return "ATG" + "".join(rng.choice(CODONS) for _ in range(codons)) + "TAA"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = random.Random(47)
    parts = []
    for _ in range(5):
        parts.append("".join(rng.choice("ACGT") for _ in range(250)))
        parts.append(orf(rng, rng.randint(120, 250)))
    parts.append("".join(rng.choice("ACGT") for _ in range(250)))
    seq = "".join(parts)
    with open(args.out, "w", encoding="ascii") as out:
        out.write(">contig_1\n")
        for i in range(0, len(seq), 60):
            out.write(seq[i : i + 60] + "\n")


if __name__ == "__main__":
    main()
