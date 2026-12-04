#!/usr/bin/env python3
"""Write a tiny FASTQ with a known adapter and a quality tail.

The file is small on purpose: it exercises FastQC end to end in seconds and
does not need a reference or a database. Reads are deterministic so the
report is stable.
"""
import argparse
import random

ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
BASES = "ACGT"


def make_read(rng: random.Random, length: int, with_adapter: bool) -> tuple[str, str]:
    seq = "".join(rng.choice(BASES) for _ in range(length))
    if with_adapter:
        seq = seq[: length // 2] + ADAPTER[: length // 2]
    # First 20 bases high quality, then a gradual drop.
    qual = "".join(chr(33 + (38 if i < 20 else max(2, 38 - (i - 20)))) for i in range(len(seq)))
    return seq, qual


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--reads", type=int, default=400)
    ap.add_argument("--length", type=int, default=75)
    args = ap.parse_args()

    rng = random.Random(7)
    with open(args.out, "w", encoding="ascii") as handle:
        for index in range(args.reads):
            seq, qual = make_read(rng, args.length, with_adapter=index % 10 == 0)
            handle.write(f"@example_{index}\n{seq}\n+\n{qual}\n")


if __name__ == "__main__":
    main()
