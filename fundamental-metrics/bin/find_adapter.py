#!/usr/bin/env python3
"""Search for a known adapter motif in reads.

Usage:
    python bin/find_adapter.py [reads.fastq] [motif]

With no arguments three embedded reads are searched for the Illumina
TruSeq motif AGATCGGAAGAGC.
"""
import sys

EXAMPLE = """@read1
ACGTACGTTGCATGCAT
+
IIIIIIIIIIIIIIII
@read2
ACGTACGTTGAGATCGGAAGAGCACACGTCTGAACTCCAGTCA
+
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
@read3
AGATCGGAAGAGCACACGTCTGAACTCCAGTCAGGCTAA
+
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
"""
DEFAULT_MOTIF = "AGATCGGAAGAGC"  # Illumina TruSeq read-through motif


def parse(text):
    lines = [line.rstrip("\n") for line in text.splitlines() if line.strip()]
    for i in range(0, len(lines), 4):
        yield lines[i][1:], lines[i + 1]


def main():
    args = sys.argv[1:]
    fastq = open(args[0]).read() if args else EXAMPLE
    motif = args[1] if len(args) > 1 else DEFAULT_MOTIF

    hits = 0
    reads = list(parse(fastq))
    print(f"motif: {motif} ({len(motif)} bp)")
    print()
    print("read   read length  adapter position")
    for name, seq in reads:
        pos = seq.find(motif)
        if pos >= 0:
            hits += 1
        print(f"{name:<6} {len(seq):<12} {'-' if pos < 0 else pos + 1}")
    print()
    print(f"{hits}/{len(reads)} reads contain the motif")


if __name__ == "__main__":
    main()
