#!/usr/bin/env python3
"""Per-position mean quality from a tiny FASTQ.

Usage:
    python bin/quality_profile.py [reads.fastq]

With no argument four embedded reads of 8 bp are used: quality is high at
the start of every read and falls towards the 3' end.
"""
import sys

EXAMPLE = """@read1
ACGTACGT
+
IIIIIIII
@read2
TGCATGCA
+
IIIIIIII
@read3
GATTACAG
+
IIIIII55
@read4
CCGTAGTA
+
III55555
"""
OFFSET = 33


def parse(text):
    lines = [line.rstrip("\n") for line in text.splitlines() if line.strip()]
    for i in range(0, len(lines), 4):
        yield lines[i][1:], lines[i + 1], lines[i + 3]


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE
    reads = list(parse(text))
    length = len(reads[0][1])
    if any(len(seq) != length for _, seq, _ in reads):
        sys.exit("error: reads have different lengths")

    print("pos  mean Q")
    means = []
    for pos in range(length):
        mean = sum(ord(qual[pos]) - OFFSET for _, _, qual in reads) / len(reads)
        means.append(mean)
        print(f"{pos + 1:<4} {mean:.1f}")
    print()
    print(f"{len(reads)} reads x {length} bp, overall mean Q {sum(means) / len(means):.1f}")


if __name__ == "__main__":
    main()
