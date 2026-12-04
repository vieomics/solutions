#!/usr/bin/env python3
"""Compute N50 and L50 from a tiny FASTA.

Usage:
    python bin/n50.py [contigs.fa]

With no argument four embedded contigs of 4, 3, 2 and 1 kb are used —
the worked example from the blog post.
"""
import sys

EXAMPLE = "".join(
    f">contig_{i}\n{'A' * length}\n"
    for i, length in enumerate((4000, 3000, 2000, 1000), 1)
)


def parse(text):
    name, seq = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE
    lengths = sorted((len(seq) for _, seq in parse(text)), reverse=True)

    total = sum(lengths)
    half = total / 2
    running = 0
    n50 = l50 = 0
    for i, length in enumerate(lengths, 1):
        running += length
        if running >= half:
            n50, l50 = length, i
            break

    print(f"contigs:      {len(lengths)}")
    print(f"total length: {total} bp")
    print(f"largest:      {lengths[0]} bp")
    print(f"N50:          {n50} bp")
    print(f"L50:          {l50} contigs (half of the assembly is {half:.0f} bp)")


if __name__ == "__main__":
    main()
