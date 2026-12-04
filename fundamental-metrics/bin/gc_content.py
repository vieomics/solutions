#!/usr/bin/env python3
"""Per-read GC content and overall GC content of a tiny FASTA.

Usage:
    python bin/gc_content.py [reads.fa]

With no argument four embedded reads of 10 bp are used.
"""
import sys

EXAMPLE = """>read1
GCGCGCATAT
>read2
ATATATATAT
>read3
GGGCCCTATA
>read4
ACGTACGTAC
"""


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


def gc(seq):
    return sum(1 for b in seq.upper() if b in "GC")


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE
    reads = list(parse(text))

    print("read   length  GC  GC%")
    total_gc = total_len = 0
    for name, seq in reads:
        g = gc(seq)
        total_gc += g
        total_len += len(seq)
        print(f"{name:<6} {len(seq):<7} {g:<3} {g / len(seq) * 100:.1f}%")
    print()
    print(f"overall: {total_gc}/{total_len} bases GC = {total_gc / total_len * 100:.1f}%")


if __name__ == "__main__":
    main()
