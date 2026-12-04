#!/usr/bin/env python3
"""Parse a 4-line FASTQ and show the header, sequence and quality of each record.

Usage:
    python bin/inspect_fastq.py [reads.fastq]

With no argument a tiny three-record FASTQ embedded below is used, so the
example runs without downloading anything.
"""
import sys

EXAMPLE = """@A00123:45:H7G2LDSX2:1:1101:1000:2000 1:N:0:ACGTACGT
GCTAAAGACAATTACA
+
IIIIIIIIIIIIIIII
@A00123:45:H7G2LDSX2:1:1101:1001:2001 1:N:0:ACGTACGT
GATCACAGTCTACACT
+
55555IIIIIIIIIII
@A00123:45:H7G2LDSX2:1:1101:1002:2002 1:N:0:ACGTACGT
AGATCGGAAGAGCACA
+
IIIIIIII########
"""


def parse(text):
    """Yield (header, sequence, quality) for every four-line record."""
    lines = [line.rstrip("\n") for line in text.splitlines() if line.strip()]
    if len(lines) % 4:
        sys.exit(f"error: {len(lines)} non-empty lines, not a multiple of 4")
    for i in range(0, len(lines), 4):
        header, seq, plus, qual = lines[i:i + 4]
        if not header.startswith("@"):
            sys.exit(f"error: line {i + 1} does not start with @")
        if not plus.startswith("+"):
            sys.exit(f"error: line {i + 3} does not start with +")
        if len(seq) != len(qual):
            sys.exit(f"error: record {header} has {len(seq)} bases but {len(qual)} quality values")
        yield header[1:], seq, qual


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE
    records = list(parse(text))
    for n, (header, seq, qual) in enumerate(records, 1):
        print(f"--- record {n}")
        print(f"header   {header}")
        print(f"sequence {seq}")
        print(f"quality  {qual}")
        print(f"length   {len(seq)} bp")
    print()
    print(f"{len(records)} records; sequence and quality lengths match in all of them")


if __name__ == "__main__":
    main()
