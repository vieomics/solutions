#!/usr/bin/env python3
"""Variant allele frequency from a small VCF-like table.

Usage:
    python bin/vaf.py [variants.tsv]

The table has the columns CHROM, POS, REF, ALT, DP and AD (ref,alt).
With no argument four embedded sites are used.
"""
import sys

EXAMPLE = """#CHROM	POS	REF	ALT	DP	AD
chr1	100	A	T	50	40,10
chr1	200	C	G	30	15,15
chr1	300	G	A	20	19,1
chr1	400	T	C	100	95,5
"""


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE

    print("site          DP   AD (ref,alt)  VAF")
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        chrom, pos, ref, alt, dp, ad = line.split("\t")
        ref_n, alt_n = (int(x) for x in ad.split(","))
        vaf = alt_n / int(dp)
        print(f"{chrom}:{pos} {ref}>{alt}  {dp:<4} {ad:<13} {vaf:.3f} ({vaf * 100:.1f}%)")


if __name__ == "__main__":
    main()
