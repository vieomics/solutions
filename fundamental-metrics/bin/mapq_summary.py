#!/usr/bin/env python3
"""Count alignments in MAPQ bins from a tiny SAM.

Usage:
    python bin/mapq_summary.py [reads.sam]

With no argument nine embedded alignment lines are used.
"""
import sys

EXAMPLE = """read1	0	chr1	1000	0	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read2	0	chr1	2000	0	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read3	0	chr1	3000	6	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read4	0	chr1	4000	12	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read5	0	chr1	5000	22	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read6	0	chr1	6000	35	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read7	0	chr1	7000	60	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read8	0	chr1	8000	60	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read9	0	chr1	9000	60	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
"""
BINS = [(0, 0, "0"), (1, 9, "1-9"), (10, 29, "10-29"), (30, 59, "30-59"), (60, 10**9, "60")]


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE

    mapqs = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("@"):
            continue
        mapqs.append(int(line.split("\t")[4]))

    total = len(mapqs)
    print(f"alignments: {total}")
    print()
    print("MAPQ bin  count  percent")
    for lo, hi, label in BINS:
        n = sum(1 for q in mapqs if lo <= q <= hi)
        print(f"{label:<9} {n:<6} {n / total * 100:.1f}%")
    keep = sum(1 for q in mapqs if q >= 20)
    print()
    print(f"alignments with MAPQ >= 20: {keep}/{total} ({keep / total * 100:.1f}%)")


if __name__ == "__main__":
    main()
