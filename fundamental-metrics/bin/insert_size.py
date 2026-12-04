#!/usr/bin/env python3
"""Insert size (TLEN) summary from a tiny SAM.

Usage:
    python bin/insert_size.py [reads.sam]

With no argument six embedded alignment lines are used: five proper pairs
and one pair that is not flagged proper, which is excluded.
"""
import sys

EXAMPLE = """read1	99	chr1	1000	60	50M	=	1450	400	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read1	147	chr1	1450	60	50M	=	1000	-400	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read2	99	chr1	2000	60	50M	=	2430	380	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read2	147	chr1	2430	60	50M	=	2000	-380	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read3	99	chr1	3000	60	50M	=	3470	420	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read3	147	chr1	3470	60	50M	=	3000	-420	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read4	99	chr1	4000	60	50M	=	4150	150	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read4	147	chr1	4150	60	50M	=	4000	-150	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read5	99	chr1	5000	60	50M	=	5550	500	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read5	147	chr1	5550	60	50M	=	5000	-500	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read6	65	chr1	6000	0	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
read6	129	chr1	6120	0	50M	*	0	0	50 bases	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
"""
BINS = [(0, 199, "<200"), (200, 399, "200-399"), (400, 499, "400-499"), (500, 10**9, ">=500")]


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE

    total = 0
    sizes = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("@"):
            continue
        total += 1
        flag = int(line.split("\t")[1])
        tlen = int(line.split("\t")[8])
        if not (flag & 0x2) or tlen <= 0:  # keep one mate per proper pair
            continue
        sizes.append(tlen)

    sizes.sort()
    n = len(sizes)
    median = sizes[n // 2] if n % 2 else (sizes[n // 2 - 1] + sizes[n // 2]) / 2
    print(f"alignments: {total} ({total - n} excluded: one mate per proper pair, or not flagged proper)")
    print(f"proper pairs: {n}")
    print(f"insert size (|TLEN|): min {sizes[0]}  median {median:g}  "
          f"mean {sum(sizes) / n:.1f}  max {sizes[-1]}")
    print()
    print("bin      count")
    for lo, hi, label in BINS:
        print(f"{label:<8} {sum(1 for s in sizes if lo <= s <= hi)}")


if __name__ == "__main__":
    main()
