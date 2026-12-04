#!/usr/bin/env python3
"""Parse @RG header lines and show sample, library and platform unit.

Usage:
    python bin/read_groups.py [header.sam]

With no argument an embedded BAM header with three read groups is used.
"""
import sys

EXAMPLE = """@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:248956422
@RG	ID:lane1	SM:sampleA	LB:libA	PL:ILLUMINA	PU:flowcell1.lane1
@RG	ID:lane2	SM:sampleA	LB:libA	PL:ILLUMINA	PU:flowcell1.lane2
@RG	ID:lane3	SM:sampleB	LB:libB	PL:ILLUMINA	PU:flowcell2.lane1
"""
FIELDS = ("ID", "SM", "LB", "PL", "PU")


def main():
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else EXAMPLE

    groups = []
    for line in text.splitlines():
        if not line.startswith("@RG"):
            continue
        entry = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
        groups.append(entry)

    widths = [max(len(f), *(len(g.get(f, "-")) for g in groups)) for f in FIELDS]

    def row(values):
        return "  ".join(v.ljust(w) for v, w in zip(values, widths)).rstrip()

    print(row(FIELDS))
    for g in groups:
        print(row([g.get(f, "-") for f in FIELDS]))

    def values(field):
        seen = []
        for g in groups:
            if g.get(field) and g[field] not in seen:
                seen.append(g[field])
        return seen

    print()
    print(f"read groups:     {len(groups)}")
    print(f"samples (SM):    {', '.join(values('SM'))}")
    print(f"libraries (LB):  {', '.join(values('LB'))}")
    print(f"platform units (PU): {len(values('PU'))}")


if __name__ == "__main__":
    main()
