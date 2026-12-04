#!/usr/bin/env python3
"""Summarise small CNV segments: copy number, size, overlap between samples.

Reads a segment table (sample, chrom, start, end, copy_number), classifies
each segment (DEL / DUP / neutral), and reports how much of each non-proband
segment is covered by a proband segment of the same type on the same
chromosome — the quick check for inherited vs. de novo.

Usage:
    python bin/cnv_summary.py [--segments data/cnv_segments.tsv]
"""
import argparse
import pathlib
import sys
from collections import defaultdict

DEFAULT_SEGMENTS = pathlib.Path(__file__).resolve().parent.parent / "data" / "cnv_segments.tsv"


def call_type(copy_number: int) -> str:
    if copy_number < 2:
        return "DEL"
    if copy_number > 2:
        return "DUP"
    return "neutral"


def overlap(a: tuple[int, int], b: tuple[int, int]) -> int:
    return max(0, min(a[1], b[1]) - max(a[0], b[0]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--segments", type=pathlib.Path, default=DEFAULT_SEGMENTS)
    args = ap.parse_args()

    if not args.segments.exists():
        print(f"file not found: {args.segments}", file=sys.stderr)
        return 1

    with open(args.segments, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle]

    proband = [
        (r["chrom"], (int(r["start"]), int(r["end"])), call_type(int(r["copy_number"])))
        for r in rows if r["sample"] == "proband"
    ]

    by_sample: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_sample[row["sample"]].append(row)

    out = (
        f"{'SAMPLE':<10}{'LOCUS':<26}{'SIZE_kb':<9}{'CN':<4}"
        f"{'CALL':<8}{'OVERLAP_WITH_PROBAND'}"
    )
    print(out)
    print("-" * len(out))
    for sample in sorted(by_sample, key=lambda s: (s != "proband", s)):
        for row in by_sample[sample]:
            start, end = int(row["start"]), int(row["end"])
            size_kb = (end - start) / 1000
            this_type = call_type(int(row["copy_number"]))
            locus = f"{row['chrom']}:{start}-{end}"

            if sample == "proband":
                overlap_txt = "proband"
            else:
                best = 0
                for p_chrom, p_span, p_type in proband:
                    if p_chrom == row["chrom"] and p_type == this_type:
                        best = max(best, overlap((start, end), p_span))
                span = end - start
                if best == 0:
                    overlap_txt = "none"
                else:
                    overlap_txt = f"{best / span:.0%} ({best // 1000} kb, {this_type})"
            print(
                f"{sample:<10}{locus:<26}{size_kb:<9.1f}{row['copy_number']:<4}"
                f"{this_type:<8}{overlap_txt}"
            )

    print("\noverlaps are same-chromosome, same-type; 'none' = no shared event")
    return 0


if __name__ == "__main__":
    sys.exit(main())
