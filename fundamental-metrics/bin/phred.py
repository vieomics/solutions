#!/usr/bin/env python3
"""Convert Phred scores to error probabilities and decode a quality string.

Usage:
    python bin/phred.py [quality_string]

The quality string uses the Phred+33 offset. With no argument a short
embedded example string is used.
"""
import sys

EXAMPLE = "IIII5555####"  # Q40 x4, Q20 x4, Q2 x4 (ASCII 73, 53, 35)
OFFSET = 33


def error_probability(q):
    return 10 ** (-q / 10)


def main():
    quality = sys.argv[1] if len(sys.argv) > 1 else EXAMPLE

    print("score  P(error)  accuracy")
    for q in (10, 20, 30, 40):
        p = error_probability(q)
        print(f"Q{q:<4}  {p:<9.4g}  {(1 - p) * 100:.2f}%")

    scores = [ord(c) - OFFSET for c in quality]
    mean = sum(scores) / len(scores)
    at30 = sum(1 for q in scores if q >= 30)

    print()
    print(f"quality string: {quality}")
    print(f"base Q:         {' '.join(str(q) for q in scores)}")
    print(f"mean Q:         {mean:.1f}")
    print(f"bases >= Q30:   {at30}/{len(scores)} ({at30 / len(scores) * 100:.1f}%)")


if __name__ == "__main__":
    main()
