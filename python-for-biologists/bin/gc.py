#!/usr/bin/env python3
"""Stream a FASTQ and print read id, length and GC fraction as TSV."""
import sys


def records(path):
    with open(path, encoding="ascii") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            seq = handle.readline().strip()
            handle.readline()
            handle.readline()
            yield header[1:].strip(), seq


def gc_fraction(seq: str) -> float:
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq)


def main() -> None:
    path = sys.argv[1]
    print("read\tlength\tgc")
    for name, seq in records(path):
        print(f"{name}\t{len(seq)}\t{gc_fraction(seq):.3f}")


if __name__ == "__main__":
    main()
