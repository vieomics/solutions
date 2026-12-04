#!/usr/bin/env python3
"""Validate a samplesheet before a pipeline run.

Checks: required columns, non-empty sample, unique sample names, paired files
present when one mate is given, and files that exist under --root.
Exit code 1 when any check fails, so it can gate a job.
"""
import argparse
import csv
import pathlib
import sys

REQUIRED = ["sample", "fastq_1", "fastq_2"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("sheet")
    ap.add_argument("--root", default=".")
    args = ap.parse_args()

    root = pathlib.Path(args.root)
    problems: list[str] = []
    seen: set[str] = set()

    with open(args.sheet, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in REQUIRED if c not in (reader.fieldnames or [])]
        if missing:
            print(f"missing columns: {', '.join(missing)}")
            return 1

        for line, row in enumerate(reader, start=2):
            name = (row.get("sample") or "").strip()
            if not name:
                problems.append(f"line {line}: empty sample name")
                continue
            if name in seen:
                problems.append(f"line {line}: duplicate sample {name}")
            seen.add(name)

            mates = [(row.get("fastq_1") or "").strip(), (row.get("fastq_2") or "").strip()]
            if bool(mates[0]) != bool(mates[1]):
                problems.append(f"line {line}: only one mate given for {name}")
            for mate in filter(None, mates):
                if not (root / mate).exists():
                    problems.append(f"line {line}: file not found: {mate}")

    if problems:
        print(f"{len(problems)} problem(s):")
        for problem in problems:
            print(f"- {problem}")
        return 1

    print("samplesheet ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
