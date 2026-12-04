#!/usr/bin/env python3
"""Write a samplesheet with one valid row and three typical mistakes."""
import argparse
import csv


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rows = [
        {"sample": "S1", "fastq_1": "S1_R1.fastq.gz", "fastq_2": "S1_R2.fastq.gz", "condition": "control"},
        {"sample": "S1", "fastq_1": "S1b_R1.fastq.gz", "fastq_2": "S1b_R2.fastq.gz", "condition": "treated"},
        {"sample": "S2", "fastq_1": "S2_R1.fastq.gz", "fastq_2": "", "condition": "treated"},
        {"sample": "", "fastq_1": "S3_R1.fastq.gz", "fastq_2": "S3_R2.fastq.gz", "condition": "control"},
    ]
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample", "fastq_1", "fastq_2", "condition"])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
