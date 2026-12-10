#!/usr/bin/env python3
"""Convert a cohort VCF directly to a 0/1/2 TSV matrix (no depth loop).

Usage: vcf_to_matrix.py <cohort.vcf.gz> <phenotypes.csv> <out_prefix>
"""
import csv
import gzip
import subprocess
import sys


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def main():
    vcf, pheno, prefix = sys.argv[1:4]
    samples = subprocess.run(["bcftools", "query", "-l", vcf],
                             capture_output=True, text=True).stdout.split()

    ph = {}
    with open(pheno) as fh:
        for r in csv.DictReader(fh):
            ph[r.get("run") or r.get("sample")] = r.get("phenotype", "NA")

    rows = []
    with open_text(vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            gts = [g.split(":")[0] for g in f[9:]]
            vals = []
            for g in gts:
                a = g.replace("|", "/").split("/")[:2]
                vals.append("." if len(a) < 2 or "." in a
                            else str(min(int(a[0]) + int(a[1]), 9)))
            rows.append((f"{f[0]}:{f[1]}:{f[3]}:{f[4]}", vals))

    with open(f"{prefix}.matrix.tsv", "w") as fh:
        fh.write("\t".join(["site"] + samples) + "\n")
        for site, vals in rows:
            fh.write("\t".join([site] + vals) + "\n")

    with open(f"{prefix}.samples.tsv", "w") as fh:
        fh.write("sample\tphenotype\n")
        for s in samples:
            fh.write(f"{s}\t{ph.get(s, 'NA')}\n")

    print(f"wrote {prefix}.matrix.tsv ({len(rows)} sites x {len(samples)} samples)")
    print(f"wrote {prefix}.samples.tsv")


if __name__ == "__main__":
    main()
