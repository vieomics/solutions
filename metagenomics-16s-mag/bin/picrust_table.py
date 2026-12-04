#!/usr/bin/env python3
"""PICRUSt-style pathway prediction from a 16S taxon table.

Toy stand-in for PICRUSt2: instead of a reference tree and hidden-state
prediction, each genus carries a small table of pathway copy numbers.
The copy numbers are multiplied by genus abundance (reads) and summed
per pathway. The `source` column makes the central assumption visible:
`direct` rows come from the genus itself, anything else is borrowed from
the nearest relative that the toy reference set happens to contain.

Genera with no rows at all contribute nothing and are reported as dropped.

Usage:
    python bin/picrust_table.py --asvs data/asvs.tsv --pathways data/pathways.tsv
"""
import argparse
import csv
from collections import defaultdict


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--asvs", default="data/asvs.tsv")
    ap.add_argument("--pathways", default="data/pathways.tsv")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    asvs = read_tsv(args.asvs)
    rows = read_tsv(args.pathways)

    reads = defaultdict(int)
    for asv in asvs:
        reads[asv["genus"]] += int(asv["reads"])
    total_reads = sum(reads.values())

    pathways = defaultdict(int)
    borrowed = defaultdict(int)
    from_taxa = defaultdict(set)
    covered = 0
    dropped = []
    for genus, n in reads.items():
        genus_rows = [r for r in rows if r["genus"] == genus]
        if not genus_rows:
            dropped.append((genus, n))
            continue
        covered += n
        for r in genus_rows:
            contrib = int(r["copies"]) * n
            pathways[r["pathway"]] += contrib
            if r["source"] != "direct":
                borrowed[r["pathway"]] += contrib
                from_taxa[r["pathway"]].add(f"{genus}<-{r['source']}")
            else:
                from_taxa[r["pathway"]].add(genus)

    lines = []
    borrowed_reads = sum(n for g, n in reads.items()
                         if any(r["genus"] == g and r["source"] != "direct"
                                for r in rows))
    lines.append(f"reads in ASV table\t{total_reads}")
    lines.append(f"covered by reference\t{covered}\t{100.0 * covered / total_reads:.1f}%")
    lines.append(f"  via borrowed profile\t{borrowed_reads}\t"
                 f"{100.0 * borrowed_reads / covered:.1f}% of covered")
    lines.append(f"no reference, dropped\t{total_reads - covered}\t"
                 f"{100.0 * (total_reads - covered) / total_reads:.1f}%")
    lines.append("")
    lines.append("pathway\tpredicted_copies\tborrowed_pct\ttaxa")
    for pathway, copies in sorted(pathways.items(), key=lambda kv: -kv[1]):
        pct = 100.0 * borrowed[pathway] / copies
        taxa = ",".join(sorted(from_taxa[pathway]))
        lines.append(f"{pathway}\t{copies}\t{pct:.1f}\t{taxa}")
    for genus, n in dropped:
        lines.append(f"# dropped: {genus} carries {n} reads "
                     f"({100.0 * n / total_reads:.1f}%) and no reference row")
    out = "\n".join(lines) + "\n"
    if args.out:
        with open(args.out, "w") as f:
            f.write(out)
    print(out, end="")


if __name__ == "__main__":
    main()
