#!/usr/bin/env python3
"""Score MAGs with completeness, contamination and MIMAG thresholds.

Toy stand-in for CheckM/CheckM2: every bin carries how many of the expected
single-copy markers it found and how many appear more than once. Completeness
is markers found over markers expected; contamination is duplicates over
markers expected. The MIMAG convention then turns the two numbers into a
quality tier, and the duplicate-coverage pattern says whether the duplicates
look like a strain mixture (coherent) or foreign DNA (discordant).

Neither number is a measurement of the genome.

Usage:
    python bin/mag_qc.py --mags data/mags.tsv
"""
import argparse
import csv


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def quality(comp, contam, rrna, trnas):
    if comp >= 90 and contam <= 5 and rrna >= 1 and trnas >= 18:
        return "high"
    if comp >= 50 and contam < 10:
        return "medium"
    return "low"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mags", default="data/mags.tsv")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    rows = read_tsv(args.mags)
    scored = []
    for r in rows:
        expected = int(r["markers_expected"])
        comp = 100.0 * int(r["markers_found"]) / expected
        contam = 100.0 * int(r["markers_duplicated"]) / expected
        tier = quality(comp, contam, int(r["rrna_operons"]), int(r["trnas"]))
        notes = []
        if int(r["markers_duplicated"]) > 0:
            if r["dup_cov_pattern"] == "coherent":
                notes.append("duplicates with coherent coverage: check for strain mixture")
            else:
                notes.append("duplicates with discordant coverage: possible foreign DNA")
        if int(r["rrna_operons"]) == 0:
            notes.append("no rRNA operon")
        if int(r["trnas"]) < 18:
            notes.append("few tRNAs")
        if comp < 50:
            notes.append("below medium quality")
        scored.append((comp, r, contam, tier, "; ".join(notes)))
    scored.sort(key=lambda s: -s[0])

    lines = ["bin\tcompleteness_pct\tcontamination_pct\tquality\tnotes"]
    for comp, r, contam, tier, notes in scored:
        lines.append(f"{r['bin_id']}\t{comp:.1f}\t{contam:.2f}\t{tier}\t{notes}")
    out = "\n".join(lines) + "\n"
    if args.out:
        with open(args.out, "w") as f:
            f.write(out)
    print(out, end="")


if __name__ == "__main__":
    main()
