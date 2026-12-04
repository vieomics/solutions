#!/usr/bin/env python3
"""Compare what an amplicon and a shotgun assay detect in the same sample.

The table holds read counts for the same set of targets measured by both
assays. The script turns counts into within-assay percentages and reports
which targets each assay could see at all.
"""
import argparse
import csv

DEFAULT = "data/assay_detection.tsv"


def print_table(headers: list[str], rows: list[list[str]]) -> None:
    cols = list(zip(*([headers] + rows)))
    widths = [max(len(c) for c in col) for col in cols]

    def fmt(row: list[str]) -> str:
        return "  ".join(str(v).ljust(w) for v, w in zip(row, widths)).rstrip()

    print(fmt(headers))
    print("  ".join("-" * w for w in widths))
    for row in rows:
        print(fmt(row))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("table", nargs="?", default=DEFAULT)
    args = ap.parse_args()

    with open(args.table, encoding="ascii", newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))

    amplicon_total = sum(int(r["amplicon_reads"]) for r in records)
    shotgun_total = sum(int(r["shotgun_reads"]) for r in records)

    rows = []
    only_shotgun = []
    for r in records:
        amplicon = int(r["amplicon_reads"])
        shotgun = int(r["shotgun_reads"])
        rows.append(
            [
                r["target"],
                r["kind"],
                f"{100 * amplicon / amplicon_total:.1f}" if amplicon else "-",
                f"{100 * shotgun / shotgun_total:.1f}",
            ]
        )
        if amplicon == 0 and shotgun > 0:
            only_shotgun.append(r["target"])

    print_table(["target", "kind", "amplicon_%", "shotgun_%"], rows)
    print()

    amplicon_seen = sum(1 for r in records if int(r["amplicon_reads"]) > 0)
    shotgun_seen = sum(1 for r in records if int(r["shotgun_reads"]) > 0)
    print_table(
        ["assay", "targets_detected", "total_reads"],
        [
            ["amplicon", f"{amplicon_seen}/{len(records)}", str(amplicon_total)],
            ["shotgun", f"{shotgun_seen}/{len(records)}", str(shotgun_total)],
        ],
    )
    print()
    print(f"detected only by shotgun: {', '.join(only_shotgun)}")


if __name__ == "__main__":
    main()
