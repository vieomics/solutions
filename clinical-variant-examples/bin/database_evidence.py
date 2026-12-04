#!/usr/bin/env python3
"""ClinVar / gnomAD / COSMIC-style evidence columns, standard library only.

Reads a small evidence table and adds one derived column per database:
  - population: "rare" when gnomAD AF <= --max-af, else "common"
  - clinical:   ClinVar significance with review stars (0 = no stars/no entry)
  - somatic:    COSMIC sample count, "not seen" when 0
Then prints a combined one-line verdict per variant.

Usage:
    python bin/database_evidence.py [--table data/evidence.tsv] [--max-af 0.01]
"""
import argparse
import pathlib
import sys

DEFAULT_TABLE = pathlib.Path(__file__).resolve().parent.parent / "data" / "evidence.tsv"
PATHOGENIC = {"Pathogenic", "Likely_pathogenic"}
BENIGN = {"Benign", "Likely_benign"}


def verdict(af: float, stars: int, significance: str, cosmic: int, max_af: float) -> str:
    rare = af <= max_af
    if significance in PATHOGENIC and stars >= 1 and rare:
        return "candidate: rare + ClinVar pathogenic"
    if significance in BENIGN or not rare:
        return "likely benign by frequency/ClinVar"
    if significance == "Conflicting":
        return "conflicting: manual review needed"
    if significance == "Uncertain_significance":
        return "VUS: no discriminating evidence"
    if cosmic > 0:
        return "absent from ClinVar, seen in COSMIC"
    return "no evidence yet: keep for phenotype matching"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table", type=pathlib.Path, default=DEFAULT_TABLE)
    ap.add_argument("--max-af", type=float, default=0.01)
    args = ap.parse_args()

    if not args.table.exists():
        print(f"file not found: {args.table}", file=sys.stderr)
        return 1

    with open(args.table, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle]

    out = (
        f"{'VARIANT':<20}{'GENE':<8}{'GNOMAD':<12}{'POPULATION':<11}"
        f"{'CLINVAR':<32}{'COSMIC':<16}VERDICT"
    )
    print(out)
    print("-" * len(out))
    for row in rows:
        af = float(row["gnomad_af"])
        stars = int(row["clinvar_stars"])
        cosmic = int(row["cosmic_count"])
        significance = row["clinvar_significance"]

        population = "rare" if af <= args.max_af else "common"
        clinvar_txt = significance.replace("_", " ")
        if stars:
            clinvar_txt += f" ({stars} star{'s' if stars > 1 else ''})"
        cosmic_txt = str(cosmic) if cosmic else "not seen"
        line_verdict = verdict(af, stars, significance, cosmic, args.max_af)

        print(
            f"{row['variant']:<20}{row['gene']:<8}{af:<12.7g}{population:<11}"
            f"{clinvar_txt:<32}{cosmic_txt:<16}{line_verdict}"
        )

    print(f"\n{len(rows)} variants; thresholds: AF <= {args.max_af} = rare")
    return 0


if __name__ == "__main__":
    sys.exit(main())
