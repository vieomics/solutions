#!/usr/bin/env python3
"""Frequency + consequence filtering of a small VCF, standard library only.

Keeps variants whose population frequency is at or below --max-af and whose
consequence is in the damaging set. Prints one table row per variant with a
KEEP/DROP decision, then a summary count.

Usage:
    python bin/filter_rare.py [--vcf data/variants.vcf] [--max-af 0.01]
"""
import argparse
import pathlib
import sys

DEFAULT_VCF = pathlib.Path(__file__).resolve().parent.parent / "data" / "variants.vcf"
DAMAGING = {
    "frameshift_variant",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "missense_variant",
}


def parse_info(info: str) -> dict:
    fields = {}
    for item in info.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            fields[key] = value
    return fields


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf", type=pathlib.Path, default=DEFAULT_VCF)
    ap.add_argument("--max-af", type=float, default=0.01)
    args = ap.parse_args()

    if not args.vcf.exists():
        print(f"file not found: {args.vcf}", file=sys.stderr)
        return 1

    header = f"{'CHROM':<6}{'POS':<9}{'REF':<5}{'ALT':<5}{'GENE':<9}{'AF':<10}{'CONSEQUENCE':<22}DECISION"
    print(header)
    print("-" * len(header))

    kept = 0
    total = 0
    with open(args.vcf, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _vid, ref, alt, _qual, _filt, info = line.rstrip("\n").split("\t")
            total += 1
            fields = parse_info(info)
            af = float(fields.get("AF", "nan"))
            gene = fields.get("GENE", ".")
            consequence = fields.get("CONSEQUENCE", ".")

            reasons = []
            if af > args.max_af:
                reasons.append(f"AF {af} > {args.max_af}")
            if consequence not in DAMAGING:
                reasons.append(f"{consequence} not damaging")
            decision = "KEEP" if not reasons else "DROP: " + "; ".join(reasons)
            if not reasons:
                kept += 1

            print(
                f"{chrom:<6}{pos:<9}{ref:<5}{alt:<5}{gene:<9}{af:<10.6g}"
                f"{consequence:<22}{decision}"
            )

    print(f"\nkept {kept} of {total} variants (AF <= {args.max_af}, damaging consequence)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
