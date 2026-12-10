#!/usr/bin/env python3
"""Filter nf-variants clinical report TSVs to SNVs only.

Ion Torrent amplicon data carries systematic homopolymer indels that survive
GATK hard filters and are wrongly classified P/LP (frameshift). The paper's
analysis is SNP-only, so produce SNP-only report tables.

Usage: filter_report_snps.py <results_dir> [out_suffix]
Writes <sample>.panel_report.snp_only.tsv next to each report and prints a
cohort ACMG summary.
"""
import sys, os, glob, csv, collections

res = sys.argv[1]
suffix = sys.argv[2] if len(sys.argv) > 2 else ".snp_only.tsv"

def is_snv(r):
    ref, alt = r.get('ref', ''), r.get('alt', '')
    return len(ref) == 1 and len(alt) == 1 and ref != '-' and alt != '-'

total = collections.Counter()
snv = collections.Counter()
for tsv in sorted(glob.glob(f"{res}/reports/*/*.panel_report.tsv")):
    with open(tsv) as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    if not rows:
        continue
    cols = list(rows[0].keys())
    keep = [r for r in rows if is_snv(r)]
    for r in rows:
        total[r.get('acmg_class', 'NA')] += 1
    for r in keep:
        snv[r.get('acmg_class', 'NA')] += 1
    out = tsv.replace('.panel_report.tsv', f'.panel_report{suffix}')
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t')
        w.writeheader()
        w.writerows(keep)
    print(f"{os.path.basename(tsv)}: {len(rows)} -> {len(keep)} SNVs")

print("\nACMG class counts (all variants):", dict(total))
print("ACMG class counts (SNVs only) :", dict(snv))
