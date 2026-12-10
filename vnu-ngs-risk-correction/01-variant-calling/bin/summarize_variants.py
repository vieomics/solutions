#!/usr/bin/env python3
"""Summarise PASS variants per sample from an nf-variants results dir.

Prefers <sample>.panel.pass.vcf.gz over the pre-filter .filtered VCF, reports
SNV/indel split, panel-site overlap, homopolymer-like indels and DP.

Usage: summarize_variants.py <results_dir> <panel_sites.tsv> [out.tsv]
"""
import sys, os, glob, subprocess, statistics

res = sys.argv[1]
panel_tsv = sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(res, "variant_summary.tsv")

panel = set()
for l in open(panel_tsv):
    if l.startswith('#'): continue
    c, p, *_ = l.rstrip('\n').split('\t')[:3]
    panel.add((c, int(p)))

def pick_vcf(sample_dir):
    cands = glob.glob(f"{sample_dir}/*.vcf.gz")
    for suf in (".panel.pass.vcf.gz", ".pass.vcf.gz", ".panel.filtered.vcf.gz", ".vcf.gz"):
        for c in cands:
            if c.endswith(suf): return c
    return cands[0] if cands else None

rows = []
sample_dirs = sorted(d for d in glob.glob(f"{res}/variants/*") if os.path.isdir(d))
for sd in sample_dirs:
    v = pick_vcf(sd)
    if not v: continue
    sample = os.path.basename(sd)
    txt = subprocess.run(['bcftools', 'view', '-H', v], capture_output=True, text=True).stdout
    snv = indel = snv_in = indel_hom = 0
    dps = []
    for line in txt.rstrip().splitlines():
        f = line.split('\t')
        ref, alt = f[3], f[4]
        snv_flag = len(ref) == 1 and len(alt) == 1
        if snv_flag:
            snv += 1
            if (f[0], int(f[1])) in panel: snv_in += 1
        else:
            indel += 1
            d = ref[len(alt):] if len(ref) > len(alt) else alt[len(ref):]
            if d and len(set(d)) == 1: indel_hom += 1
        # DP is FORMAT/DP for the sample (single-sample VCF)
        fmt = f[8].split(':'); vals = f[9].split(':')
        if 'DP' in fmt:
            try: dps.append(int(vals[fmt.index('DP')]))
            except ValueError: pass
    rows.append(dict(sample=sample, pass_snv=snv, pass_indel=indel,
                     snv_at_panel=snv_in, snv_off_panel=snv - snv_in,
                     indel_homopolymer=indel_hom,
                     median_dp=(int(statistics.median(dps)) if dps else 0)))

cols = ['sample','pass_snv','pass_indel','snv_at_panel','snv_off_panel','indel_homopolymer','median_dp']
with open(out, 'w') as fh:
    fh.write('\t'.join(cols) + '\n')
    for r in rows:
        fh.write('\t'.join(str(r[c]) for c in cols) + '\n')
print(f"wrote {out} ({len(rows)} samples)")
print('\t'.join(cols))
for r in rows[:10]:
    print('\t'.join(str(r[c]) for c in cols))
