#!/usr/bin/env python3
"""Compare the cohort genotype matrix with the original paper's matrix.

Inputs:
  --cohort-matrix  <prefix>.matrix.tsv from build_matrix.py
  --paper-vcf      data/paper/biallelic_for_training.vcf
  --vnu-annotation data/paper/annotation.csv (VNU's 8 selected SNPs)
  --out            output summary path

Reports site overlap, per-genotype concordance, allele-frequency correlation,
and selected-SNP overlap (Wang 2018 vs VNU 2024).
"""
import argparse
import csv
import statistics


def decode(gt):
    a = gt.replace("|", "/").split("/")[:2]
    if len(a) < 2 or "." in a:
        return None
    return min(int(a[0]) + int(a[1]), 9)


def read_cohort(path):
    rows = {}
    with open(path) as fh:
        samples = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = dict(zip(samples, f[1:]))
    return samples, rows


def read_paper_vcf(path):
    samples = []
    rows = {}
    for line in open(path):
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
            continue
        f = line.rstrip("\n").split("\t")
        key = f"{f[0]}:{f[1]}:{f[3]}:{f[4]}"
        rows[key] = {s: decode(g) for s, g in zip(samples, f[9:])}
    return samples, rows


def pearson(xs, ys):
    n = len(xs)
    if n < 2:
        return float("nan")
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = (sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys)) ** 0.5
    return num / den if den else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort-matrix", required=True)
    ap.add_argument("--paper-vcf", required=True)
    ap.add_argument("--vnu-annotation", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    csamples, cohort = read_cohort(args.cohort_matrix)
    psamples, paper = read_paper_vcf(args.paper_vcf)
    common_samples = [s for s in psamples if s in csamples]
    common_sites = sorted(set(cohort) & set(paper))

    match = total = 0
    af_x, af_y = [], []
    per_site = []
    for site in common_sites:
        conc = tot = 0
        alt_c = alt_p = n = 0
        for s in common_samples:
            a = cohort[site].get(s, ".")
            b = paper[site].get(s)
            if a == "." or b is None:
                continue
            a = int(a)
            tot += 1
            if a == b:
                conc += 1
            alt_c += a
            alt_p += b
            n += 1
        if tot:
            match += conc
            total += tot
            af_x.append(alt_c / (2 * n))
            af_y.append(alt_p / (2 * n))
            per_site.append((conc / tot, tot, site, conc))

    wang = {"rs10501087", "rs17700144", "rs2287019", "rs534870", "rs660339",
            "rs7081678", "rs718314", "rs9816226", "rs984222"}
    vnu = set()
    with open(args.vnu_annotation) as fh:
        for r in csv.DictReader(fh):
            if r.get("ID"):
                vnu.add(r["ID"])

    with open(args.out, "w") as fh:
        fh.write("component\tvalue\n")
        fh.write(f"cohort_sites\t{len(cohort)}\n")
        fh.write(f"paper_sites\t{len(paper)}\n")
        fh.write(f"overlapping_sites\t{len(common_sites)}\n")
        fh.write(f"common_samples\t{len(common_samples)}\n")
        fh.write(f"genotypes_compared\t{total}\n")
        fh.write(f"genotype_concordance\t{100*match/max(total,1):.1f}%\n")
        fh.write(f"allele_freq_pearson_r\t{pearson(af_x, af_y):.3f}\n")
        fh.write(f"wang_selected\tn={len(wang)}\n")
        fh.write(f"vnu_selected\tn={len(vnu)}\n")
        fh.write(f"selected_overlap\tn={len(wang & vnu)}\n")
        fh.write("\n# per-site concordance (lowest first)\n")
        for frac, tot, site, conc in sorted(per_site)[:20]:
            fh.write(f"{site}\t{100*frac:.1f}%\t{conc}/{tot}\n")

    print(open(args.out).read())


if __name__ == "__main__":
    main()
