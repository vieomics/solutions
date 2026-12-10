# Curated results — 02 cohort matrix

These are the **ML-ready inputs**, committed so downstream analysis can run
without the FASTQ or the proprietary `nf-variants` pipeline.

| File | Content |
|---|---|
| `cohort.snps.matrix.tsv` | 0/1/2 matrix, 190 SNP sites × 139 samples |
| `cohort.snps.samples.tsv` | sample → `obese` / `non_obese` |
| `cohort.snps.vcf.gz` (+ `.tbi`) | SNP-only cohort VCF |
| `cohort.snps.stats.txt` | `bcftools stats` |
| `cohort.snps.sites.bed` | the 190 sites |

Not committed: `cohort.raw.vcf.gz` (intermediate) and `vcf.list` (absolute
paths). `cohort.vcf.gz` (all variants) is also not committed.

## How it was made
```bash
bash ../bin/make_cohort_vcf.sh          # merge PASS VCFs, --missing-to-ref, norm
python3 ../bin/vcf_to_matrix.py cohort.snps.vcf.gz ../../metadata/phenotypes.csv cohort.snps
```

**No imputation.** `--missing-to-ref` treats an absent call as `0/0`; the panel
sites are deeply covered, but this is not a guarantee for every cell. See
`../../docs/corrections.md`.
