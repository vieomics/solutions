# Curated results — 01 variant calling

Only the small, reusable tables are committed. Per-sample VCFs, fastVEP JSON,
ACMG PDFs, BAMs and logs are **not** committed (large/derived).

| File | Content |
|---|---|
| `tables/variant_summary.tsv` | per-sample PASS SNV/indel counts, panel hits, median DP |
| `tables/variant_filtering.csv` | cohort means before/after the indel + homopolymer fixes |

Regenerate the full outputs with:

```bash
bash ../bin/fetch_fastq_ena.sh SRP139885 8
bash ../run_nf_variants.sh samplesheet.csv results
python3 ../bin/summarize_variants.py results ../panel_sites.tsv results/variant_summary.tsv
```

Cohort summary: 139/139 samples; 54.1 PASS SNVs and 66.9 PASS indels per sample
(95.8 before #69/#70); median depth ~69×.
