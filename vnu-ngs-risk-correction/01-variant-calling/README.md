# 01 — variant calling

Turns the 139 public FASTQ runs into per-sample PASS VCFs, fastVEP annotation
and ACMG/AMP reports using the proprietary `nf-variants` pipeline (referenced
read-only, never committed).

## Inputs
| File | What |
|---|---|
| `samplesheet.csv` | 139 Ion Torrent single-end runs (`platform=ION_TORRENT`) |
| `panel.bed` / `panel_sites.tsv` | reconstructed panel: the 135 sites the paper genotyped (±100 bp) |
| `bin/fetch_fastq_ena.sh` | ENA HTTPS download + md5 |
| `run_nf_variants.sh` | runs `/scratch/data/nf-variants` |

## Commands
```bash
bash bin/fetch_fastq_ena.sh SRP139885 8
bash run_nf_variants.sh samplesheet.csv results
```

Key options: `--panel_assay amplicon --padding 100`, GATK caller,
`--skip_markduplicates true`, BQSR off, `--min_variant_depth 10`,
`--homopolymer_filter true --homopolymer_action drop_lowqual`, fastVEP + ACMG.

## Pipeline hardening (nf-variants PRs)
- **#69:** `vc.isINDEL()` → `vc.isIndel()`; indel hard filters (QD/FS/SOR/
  ReadPosRankSum) previously never fired.
- **#70:** homopolymer filter; flags `INFO/HP` + `INFO/HOMOPOLYMER`; drops only
  homopolymer ∩ low-QD/SOR (`FILTER=HOMOPOLYMER_LOWQUAL`); keeps an audit VCF.

## Results (139/139 samples)
| Metric | Value |
|---|---|
| PASS SNVs / sample | 54.1 |
| PASS indels / sample | 66.9 (was 95.8 before #69/#70) |
| SNVs at panel sites | 40.3 |
| Median depth | ~69× |
| Homopolymer-tagged indels | 3,633 (1,310 low-quality filtered) |

ACMG still surfaces **76 P/LP, all frameshift indels at 6 recurrent loci**
(NPC1, NISCH, ATXN2L) — cohort artefacts that need a blacklist or orthogonal
confirmation; SNP-only reporting avoids them.

## Outputs
- `results/variants/<sample>/*.panel.pass.vcf.gz` — PASS calls
- `results/variants/<sample>/*.panel.hp.vcf` — homopolymer-annotated audit VCF
- `results/annotation/<sample>/*.fastvep.json`
- `results/reports/<sample>/clinical_report.pdf`, `panel_report.tsv`
- `results/variant_summary_hp.tsv`

## Notes
- Vendor BED is not public; the panel is reconstructed from the paper's 135
  sites, so it omits 4 of Wang 2018's 9 SNPs (they are still covered in the
  BAMs and can be called separately — see `03-ml-analysis/`).
- BQSR is off (targeted panels have too few known sites).
