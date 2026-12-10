# VNU NGS risk paper — reproduction and correction

Reproduction, audit and corrected reanalysis of:

> Ta Van Nhan, Dang Trung Du, Nguyen Thi Hong Minh.
> **An Integrated Method for Disease Risk Prediction Using Next-Generation Sequencing Data.**
> *VNU Journal of Science: Computer Science and Communication Engineering* 40(2), 2024, 62–80.
> doi:[10.25073/2588-1086/vnucsce.2687](https://doi.org/10.25073/2588-1086/vnucsce.2687)

The paper reanalyses public data (obesity: SRA `SRP139885`; type 2 diabetes:
`SRP061943`) with GATK → BEAGLE → ML. This folder redoes the work honestly and
documents what does and does not reproduce.

## Pipeline layout

```
vnu-ngs-risk-correction/
├── 01-variant-calling/      # FASTQ -> nf-variants -> PASS VCFs, fastVEP, ACMG reports
├── 02-cohort-matrix/        # merge PASS VCFs -> cohort VCF -> 0/1/2 matrix (no imputation)
├── 03-ml-analysis/          # leakage audit, honest nested CV, Wang-2018 reproduction
├── docs/
│   ├── corrections.md       # detailed findings with numbers
│   └── PROVENANCE.md        # dataset provenance (SRA, primary papers)
├── metadata/                # SRA metadata + OBL/OBH phenotype table
├── data/                    # FASTQ / ENA lists (git-ignored)
├── logs/                    # run logs (git-ignored)
└── work/                    # Nextflow work (git-ignored)
```

`nf-variants` itself is **proprietary** (`/scratch/data/nf-variants`) and is
referenced read-only; nothing from it is copied or committed.

## Key findings

1. **Variant layer was misconfigured.** The paper called a 139-sample Ion
   Torrent amplicon panel with WGS intervals + VQSR, stripped QUAL/DP, and
   imputed genotypes. The corrected run uses the amplicon BED, hard filters,
   `--min_variant_depth 10`, and no imputation.
2. **~28% of the paper's final genotype matrix was imputed.** Its raw calls were
   65% missing; the final matrix is 0% missing. At **34/135 sites there are
   zero reads** in the public BAMs, yet the paper's matrix says **139/139
   homozygous alternate** — imputation fabricated those genotypes.
3. **The ML evaluation leaks the test set.** SFE scores feature subsets on
   `X_test`, then reports on the same 28 samples. Clean CV collapses to chance;
   a label-shuffle reproduces their AUC (~0.83). Their selected SNPs have
   **0/9 overlap** with the primary study (Wang 2018).
4. **The corrected nf-variants cohort is sound where covered.** 139/139 samples
   processed; **101/135** paper sites overlap; **96.3%** genotype concordance on
   the shared sites. All **9** of Wang 2018's published SNPs are covered and
   variable, and their genotype distributions **match Wang's Table 3 exactly**
   after risk-allele orientation.
5. **We do not beat Wang under honest CV** on the nf-variants matrix (best
   ~58% accuracy / AUC 0.60; shuffle ~54%). Reproducing Wang's **final 9-SNP +
   sex + age** model gives ~64–67%, versus Wang's reported 70.8% — inside its
   wide 95% CI, but not exact.

Details and exact numbers: [`docs/corrections.md`](docs/corrections.md).

## Quick start

```bash
# 1) FASTQ (ENA, md5-checked) + variant calling via the proprietary pipeline
bash 01-variant-calling/bin/fetch_fastq_ena.sh SRP139885 8
bash 01-variant-calling/run_nf_variants.sh \
     01-variant-calling/samplesheet.csv \
     01-variant-calling/results

# 2) cohort VCF + 0/1/2 matrix
bash 02-cohort-matrix/bin/make_cohort_vcf.sh
python3 02-cohort-matrix/bin/vcf_to_matrix.py \
  02-cohort-matrix/results/cohort.snps.vcf.gz \
  metadata/phenotypes.csv \
  02-cohort-matrix/results/cohort.snps

# 3) ML
python3 03-ml-analysis/bin/audit_5fold.py
python3 03-ml-analysis/bin/ml_nested_cv.py \
  02-cohort-matrix/results/cohort.snps.matrix.tsv \
  02-cohort-matrix/results/cohort.snps.samples.tsv \
  03-ml-analysis/results/ml_nested_cv.txt
python3 03-ml-analysis/bin/reproduce_wang.py \
  03-ml-analysis/data/wang9/wang9.call.vcf.gz \
  03-ml-analysis/data/wang9/wang9.bed \
  metadata/SraRunTable.txt metadata/phenotypes.csv \
  03-ml-analysis/results/wang_reproduction.txt
```

## Data provenance and limits
- Obesity cohort (`SRP139885`) is **Taiwanese** (CGMH); T2D (`SRP061943`) is
  **Qatari**. Neither is Vietnamese.
- Phenotype labels are derived from the submitter's `OBL`/`OBH` library names
  (no BMI field in SRA). Wang 2018 reports **74 obese / 65 non-obese**, while
  the labels give **75/64** (one male sample differs).
- Primary study for the obesity data: **Wang et al. 2018**, *J Comput Biol*
  25:1347–1360, doi:10.1089/cmb.2018.0002. No code repository; only SRA data.
- Research use only; not a clinical validation.

## Licensing
`nf-variants` is proprietary (Vieomics). This folder contains analysis code,
not the pipeline itself.
