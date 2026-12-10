# What we correct, with numbers

Reference: Ta Van Nhan et al., *VNU J. Sci. Comput. Sci. Commun. Eng.* 40(2), 2024.
All figures below were measured from the paper's own repo
(`github.com/nhanta/HDRP`) and the public metadata, not inferred.

## 1. Data facts (not wrong, just small)

| Quantity | Value |
|---|---|
| Samples | 139 (75 obese `OBH` / 64 non-obese `OBL`) |
| Platform | Ion Torrent PGM, single-end, PCR **amplicon** |
| Read length | median 158 bp |
| Bases/sample | median 13.3M (range 4.8–27.8M) |
| Reads/sample | ~30k–180k (median ~90k) |
| Depth at intended targets | ~100–250×/sample (cohort DP 7,000–35,000) |
| Depth off-target | ~0 (the 369 calls with DP<10 are artefacts) |

Raw data is adequate **at the panel targets**; the ceiling is set by n=139 and a
candidate panel, not by read quantity.

## 2. Variant calling: wrong configuration for the assay

| Paper | Correction here |
|---|---|
| Called over WGS calling intervals | Restrict to `panel.bed` (±100 bp) |
| `VariantRecalibrator`/VQSR on ~135 variants, 139 samples | GATK hard filters (QD/FS/MQ/SOR/RankSum) |
| No depth gate; final VCF `QUAL=., FILTER=PASS` | `--min_variant_depth 10`, `--min_variant_qual 30`; retain QUAL/DP |
| BQSR with genome-wide known sites | BQSR off (too few known sites in a panel) |
| Genotypes from 1–3 reads accepted | DP≥10 PASS-only |

GATK itself recommends hard-filtering over VQSR for small cohorts/panels, so the
paper's `PASS` is not informative.

## 3. Feature matrix defects

- 136 features = 133 rsID + 2 `chr_pos_ref_alt` + **`SEX`** (non-genetic).
- Of the 133 rsID features, **28 had DP<10** (effectively imputed from ~0×), and
  imputation quality (R²/INFO) was never reported.
- Correction: genetic features only; DP/QUAL-filtered; report or exclude imputed
  sites; keep `SEX` as a separate covariate, not a "variant."

## 4. ML evaluation (the fatal issue)

The paper's SFE fitness function scores feature subsets on `X_test`, then reports
performance on the same `X_test` (n=28). Reproduction on the shipped obesity data:

| Protocol | KNN test AUC | DT test AUC |
|---|---|---|
| Paper's committed "best" sets (chosen on test) | 0.86 | 0.71 |
| Test-peeking search (their SFE logic) | 0.86 | 0.84 |
| **Clean** (select by train-CV, single test eval) | **0.60** | **0.51** |
| **Label-shuffled** test-peeking (random labels) | **0.83** | **0.79** |

The shuffled-label control shows the reported performance is explainable by
peeking at a 28-sample test set, not by genotype–phenotype signal.

### 4b. Honest 5-fold CV vs the primary study (Wang 2018)

Re-running the paper's own 136-feature matrix under leakage-free 5-fold CV
(`03-ml-analysis/`), mean over 5 seeds × 5 folds:

| Model / setting | Accuracy | Sensitivity | Specificity | AUC |
|---|---|---|---|---|
| **Wang 2018 (primary, SVM, 5-fold)** | **70.8** | **80.1** | **63.0** | — |
| VNU, all features, SVM | 51.9 | 73.1 | 27.3 | 45.3 |
| VNU, all features, DT | 55.7 | 56.3 | 55.1 | 55.7 |
| VNU, paper's 8 (leaked) features, KNN | 58.6 | 64.3 | 52.1 | 60.7 |
| VNU, paper's 8 (leaked) features, SVM | 61.9 | 94.7 | 23.5 | 54.0 |
| Label-shuffle control, SVM | 56.5 | 80.5 | 28.3 | 46.0 |

Even granting VNU its test-leaked feature set, honest CV stays at ~62% accuracy /
54% AUC — **below Wang's 70.8/80.1/63.0**. The label-shuffle is indistinguishable
from the real-label result. Therefore the paper's claim that it "outperforms
previous research" is **false under an honest protocol**; the advantage is the
leakage.

Correction (section 2): nested CV, feature selection inside folds, no test reuse,
external/held-out evaluation, and report CIs honestly for the sample size.

## 5. Claims

- "Significant SNPs" are SFE selections, not association tests — no p-values, no
  multiple-testing correction. The loci (FTO, NEGR1, MC4R, LEPR, BDNF…) are known
  obesity candidates from the original panel, i.e. not discoveries.
- "Outperforms previous research" compares reimplemented methods on a different
  split/data, not the original protocols.

## 6. ACMG/AMP report and the Ion Torrent homopolymer trap

The corrected run adds fastVEP + ACMG/AMP annotation and a Vietnamese PDF/JSON/TSV
report. On the 4-sample subset:

| Quantity | All variants | SNVs only |
|---|---|---|
| Report rows | 680 | 182 |
| P/LP | **8** | **0** |
| VUS | 672 | 182 |

All 8 P/LP calls are **frameshift indels**, and the same **NISCH** homopolymer
loci (chr3:52472323, 52472343, 52472390) recur in three different samples — a
systematic Ion Torrent artefact, not three independent pathogenic events. 99% of
called indels are single-base homopolymer events (148/149 in SRR6996662), yet
they pass GATK DP/QUAL hard filters because they are well-supported by
misaligned reads.

Consequences:

1. **Do not sign out indel-based P/LP from Ion Torrent amplicon data without
   orthogonal confirmation.** A naive ACMG report here would be clinically wrong.
2. The paper's SNP-only focus is appropriate; run `bin/filter_report_snps.py` to
   generate SNP-only report tables. With SNPs only, the pathogenic findings
   disappear and the remaining signal is VUS.
3. A production workflow should add a homopolymer/amplicon blacklist or disable
   indel calling for this assay (e.g. FreeBayes/hard homopolymer filter), and
   confirm any P/LP orthogonally.

The SA stack used (`/scratch/data/fastvep_db/sa`) is also partial: ClinVar/OMIM
are genome-wide, but gnomAD/phyloP/SpliceAI cover only chr 7, 11, 13, 16, 17, X,
so frequency (PM2/BA1) and in-silico (PP3/BP4) criteria are incomplete off those
chromosomes.

## 7. Data provenance (checked against primary sources)

- **Obesity:** `PRJNA449974` = *"Obesity SNP genotyping — association of
  obesity-related SNPs with BMI"*, CGMH Taiwan, 139 Ion Torrent amplicon runs.
  The **primary study is Wang et al. 2018** (*J Comput Biol* 25:1347–1360,
  doi:10.1089/cmb.2018.0002), which used the **same 139 individuals, 130 SNPs +
  sex + age**, and reports obesity risk ML with **5-fold CV**. The VNU paper
  **cites it**. The SRA metadata carries no phenotype (`Disease`=NaN), but the
  clinical labels come from this study — **not fabricated**. The VNU paper does
  not document the `OBL`/`OBH`→obese mapping, and its single-split/test-peeking
  validation is *weaker* than the primary study's 5-fold CV.
- **Type 2 diabetes:** `SRP061943` = Qatar Genome Project (1,233 runs). Primary
  sources: Rodriguez-Flores 2016 *Hum Genome Var*; Yousri 2018 *Nat Commun*;
  O'Beirne 2018 *PLoS ONE* (864 = 574 cases/290 controls). The paper's own
  notebook shows it used **780 runs (510 cases/270 controls)** — a subset of the
  Qatari cohort, re-called on GRCh38 (original was hg19).
- Neither cohort is Vietnamese. See `docs/PROVENANCE.md` for details.

See also `docs/PROVENANCE.md`.
