# Dataset provenance (verified against primary sources)

## Obesity cohort — PRJNA449974 / SRP139885

| Field | Value |
|---|---|
| BioProject title | **"Obesity SNP genotyping — To know the association of obesity-related SNPs with BMI"** |
| Submitter / center | **CGMH** (Chang Gung Memorial Hospital, Taiwan); "Chang, SC" |
| Samples | 139 (75 `OBH`, 64 `OBL`), human, blood |
| Platform | Ion Torrent PGM, **amplicon**, single-end |
| Size | ~2 Gb / 1254 MB |
| Primary publication | **Wang HY, Chang SC, Lin WY, Chen CH, Chiang SH, Huang KY, Chu BY, Lu JJ, Lee TY. "Machine learning-based method for obesity risk evaluation using single-nucleotide polymorphisms derived from next-generation sequencing." *J Comput Biol* 2018;25(12):1347–1360. doi:10.1089/cmb.2018.0002** (PMID 30204480) |
| Same cohort? | **Yes** — the paper uses **139 eligible individuals, 130 SNPs + sex + age**, exactly this dataset |

**Phenotype is NOT fabricated.** The labels come from this clinical study, which
has clinicopathological features (BMI/obesity status) for the same 139 people.
The VNU paper **cites Wang et al. 2018** (confirmed in its reference list), so the
phenotype and group definitions were available to its authors. The public SRA
metadata alone carries no phenotype (`Disease` = NaN, `Affection_Status`/`SUBJECT_ID`
empty), which is why the labels looked unverifiable from SRA — but the primary
paper supplies them.

**What remains a weakness:** the VNU repo/paper does not document *how* it mapped
`OBL`/`OBH` to non-obese/obese, and the exact BMI grouping is in the (paywalled)
primary paper. More importantly, the primary study validated with **5-fold
cross-validation**, whereas the VNU paper uses a single split with test-set
feature selection — a *regression* in validation rigor relative to the paper it
cites.

## Type 2 diabetes cohort — SRP061943 / PRJNA290484

| Field | Value |
|---|---|
| Resource | **Qatar Genome Project** (also SRP060765, SRP061463) |
| Platform | Illumina HiSeq, **whole-exome** |
| Runs in SRP061943 | **1,233** |
| Primary sources | Rodriguez-Flores et al. 2016, *Hum Genome Var* (data/resource); Yousri et al. 2018, *Nat Commun* (WES metabolic QTLs); O'Beirne et al. 2018, *PLoS ONE* (T2D risk loci; **864 subjects = 574 T2D / 290 controls**) |
| Original processing | hg19/GRCh37, GATK Best Practices |

**What the VNU paper actually used:** its own notebook prints
`Sample size: 780`, `control: 270`, `case: 510` — i.e. **780 of the 1,233 runs**,
after filtering to WXS with a non-null `PHENOTYPE`. So it is a **subset of the
Qatari cohort**, not the full resource, and not Vietnamese. The VNU pipeline
re-called variants on GRCh38 rather than reusing the hg19 calls.

## What this means for the correction

1. Neither cohort is Vietnamese. The paper is a reanalysis of **Taiwanese
   (obesity)** and **Qatari (T2D)** public data.
2. The **T2D phenotype is documented** (Qatari case/control), so that arm is
   verifiable.
3. The **obesity phenotype is not documented** in public metadata; the
   `OBL`/`OBH` split is taken on faith. This is a provenance weakness in the
   original paper that we must state, not silently inherit.
4. Any "prediction" claim inherits these limits regardless of pipeline quality:
   small n (139 / 780), candidate panels, and a non-Vietnamese, partly
   undocumented phenotype.
