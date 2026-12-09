# ONT Thalassemia panel — sample No09

A small, self-contained example of the result produced from an Oxford Nanopore
Technologies (ONT) Thalassemia panel run. The run was processed with the
**nf-variants** workflow. This folder keeps the curated result files and a
markdown summary; the formatted PDF report is intentionally not included.

## Data source

The example is from the ONT long-read study:

> Rujirachaivej P, Phermthong P, Rattanakoch P, Treeravatananon L, Saelee N,
> Chaweewattanaskul S, Boonlikit S, Koyvanich A, Panyasai S, Karnpean R,
> Jomoui W. **Simultaneous detection of thalassemia, hemoglobinopathies, and
> G6PD variants using long-read nanopore sequencing: genetic complexity and
> heterogeneity in Thailand.** *PeerJ.* 2026;14:e21605.
> <https://doi.org/10.7717/peerj.21605>

The study used multiplex long-amplicon PCR covering *HBA1*, *HBA2*, *HBB* and
*G6PD*, followed by ONT sequencing. The paper reports the raw FASTQ data under
NCBI BioProject **PRJNA1439314**. This folder contains only the processed
result files for the example sample; raw reads and the formatted PDF report
are not included.

## Sample and report

| Field | Value |
|---|---|
| Sample | No09 |
| Specimen | blood |
| Panel | Thalassemia |
| Reference | GRCh38 |
| Report generated | 2026-12-08 |
| Report language | Vietnamese (summary below in English) |

The report is for reference only (“Chỉ có giá trị tham khảo”) and is not a
clinical diagnosis.

## Result summary

Two `HBB` variants were reported:

| Gene | Variant | Zygosity | VAF | Depth | ClinVar | Internal / caller class |
|---|---|---|---:|---:|---|---|
| HBB | `c.19G>A` (`p.Glu7Lys`) | heterozygous | 42.4% | 595 | Pathogenic / Likely pathogenic (ID 15126) | ACMG field: VUS; caller: likely pathogenic |
| HBB | `c.*129T>A` (3′ UTR) | heterozygous | 50.5% | 600 | Uncertain significance (ID 801181) | ACMG field: VUS; caller: likely benign |

The report summary says **one likely-pathogenic and one likely-benign**
variant. The per-variant `acmg_class` column in the TSV is **VUS for both**,
while `summary_acmg_classification` and the PDF use the caller class. The
report text itself flags the `c.19G>A` case as a ClinVar P/LP variant whose
internal ACMG classification does not reach P/LP and recommends manual review.
This class-consistency issue is worth checking before using the summary counts.

The report recommends:

- correlate the result with phenotype, family history and related tests;
- genetic counselling for the patient and family;
- test relatives when indicated;
- independently confirm reported variants before clinical use;
- do not use a VUS alone for diagnosis or treatment;
- consider CNV-aware testing (MLPA, gap-PCR or CNV calling) if a large deletion
  is suspected.

The report notes that it does not detect CNV/large deletions or variants
outside the covered regions, and that classification can change as databases
are updated.

## QC summary

| Metric | Value |
|---|---:|
| Total reads | 16,500 |
| Mapped reads | 98.21% |
| Primary mapped | 98.08% |
| Mean target coverage | 807.8× |
| Median target coverage | 0× |
| Target bases ≥ 1× | 46.9% |
| Target bases ≥ 30× | 42.7% |
| Off-amplicon bases | 10.7% |

Per-region coverage from the mosdepth summary:

| Region | Mean coverage |
|---|---:|
| HBB | 485.6× |
| HBA2 | 27.5× |
| HBA1 | 5,866.8× |
| G6PD | 636.2× |

Coverage is highly uneven: the mean is high, but only about 47% of target
bases reach 1×, and HBA2 is an order of magnitude lower than HBA1. This is a
QC caveat for HBA2 variant and deletion interpretation.

## Variant-filtering example

The panel VCF contains three PASS variants, while the clinical report lists
two:

- Clair3 calls: 5 variants.
- Panel pass set (`QUAL ≥ 10`, `DP ≥ 10`): 3 variants.
- Reported: 2 `HBB` variants.

The third PASS variant is:

| Locus | Change | Genotype | VAF | Depth | ClinVar | Reported |
|---|---|---|---:|---:|---|---|
| `chr16:172870` (HBA2 upstream) | `G>C` | 1/1 | 0.95 | 20 | Benign | no |

It is not in the clinical report, consistent with a benign classification, but
the low HBA2 coverage is worth noting.

## Structural variants / CNV

- The CNV ACMG table is empty.
- The report states that there are no reportable structural or copy-number
  variants.
- Sniffles calls two inversions in the HBA1/HBA2 region, and the relaxed SV VCF
  contains additional DEL/INV/BND/INS calls. None were included in the clinical
  report.
- Given the HBA2 coverage imbalance, orthogonal CNV testing is the appropriate
  follow-up if a deletion is suspected.

## Files

```text
data/
├── qc/
│   ├── No09.panel.flagstat.txt
│   ├── No09.panel.mosdepth.summary.txt
│   ├── No09.panel.targeted_pcr_metrics.txt
│   ├── No09.panel.thresholds.bed.gz
│   └── No09.panel.regions.bed.gz
├── report/
│   ├── No09.panel_report.json
│   └── No09.panel_report.tsv
├── variants/
│   ├── No09.panel.pass.vcf.gz (+ .tbi)
│   ├── No09.clair3.vcf.gz
│   ├── No09.sniffles.vcf.gz (+ .tbi)
│   ├── No09.cnv_acmg.tsv
│   ├── No09.cnv_acmg.json
│   ├── No09.panel.fastvep.vcf
│   └── No09.panel.fastvep.json
└── sv/
    └── No09.sniffles.relaxed.vcf
```

The formatted PDF report, BAM, and workflow working directories are not
included. The markdown above is the curated summary of the report.
