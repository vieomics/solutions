# clinical-variant-examples

Small hand-written clinical-variant examples that run on the Python standard
library only — no VEP, no SnpEff, no ClinVar/gnomAD downloads. Every input is
under 20 rows, so the logic of filtering, inheritance, CNV calls, star alleles,
annotation consequences and database evidence can be checked by hand.

## Data

| File | Contents |
|---|---|
| `data/variants.vcf` | 10 variants with `AF`, `GENE` and `CONSEQUENCE` INFO fields |
| `data/trio.tsv` | 8 variants × father/mother/child genotypes: de novo, recessive, compound het, inherited, not-in-child, no-call |
| `data/cnv_segments.tsv` | 8 segments (proband, father, mother) with copy number: 4 proband DEL/DUP calls, inherited and de-novo overlaps |
| `data/pgx_star_alleles.tsv` | 10 star alleles across CYP2C19, CYP2D6 and DPYD with function and activity |
| `data/annotation.tsv` | 8 annotated variants with VEP-style consequence, impact and HGVS columns |
| `data/evidence.tsv` | 7 variants with ClinVar significance + stars, gnomAD AF and COSMIC count |

## Scripts and the blog posts they accompany

| Script | What it does | Blog post |
|---|---|---|
| `bin/filter_rare.py` | Frequency (`AF <= 0.01`) and consequence filters over a VCF, KEEP/DROP per variant | [Exome sequencing for rare disease: from raw reads to a shortlist of variants](https://omicslab.io/en/blogs/rare-disease-exome) |
| `bin/trio_inheritance.py` | De novo, recessive homozygous and compound-het (in trans) classification from trio genotypes | [Trio sequencing in Mendelian disease](https://omicslab.io/en/blogs/trio-analysis) |
| `bin/cnv_summary.py` | Copy-number call per segment (DEL/DUP), size, and overlap with proband segments | [CNV detection from short-read data: the basics](https://omicslab.io/en/blogs/cnv-detection-basics) |
| `bin/pgx_diplotype.py` | Star allele → diplotype → summed activity → metabolizer phenotype | [Pharmacogenomics basics: star alleles to phenotype](https://omicslab.io/en/blogs/pharmacogenomics-basics) |
| `bin/annotation_table.py` | VEP/SnpEff-style consequence table ranked by severity | [Variant annotation with VEP and SnpEff](https://omicslab.io/en/blogs/variant-annotation-vep-snpeff) |
| `bin/database_evidence.py` | ClinVar/gnomAD/COSMIC-style evidence columns plus a one-line verdict | [Clinical variant databases: how to read them together](https://omicslab.io/en/blogs/clinical-variant-databases) |

## Running

```bash
pixi install
pixi run all
```

Tasks: `filter`, `trio`, `cnv`, `pgx`, `annotate`, `evidence`, and `all` for
everything. Each task also runs directly with `python bin/<script>.py`.

## Notes

- Everything is deterministic: fixed tables, no randomness, no network.
- The phenotype thresholds in `pgx_diplotype.py` are a simplified CPIC-style
  teaching model (sum the two allele activities), not a clinical
  implementation; real reporting uses the gene-specific CPIC/DPWG tables.
- The evidence verdicts in `database_evidence.py` are illustrative rules, not
  an ACMG/AMP classifier.
