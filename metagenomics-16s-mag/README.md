# 16S interpretation and MAG practice

Companion for the 16S and MAG posts. Everything runs on Python's standard
library with tiny precomputed tables — the point is the logic, not the
tooling. No QIIME, PICRUSt2, MetaBAT or CheckM is installed or needed.

| Task | Post | What it shows |
|---|---|---|
| `pixi run assign` | [SILVA and reference databases for 16S](/en/blogs/silva-database-16s) | exact/k-mer-style assignment against a SILVA-like reference table, identity and the rank it supports |
| `pixi run picrust` | [Predicting function from 16S](/en/blogs/functional-prediction-16s) | taxa mapped to PICRUSt-like pathway copy numbers, with the borrowed-reference assumption visible |
| `pixi run binning` | [Binning a metagenome assembly into MAGs](/en/blogs/metagenome-binning) | contigs clustered on standardized GC, tetranucleotide and coverage features |
| `pixi run qc` | [Judging a MAG](/en/blogs/mag-quality-check) | completeness, contamination and MIMAG quality tiers from marker counts |

```bash
pixi install
pixi run all
```

Inputs are tab-separated tables under `data/` (10–16 rows each); outputs are
written to `results/` and printed to stdout.

## Scripts

- `bin/assign_16s.py` — each ASV is compared with every reference, the best
  match wins, and the taxonomy is truncated to the rank its identity supports
  (species/genus/family/order/phylum). Below the last threshold: Unassigned.
- `bin/picrust_table.py` — pathway copies × genus reads, summed per pathway.
  Rows with `source` other than `direct` are borrowed from a nearest relative;
  genera with no rows are dropped, and the drop is reported.
- `bin/bin_contigs.py` — z-scored features, Euclidean distance, single-linkage
  merging under a cutoff (`--cutoff 2.2`). Watch contig X1: B-like composition,
  twice the coverage of bin_1.
- `bin/mag_qc.py` — completeness = found/expected, contamination =
  duplicates/expected, MIMAG tiers, plus a note on whether duplicate markers
  look like a strain mixture (coherent coverage) or foreign DNA (discordant).
