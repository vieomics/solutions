# Calling a variant with bcftools

Companion for the variant-calling posts. It writes a 2 kb reference and 300
reads (100 bp, ~30x) where every read covering position 1000 carries the same
SNP, then calls variants with `bcftools mpileup | bcftools call`.

```bash
pixi install
pixi run all
cat results/calls.tsv
```

Expected: one line with `ref 1000 <REF> <ALT> ...` and a high QUAL. The example
is deliberately unambiguous: one variant, full coverage, no repeats, no
heterozygosity.

That is also its limit. Real calls need read-group tags, duplicate marking,
base-quality recalibration and a genotyping model; the point here is the
mechanics of the two commands and the shape of the output, not a benchmark.
