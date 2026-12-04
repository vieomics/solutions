# Counting k-mers

Companion for the blog post *k-mers in sequence analysis: what they buy and
what they cost*. It writes a 1.5 kb sequence with a repeated 16 bp motif and
counts all 15-mers.

```bash
pixi install
pixi run all
head results/kmers.tsv
```

Expected: the repeated motif dominates the table, while random 15-mers appear
once or twice. That is the property k-mer methods rely on — shared sequence
produces shared k-mers — and the property that costs memory: the number of
distinct k-mers grows with the sequence, not with the genome size you hoped
for.

For real data use `kmc`, `sourmash` or `jellyfish`; the script here is for
reading the idea, not for production.
