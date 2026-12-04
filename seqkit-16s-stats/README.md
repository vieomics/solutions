# 16S length and N50 with seqkit

Companion for the 16S posts. It writes 50 synthetic full-length amplicons of
1,200–1,600 bp and reports summary statistics, then a per-sequence length
table.

```bash
pixi install
pixi run all
cat results/stats.txt
head results/lengths.tsv
```

Expected: 50 sequences, total length around 70 kb, N50 close to the median
length (~1,400 bp). On real data the same commands show whether a run produced
full-length amplicons or fragmented ones — a drop in N50 is the first sign that
basecalling or read length, not the classifier, is the problem.

`seqkit stats` also works on FASTQ, which is what you run before trimming.
