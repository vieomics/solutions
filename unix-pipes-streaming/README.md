# Streaming FASTQ through Unix pipes

Companion example for the blog post *Unix pipes in bioinformatics: streaming
data to reduce memory and storage*. It generates a small FASTQ and computes
read count and mean length by streaming it through gzip and awk — no
intermediate file, no Python object holding the reads.

```bash
pixi install
pixi run all
cat results/summary.txt
```

Expected output is a single line such as `reads=500 mean_length=95.3`. The
number is not the point; the pattern is: decompress, filter, aggregate, and
write only the summary.

The same shape scales to gigabytes because memory use stays constant. Swap
`awk` for `seqkit stats` or a Python generator when the logic stops being a
one-liner.
