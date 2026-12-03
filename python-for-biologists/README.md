# Python for biologists: streaming a FASTQ

Companion for the blog post *Python for biologists: the parts that matter*.
It generates a small FASTQ and computes per-read GC with a generator, without
loading the file into memory.

```bash
pixi install
pixi run all
head results/gc.tsv
```

Expected: a header plus 200 rows; the even-numbered reads sit around GC 0.30,
the odd ones around 0.60. The point is the pattern — a generator, `str.count`,
and a formatted print — not the numbers.

Swap the generator for `pysam.FastxFile` or `Bio.SeqIO` when you need real
FASTQ parsing; the structure stays the same.
