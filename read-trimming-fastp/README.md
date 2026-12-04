# Adapter and quality trimming with fastp

Companion example for the blog post *Adapter and quality trimming: what to
remove and what not to*. It generates 300 single-end reads with the Illumina
TruSeq adapter and a low-quality 3' tail, then trims them with fastp.

```bash
pixi install
pixi run all
```

Expected: all 300 reads survive, and the mean read length drops from **93 bp
to 60 bp** because the 33 bp adapter is removed. `results/fastp.html` shows the
same before/after.
The JSON report contains the exact numbers if you want to script the check.

The point of the example is that trimming is measurable: compare read length
and adapter content before and after, do not assume the tool did the right
thing.
