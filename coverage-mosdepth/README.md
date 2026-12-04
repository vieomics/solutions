# Coverage with mosdepth

Companion example for the blog post *Calculating coverage: mean, breadth and
what to report*. It writes a 1 kb reference and 300 reads of 100 bp, converts
them to a sorted BAM with samtools, and measures depth with mosdepth.

```bash
pixi install
pixi run all
cat results/coverage.mosdepth.summary.txt
```

Expected mean coverage is about **30x** (300 reads × 100 bp / 1 kb), with
breadth 1.0 because the reads tile the reference. The summary also reports the
distribution of per-base depth, which is the number worth quoting in a report
alongside the mean.

The example is synthetic so the arithmetic is checkable; on real data the same
command is what you run, but the expected value comes from the experiment, not
from this README.
