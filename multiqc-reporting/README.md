# Reading a MultiQC report

Companion for the blog post *Reading a MultiQC report*. The example generates a
small FASTQ, runs fastp, and aggregates the fastp JSON with MultiQC, so the
report contains one sample and the modules fastp provides.

```bash
pixi install
pixi run all
```

Expected: `results/multiqc/multiqc_report.html` with a general-statistics table
(300 reads, mean length after trimming), a quality-profile section and an
adapter section. The point of the exercise is to read the report as a set of
checks, not as a score: which module would have caught a problem in this run?

Add more tool outputs to `results/` and rerun `multiqc results` to see how the
report grows; that is exactly how it is used in a pipeline.
