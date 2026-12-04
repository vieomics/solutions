# Validate a samplesheet

Companion for the blog post *Designing a samplesheet that survives real data*.
The generator writes four rows: one correct, plus a duplicate sample name, a
read pair with a missing mate, and an empty sample name. The validator reports
each problem and exits non-zero, so it can gate a pipeline.

```bash
pixi install
pixi run all
cat results/report.txt
```

Expected: the report lists the duplicate sample, the pair with a missing mate,
the empty sample name, and the files that do not exist under `--root`, with a
non-zero exit from `validate.py`.
Edit `bin/make_example.py` to fix them and rerun to see `samplesheet ok`.

Note that `pixi run all` still completes because the task pipes through `tee`;
in a pipeline you would let the non-zero status stop the run.
