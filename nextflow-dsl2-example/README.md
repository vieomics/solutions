# A two-process Nextflow DSL2 pipeline

Companion for the blog post *Nextflow DSL2: modules, channels and processes*.
The pipeline counts reads in a FASTQ and passes the count to a second process
through a channel.

```bash
pixi install
pixi run all
```

Expected: `reads 300` printed by `view`, plus `results/trace.txt` with one row
per task. The two processes are deliberately trivial; the shape is the point:

- `COUNT_READS` declares a path input and a path output;
- `|` sends the output channel into `SUMMARY`;
- `view` is a debug operator, not a reporting step.

Replace the trivial scripts with containerised tools and the same wiring
becomes a real pipeline. Add `-resume` to see caching in action.
