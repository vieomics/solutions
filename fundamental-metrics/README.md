# Fundamental metrics: ten tiny examples for the introductory series

A minimal, runnable companion for the *fundamental* blog series. Ten scripts,
each one metric, each with a few lines of embedded input — no downloads, no
numpy/pandas, Python standard library only. The inputs are small enough to
check by hand, which is the point: every number in the expected output can be
recomputed from the few lines the script prints.

## Why these examples

The posts in the series introduce one metric at a time (a quality score, a GC
percentage, an N50). Each example fixes the input so the metric is the only
thing that varies: three FASTQ records for the format, four 10 bp reads for GC,
the four-contig assembly from the N50 post. Nothing is sampled or random, so
re-running always prints the same table.

## Run

```bash
pixi install
pixi run all      # every example, in order
```

Or run a single example (the environment's Python or any Python >= 3.10):

```bash
pixi run fastq    # or: python3 bin/inspect_fastq.py
```

Every script also accepts an optional file argument with real data of the same
shape (`.fastq`, `.sam`, `.fa`, `.tsv`), e.g. `python3 bin/mapq_summary.py
alignments.sam`.

## Blog post → script

| Blog post | Script | Example input |
|---|---|---|
| 2026-11-20-fastq-format | `bin/inspect_fastq.py` | 3 embedded FASTQ records, 16 bp |
| 2026-11-21-phred-quality-scores | `bin/phred.py` | Q table + one 12-char quality string |
| 2026-11-22-three-prime-quality-drop | `bin/quality_profile.py` | 4 embedded reads, 8 bp, falling quality |
| 2026-11-23-adapter-readthrough | `bin/find_adapter.py` | 3 reads, TruSeq motif `AGATCGGAAGAGC` |
| 2026-11-24-gc-content-pcr-bias | `bin/gc_content.py` | 4 embedded reads, 10 bp each |
| 2026-11-25-insert-size | `bin/insert_size.py` | 12 SAM lines: 5 proper pairs + 1 non-proper |
| 2026-11-26-mapping-quality-mapq | `bin/mapq_summary.py` | 9 SAM lines, MAPQ 0–60 |
| 2026-11-27-n50-and-assembly-metrics | `bin/n50.py` | 4 contigs of 4, 3, 2 and 1 kb |
| 2026-11-28-variant-allele-frequency | `bin/vaf.py` | 4 VCF-like sites, DP 20–100 |
| 2026-11-29-read-groups | `bin/read_groups.py` | header with 3 `@RG` lines |

## What each example shows

| Script | Expected result |
|---|---|
| `inspect_fastq.py` | every record is header/sequence/`+`/quality, sequence and quality lengths equal |
| `phred.py` | Q20 = 1% error, Q30 = 0.1%; `#` in Phred+33 is Q2, not Q0 |
| `quality_profile.py` | mean Q 40 → 35 → 30 from position 1 to 8: the 3' decline |
| `find_adapter.py` | 2/3 reads carry the motif, at position 11 (read-through) and 1 (dimer) |
| `gc_content.py` | per-read GC 0–60% while overall GC is 42.5%: the mean hides the spread |
| `insert_size.py` | proper-pair TLEN: min 150, median 400, mean 370, one short-insert pair |
| `mapq_summary.py` | 2/9 alignments at MAPQ 0; 5/9 pass a MAPQ ≥ 20 filter |
| `n50.py` | the post's worked example: N50 3000 bp, L50 2, total 10000 bp |
| `vaf.py` | 0.200 (the post's 40/10 case), 0.500 het, 0.050 at DP 20 and DP 100 |
| `read_groups.py` | 3 read groups, 2 samples, 2 libraries, 3 platform units |

## Notes

- `pixi.lock` is committed; the environment only adds Python, so locking is
  fast and the same on any machine.
- Inputs are embedded strings in each script — no `data/` directory and no
  generated files. To reuse a script, pass your own file as the first argument.
- Real pipelines reach the same numbers with dedicated tools (FastQC, Picard
  `CollectInsertSizeMetrics`, QUAST, bcftools); these scripts exist so the
  arithmetic behind those tools is visible.
