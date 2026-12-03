# Duplicate marking with samtools

Companion for the blog post *Duplicate reads: what the rate means and when to
act*. The generator writes a SAM with 100 read pairs plus 100 exact copies, so
the duplicate rate is known in advance: 50%.

```bash
pixi install
pixi run all
cat results/flagstat.txt
```

Expected: 400 alignments total, about half flagged as duplicates after
`fixmate -m` + `markdup`. The exact wording depends on the samtools version;
look for the `duplicates` line.

Two things the example makes visible:

- marking needs name-sorted input with mate tags (`fixmate -m`) before
  coordinate sorting, otherwise the tool cannot pair reads;
- duplicates are flagged, not removed — `samtools view -F 1024` is the step
  that drops them, and it is a separate decision.
