# FDR and power simulations

Companion examples for *Multiple testing in genomics: FDR and its assumptions*
and *Power and replicates: how many samples are enough*.

```bash
pixi install
pixi run all
cat results/fdr.txt results/power.txt
```

`fdr.py` runs 1000 tests (100 with a real effect) and compares raw p < 0.05
with Benjamini–Hochberg at q = 0.05. Expect the raw set to contain a large
false fraction and BH to control it, at the cost of fewer true positives.

`power.py` simulates a two-group comparison at Cohen's d = 0.5 and reports the
fraction of significant results per sample size. The p-value uses a normal
approximation, which is optimistic at n = 3; the README says so on purpose —
use a t distribution for a real calculation.

Both scripts are deterministic (seeded) and need no data.
