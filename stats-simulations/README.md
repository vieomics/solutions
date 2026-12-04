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

## Compositional data

`compositional.py` simulates 3 groups x 5 samples of counts over 4 taxa.
Group B doubles taxon 1 in absolute terms; group C doubles every taxon
(more biomass, no biology). Raw proportions move for taxa that did not
change in absolute terms, while CLR log-ratios recover the true ln 2 for
the changed pair and stay near 0 for unchanged pairs. Group C is invisible
to any proportion-based method — relative data cannot see it.

## Confounding

`confounding.py` draws a covariate z that drives both group assignment and
the outcome, at a true treatment effect of 1.0. The naive group difference
absorbs the confounder (≈ 2.3); a regression of y on [treatment, z]
recovers the effect (≈ 0.9). Adjustment works only because z was recorded.

## Batch correction

`batch_correction.py` gives batch B a +1.0 shift and compares three designs
at a true effect of 1.0: balanced batches (naive and batch-centered agree
with the truth), imbalanced batches (naive biased up, centering partially
corrects), and a fully confounded design (naive doubles the effect, and
centering removes it entirely). The closer a design gets to confounded,
the more centering eats into the group effect.

## Batch effects in RNA-seq

`batch_effects_rna.py` builds a 6-gene x 8-sample table with a +1.5 batch
shift on every gene and a treatment effect on 3 genes, balanced across
batches. PC1 (power iteration on the sample covariance) tracks the batch
before correction (batch gap ≫ group gap); after per-batch centering the
batch gap is 0 and the group gap survives.

## Batch effects across omics layers

`batch_effects_multiomics.py` gives two layers (10 expression features,
15 metabolites) the same +1.0 batch shift plus layer-specific group
effects. The batch gap appears in both layers and disappears after
per-layer centering, while the group gaps survive. A factor shared across
layers may be technical — check the metadata before interpreting it.

## Study design

`study_design.py` simulates a two-group comparison at a true effect of 0.8
with a +1.0 batch shift, at three designs per sample size. Balanced batches
give an honest estimate; concentrating treated samples in the shifted batch
raises the observed difference and the naive power, but what grows tracks
the batch, not the biology. The p-value uses a normal approximation,
optimistic at n = 3.

All scripts are deterministic (seeded) and need no data. The new simulation
scripts use the Python standard library only; `fdr.py` and `power.py` also use
numpy.
