# single-cell-examples

Small synthetic single-cell examples that run on the Python standard library
only — no Scanpy, no Seurat. Each script reads a 20-cell × 8-gene count
matrix in `data/` and prints its result, so every number can be checked by
hand. The scripts show the logic of each step, not a full 10x pipeline.

## Data

| File | Contents |
|---|---|
| `data/counts.csv` | 20 cells × 8 genes: 7 T cells, 4 B cells, 5 monocytes, 1 epithelial cell, 1 T+B doublet, 2 low-quality barcodes |
| `data/metadata.csv` | Cell type (truth) and donor per cell |
| `data/markers.csv` | Canonical marker genes per cell type |
| `data/spatial.csv` | 36 spots (6 × 6 grid) with x/y coordinates, LYZ and EPCAM values and total counts |

## Scripts and the blog posts they accompany

| Script | What it does | Blog post |
|---|---|---|
| `bin/counts_qc.py` | Library size, genes detected, mitochondrial fraction, threshold filtering | [Single-cell RNA-seq: what the counts measure](https://omicslab.io/en/blogs/single-cell-rnaseq-basics) |
| `bin/normalize_cluster.py` | CP10K + log1p normalisation, k-means on the log profiles | [Normalisation and clustering choices in single-cell RNA-seq](https://omicslab.io/en/blogs/scrna-normalization-clustering) |
| `bin/annotate_cells.py` | Marker score per cluster, best-match annotation | [Annotating cell types: markers, references and uncertainty](https://omicslab.io/en/blogs/cell-type-annotation) |
| `bin/spatial_map.py` | ASCII spatial map from a spot coordinates table | [Spatial transcriptomics: what the extra dimension buys](https://omicslab.io/en/blogs/spatial-transcriptomics-basics) |
| `bin/doublets_dropout.py` | Doublet flagging, dropout under downsampling, donor pseudobulk | [The limits of single-cell RNA-seq](https://omicslab.io/en/blogs/scrna-limitations) |
| `bin/counts_qc.py` → `normalize_cluster.py` → `annotate_cells.py` | The three steps chained (`pixi run workflow`) | [A 10x single-cell workflow, end to end](https://omicslab.io/en/blogs/scrna-workflow-10x) |

## Running

```bash
pixi install
pixi run qc
```

Tasks: `qc`, `normalize`, `annotate`, `spatial`, `artefacts`, plus `workflow`
(the first three chained) and `all` (everything).

## Notes

- Everything is deterministic: fixed input tables, fixed seeding.
- Thresholds are constants at the top of each script and are meant to be
  changed; rerun and see which cells move.
- The clustering is Lloyd k-means on log-normalised profiles with
  farthest-point seeding. Real analyses cluster a neighbourhood graph built
  on principal components; the ingredients here are the same, just small
  enough to inspect.
