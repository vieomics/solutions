# Processed data

The processed tables and the published model are committed here so the analysis
can run offline. `bin/fetch_data.sh` re-downloads them from the authors' public
repository at commit `5cb176c` and verifies the checksums:

- `discovery_features.csv` — 515 discovery samples x 3,927 features plus
  `Patient ID`, `Cohort` (train/test), `Class` and `Label`.
- `validation_features.csv` — 119 external-validation samples x the same
  3,927 features plus `Patient`, `Class` and `Label`.
- `published_439_features.csv` — the 439 features used by the published
  XGBoost model.
- `published_model_439ft.sav` — the authors' pickled XGBoost model (kept for
  provenance; current XGBoost versions cannot reliably unpickle it).

Source: <https://github.com/tuongvi2259/Breast_Cancer_Project>

Checksums:

```text
25072d3c26b364832ee8a01d420911382c6be5b778ce7f761b347f63cda58158  discovery_features.csv
52d04b163668c2688afc9165662fc26e55560be13bf90d5bb5ed77fe98a4ef97  validation_features.csv
4be2116834326441ebc848fd48fcf202b05c448b9b11a38443d5bc5fbd6b01de  published_439_features.csv
85788f9a63a2f6b5162fc1794de24919ce284f13b405e89b2940941374e0b3e9  published_model_439ft.sav
```

The feature families are:

| Prefix | Feature set | Count |
|---|---|---:|
| `CNA_` | genome-wide 1-Mb copy-number bins | 2,691 |
| `T_CNA_` | targeted copy-number regions | 450 |
| `TMD_` | targeted methylation density regions | 446 |
| `ME` | 21-position cleavage motif PWM (4 x 21) | 84 |
| `MOTIF_END_` | 4-mer end motifs | 256 |

The paper describes 450 targeted regions. The released tables contain 450
`T_CNA_` columns but only 446 `TMD_` columns; the audit reports this
discrepancy rather than hiding it.
