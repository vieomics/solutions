#!/usr/bin/env bash
# Fetch the processed feature tables released with Van et al. (2025).
# Pinned to commit 5cb176c of the authors' repository so the checksums are stable.
set -euo pipefail

cd "$(dirname "$0")/../data"

BASE="https://raw.githubusercontent.com/tuongvi2259/Breast_Cancer_Project/5cb176c"

fetch() {
  local url="$1" out="$2" sha="$3"
  if [[ -f "$out" ]] && echo "$sha  $out" | sha256sum -c --quiet; then
    echo "ok       $out"
    return
  fi
  echo "fetching $out"
  curl -fsSL "$url" -o "$out"
  echo "$sha  $out" | sha256sum -c --quiet
}

fetch "$BASE/Data_feature_Discovery%20cohort_Breast%20Cancer.csv" \
      discovery_features.csv \
      25072d3c26b364832ee8a01d420911382c6be5b778ce7f761b347f63cda58158
fetch "$BASE/Data_feature_Validation%20Cohort_Breast%20Cancer.csv" \
      validation_features.csv \
      52d04b163668c2688afc9165662fc26e55560be13bf90d5bb5ed77fe98a4ef97
fetch "$BASE/List%20439ft_Model%20Breast%20Cancer.csv" \
      published_439_features.csv \
      4be2116834326441ebc848fd48fcf202b05c448b9b11a38443d5bc5fbd6b01de
fetch "$BASE/Model%20439ft.sav" \
      published_model_439ft.sav \
      85788f9a63a2f6b5162fc1794de24919ce284f13b405e89b2940941374e0b3e9

echo "processed data ready in $(pwd)"
