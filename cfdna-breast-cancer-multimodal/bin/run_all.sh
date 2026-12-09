#!/usr/bin/env bash
# Run the whole solution in a deterministic order.
set -euo pipefail

cd "$(dirname "$0")/.."

bash bin/fetch_data.sh
python bin/audit_data.py
python bin/reproduce_paper_pipeline.py
python bin/corrected_pipeline.py
python bin/make_figures.py
