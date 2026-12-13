#!/usr/bin/env bash
# Post-clone setup: assemble split data files automatically, then verify.
set -euo pipefail
cd "$(dirname "$0")/.."
echo "== Assembling split data files (path_evidence.jsonl) =="
python3 scripts/assemble_path_evidence.py
echo "== Verifying imports =="
python3 -c "import torch, pandas, sklearn, requests, yaml; print('imports OK')"
echo "== Setup complete =="
echo "Optional: python -m pytest -q   (offline test suite)"
