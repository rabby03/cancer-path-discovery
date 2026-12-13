# Installation

## Requirements
- Python ≥ 3.11 (developed and tested on Python 3.13.12)
- pip
- Internet access only for the live enrichment step (`enrich_dataset.py`) and live tests; all unit tests run offline with mocked APIs.
- Optional: NVIDIA GPU + CUDA-matched PyTorch for faster training. The pipeline auto-selects CUDA when available and otherwise runs on CPU (training flags: `--cpu`).

## Setup
```bash
git clone <repository-url> cancer_path_discovery   # or unpack the Zenodo archive
cd cancer_path_discovery
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python -c "import torch, pandas, sklearn, requests, yaml; print('imports OK')"
bash scripts/setup.sh   # auto-assembles split data files (path_evidence.jsonl parts) after cloning
python -m pytest -q    # expected: 43 passed, 1 skipped (live test)
```

## Dependencies (`requirements.txt`)
`numpy`, `pandas`, `scikit-learn`, `requests`, `pyyaml`, `torch`, `pytest`.
PyTorch Geometric is **not** required: `src/models/path_gnn.py` implements
relation-aware message passing in native PyTorch.

## Verified environment (live run, 2026-12-11)
Python 3.13.12 · NumPy 2.4.5 · pandas 3.0.5 · scikit-learn 1.9.0 · requests 2.32.5 ·
PyYAML 6.0.3 · torch 2.14.0+cu130 (CPU execution used for the reported runs; no GPU
was available). Exact versions are also recorded in every manifest
(`software_versions()`).

## Optional live check (requires internet)
```bash
python scripts/live_api_check.py
python -m pytest --live -q
```
