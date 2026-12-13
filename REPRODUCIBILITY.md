# Reproducibility & data governance

## Environment and seeds
- Python dependencies: `requirements.txt` (see `INSTALLATION.md` for the verified environment).
- Random seeds: training seed from `configs/default.yaml` (`training.seed`, default 42)
  drives split assignment (in `train_path_gnn.py` runs), model initialisation and
  shuffling via `src/training/trainer.set_seed` (Python/NumPy/Torch/CUDA) and a seeded
  DataLoader generator. Multi-seed runs (`muti_seed.py`) fix the saved split and vary
  only the training seed over [1, 42, 100, 1000, 2000].
- All pipeline parameters live in `configs/default.yaml` (STRING thresholds/rounds,
  graph physical threshold, path-generation caps, model sizes, training hyper-parameters).

## Dataset versioning (SHA-256, computed 2026-12-13)
| File | SHA-256 |
|---|---|
| `data/annotations/path_annotations.csv` | `53855a8279ea00dc8fa93b2842e99d112ae1b90c5485b50c3688b2135c7993b2` |
| `data/graph/nodes.csv` | `91e4bbcb782d9a6d1fd5ad4bbd32a06de6499ca7b93404bc9363ea437a591145` |
| `data/graph/edges.csv` | `d25bdcb36783ff92d6eaa618a8867579fd4a69238fb54476e6aa87c3fdfbdd1a` |
| `results/models/best_path_gnn.pt` | `188a797b9f923bb662f849dd43622c157c76e7ca9a231afe2ce3a78b29458a9b` |

Enrichment retrieval timestamps are stored per record (`retrieved_at`) and per source
in `data/enriched/enrichment_manifest.json` (live run: 2026-12-11).

## Reproduction commands (in order)
```bash
python scripts/live_api_check.py                      # optional: verify APIs/parsers live
python enrich_dataset.py --genes data/seed_cancer_genes.csv --out data/enriched
python build_graph.py
python validate_dataset.py
python generate_candidate_paths.py
# annotation: see data/annotations/PATH_ANNOTATION_GUIDE.md
python prepare_path_annotations.py                    # template (label=unknown)
python scripts/validate_sources.py                    # source verification (existing outputs)
python scripts/verify_papers_detailed.py              # per-edge PubMed verification
python train_path_gnn.py --epochs 250
python evaluate_path_gnn.py --ablations --epochs 250
python muti_seed.py                                   # five-seed confirmation (65-epoch cap)
python predict.py --split test                        # reproduce test predictions from checkpoint
python scripts/run_flat_baselines.py                  # corrected baselines + calibration
python scripts/dataset_audit.py                       # Prompt 1 audit reports
python scripts/export_graph_deliverables.py
python scripts/export_path_dataset.py
python scripts/export_evaluation_deliverables.py
python scripts/generate_discovery_report.py
python scripts/biological_analysis.py
python scripts/make_manuscript_figures.py
python scripts/independent_annotation.py              # Prompt 3 sampled literature validation
python -m pytest -q                                   # offline tests (43 passed, 1 skipped)
```
Note: re-running enrichment live may return newer STRING/Reactome records than the
2026-12-11 snapshot; hashes above pin the reported dataset version.

## Checkpoint documentation
`results/models/best_path_gnn.pt` (torch.save dict): `state_dict`, `model_config`,
full training `config`, `software_versions`, `saved_at`, and `extra` (vocab + train info).
It is **inference-only** (no optimizer/epoch/RNG state, so training cannot be resumed
from it) and is loaded with `weights_only=False` — load only trusted files:
```python
from src.training.trainer import load_checkpoint
model, ckpt = load_checkpoint("results/models/best_path_gnn.pt", device="cpu")
```

## Data governance & licensing (review before redistribution)
| Source | Terms (verified 2026-12-11; re-check before redistribution) | Redistribution guidance |
|---|---|---|
| STRING | CC BY 4.0 — attribution required (cite Szklarczyk et al.) | Scores/edges in `string_interactions.csv` may be redistributed with attribution |
| Reactome | Database **data CC0** (Reactome License §1(c)); illustrations/icons CC BY 4.0 and software Apache-2.0 do not apply to the data used here | Pathway memberships redistributable; citation encouraged |
| NCBI Gene / MyGene.info | Aggregated public records; underlying sources (NCBI, Ensembl, UniProt) have their own terms | Gene metadata redistributable with attribution; check MyGene docs for current terms |
| PubMed | Bibliographic metadata (PMID, title, citation) is public; abstract sentences stored in verification files are short excerpts used for evidence checking | Keep excerpts minimal (as done: ≤300-char evidence sentences); do not bulk-redistribute abstracts |
| This project's derived data/labels | Project outputs (annotations, predictions) are the authors' derived data | Deposit with the software release (see below); predictions are hypotheses, not clinical claims |

No controlled-access or licence-restricted datasets (e.g. COSMIC Cancer Gene Census,
OncoKB licensed content) are downloaded or included.

Software license: MIT (see `LICENSE`). **Note:** `data/candidate_paths/path_evidence.jsonl`
(~112 MB) exceeds GitHub's 100 MB single-file limit, so it is stored as five
≤26 MB line-boundary parts (`path_evidence_part01..05.jsonl` + `path_evidence_parts.json`
with SHA-256 manifest). Restore it with `python scripts/assemble_path_evidence.py` — or automatically: `bash scripts/setup.sh` after cloning, `ensure_path_evidence()` at pipeline entry points, and `generate_candidate_paths.py` re-splits automatically after writing.
The repository is hosted on GitHub (https://github.com/rabby03/cancer-path-discovery);
no Zenodo DOI is minted for this release.

## GitHub → Zenodo release preparation
1. `git init` (not yet initialised in the working copy), add code/configs/docs/manuscript;
   exclude caches (`cache/`, `__pycache__/`) and decide on large data files (Zenodo/LFS).
2. Tag the release: `git tag v1.0.0` (see `RELEASE_NOTES.md`); enable the Zenodo–GitHub
   webhook in the repository settings so the release archives automatically and mints a DOI.
   **Do not fabricate a DOI** — cite the DOI returned by Zenodo after the release.
3. `CITATION.cff` and `.zenodo.json` are provided; update author names/ORCIDs before release.
