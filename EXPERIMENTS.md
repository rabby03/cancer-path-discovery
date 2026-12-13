# Experiments

All numbers below are taken from stored result files (no retraining was performed
for this document, except where stated). Labels are paper/source-verified automated
annotations; results measure reproducibility of the annotation rule under a
source-gene-grouped split, subject to label–feature circularity (see
`PROJECT_AUDIT.md` §6 and `METHODOLOGY.md` §8).

## E1. Main training (balanced dataset, single seed)

- Data: 8,686 labelled paths (4,343 positive / 4,343 negative).
- Split: source-gene grouped 70/15/15 → train 6,060 / validation 1,260 / test 1,366
  (test: 905 positive / 461 negative, because whole source-gene groups are assigned
  to splits; unique test source genes = 4, target genes = 8).
- Training: 250-epoch cap, early stopping (patience 30) stopped at epoch 51,
  best validation loss 0.2240 (`results/metrics/dataset_manifest.json`, seed 42).
- Command: `python3 -u train_path_gnn.py --epochs 250`

Test-split results (`results/metrics/path_evaluation.json`, evaluated 2026-12-12):

| Method | Accuracy | Balanced acc. | Macro F1 | ROC-AUC | PR-AUC |
|---|---|---|---|---|---|
| Full Path GNN | 0.939 | 0.939 | 0.932 | 0.987 | 0.994 |
| Majority baseline | 0.338 | 0.500 | 0.252 | 0.500 | 0.663 |
| Logistic regression (flat path features) | 0.925 | 0.926 | 0.917 | 0.982 | 0.990 |
| GNN, no STRING scores (ablation) | 0.938 | 0.938 | 0.931 | 0.984 | 0.992 |
| GNN, no Reactome context (ablation) | 0.880 | 0.876 | 0.868 | 0.963 | 0.981 |
| GNN, no gene metadata (ablation) | 0.936 | 0.934 | 0.930 | 0.987 | 0.993 |
| GNN, no relation-specific MP (ablation) | 0.933 | 0.928 | 0.926 | 0.986 | 0.993 |

Full GNN confusion matrix (labels 0,1): [[433, 28], [56, 849]]; negative-class
precision 0.885 / recall 0.939; positive precision 0.968 / recall 0.938.
MCC values derived from these matrices are in `results/ablation_results.csv`.
Command: `python3 -u evaluate_path_gnn.py --ablations --epochs 250`
(Note: `evaluate_path_gnn.py` defaults ablation retraining to a 35-epoch cap unless
`--epochs` is passed; the stored ablation run used 250.)

Interpretation caveats: ablation margins ≤0.005 balanced accuracy are within
plausible single-seed noise (461 test negatives); the Reactome ablation gap partly
reflects label derivation from Reactome disease flags (circularity). Raw accuracy
is misleading under the grouped split (majority baseline: 0.338 accuracy at chance
balanced accuracy).

## E2. Multi-seed confirmation

Existing file `results/metrics/multi_seed_ablation.json` (seeds 1/42/100/1000/2000,
35-epoch cap, fixed split, test_n=747) was produced on the **superseded imbalanced
snapshot** and must not be quoted as performance on the final balanced dataset.
For reference only, its summary (full GNN) was balanced accuracy 0.9257 ± 0.0078,
ROC-AUC 0.9822 ± 0.0016; no_gene_metadata balanced accuracy 0.9437 ± 0.0043,
ROC-AUC 0.9846 ± 0.0013.

Current status: rerun on the balanced 8,686-path dataset with a **65-epoch cap**
(`muti_seed.py`, `EPOCHS = 65`, fixed saved split, methods `full` and
`no_gene_metadata`, seeds 1/42/100/1000/2000) launched 2026-12-13 (CPU only).
Final results (`results/metrics/multi_seed_ablation.json`, completed 2026-12-13;
fixed saved split, test_n=1,366, 65-epoch cap, early stopping):

| Method | Seed | Accuracy | Balanced acc. | Macro-F1 | ROC-AUC | Epochs run |
|---|---|---|---|---|---|---|
| full | 1 | 0.926 | 0.932 | 0.920 | 0.985 | 46 |
| full | 42 | 0.935 | 0.939 | 0.929 | 0.987 | 63 |
| full | 100 | 0.932 | 0.934 | 0.925 | 0.987 | 45 |
| full | 1000 | 0.932 | 0.928 | 0.925 | 0.985 | 61 |
| full | 2000 | 0.918 | 0.926 | 0.911 | 0.984 | 47 |
| no_gene_metadata | 1 | 0.922 | 0.926 | 0.915 | 0.981 | 41 |
| no_gene_metadata | 42 | 0.933 | 0.929 | 0.926 | 0.987 | 62 |
| no_gene_metadata | 100 | 0.926 | 0.926 | 0.919 | 0.985 | 51 |
| no_gene_metadata | 1000 | 0.935 | 0.925 | 0.927 | 0.986 | 63 |
| no_gene_metadata | 2000 | 0.925 | 0.917 | 0.917 | 0.986 | 52 |

Five-seed summaries (mean ± population s.d., full precision in the JSON):

| Method | Accuracy | Balanced acc. | Macro-F1 | ROC-AUC | PR-AUC |
|---|---|---|---|---|---|
| full | 0.9286 ± 0.0060 | 0.9318 ± 0.0044 | 0.9219 ± 0.0061 | 0.9855 ± 0.0013 | 0.9930 ± 0.0006 |
| no_gene_metadata | 0.9284 ± 0.0048 | 0.9244 ± 0.0039 | 0.9206 ± 0.0048 | 0.9850 ± 0.0020 | 0.9927 ± 0.0009 |

The full model has higher balanced accuracy on all five paired seeds
(mean difference +0.007). The superseded-snapshot file was backed up before
this rerun; the JSON above is now the current balanced-dataset record.

Reproduce with:

```bash
python3 -u muti_seed.py
```

Regenerate the exports so the final numbers flow into
`results/evaluation_results.json`:

```bash
python3 scripts/export_evaluation_deliverables.py
```

## E3. Strict gene-disjoint evaluation (not run — unavailable by design)

`strict_endpoints` and `strict_all_nodes` splits are implemented in
`src/training/splits.py` (whole connected components per split, error instead of
random fallback). On the current dense STRING graph both collapse to **1 connected
component** (the 279-node protein graph is a single connected component), so no strict split exists. This is reported, not worked
around. Cancer-type-disjoint evaluation is unavailable (no `cancer_context` data).

## E4. Annotation verification experiments

- Source validation (`scripts/validate_sources.py` → `path_source_validation.csv`):
  all 8,686 paths source-verified (edges/pathways in graph, metadata coverage).
- Detailed paper verification (`scripts/verify_papers_detailed.py` →
  `paper_validation_detailed.csv`): 309 PMID-backed paths, **309/309 fully
  edge-supported** after resolving the final 7 unsupported edges across 6 paths
  (aliases `VPS34`/`p110α`/`IGF-1R` and the `correlat` mechanism term were added to
  the checker; supporting PMIDs appended to `path_annotations.csv`).
- Balancing collection (`scripts/collect_new_negatives.py`): expanded pools
  (500/pair → 52,500 generated; 1,000/pair → 105,000) scored by the Stage-2
  replication; an outage-corrupted first attempt (2,981 misclassified negatives)
  was rolled back and re-fetched cleanly before appending 3,517 negatives.

## E5. Software-only demos (not scientific results)

- `python -m pytest -q` — 43 passed, 1 skipped (offline, mocked APIs;
  synthetic `SYN*` fixtures verify mechanics only).
- `python scripts/synthetic_demo.py` — end-to-end train/evaluate mechanics on
  synthetic random labels; explicitly not a scientific result.
- `python scripts/live_api_check.py` and `pytest --live` — live STRING/MyGene/Reactome
  connectivity and parser checks (require internet).

## E6. Not computed (explicit gaps)

Calibration metrics (ECE/Brier/reliability), confidence intervals, threshold sweeps,
per-subgroup (source-gene/length) metrics, ranking metrics beyond the exported
probability rankings (`results/gene_ranking.csv`, `results/path_ranking.csv`), and
external validation against COSMIC/IntOGen/TCGA (no such data integrated; licensing).
See PROJECT_AUDIT.md §7 for the proposed additions.
