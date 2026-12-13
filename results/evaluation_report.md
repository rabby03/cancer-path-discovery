# Evaluation report

Exported: 2026-12-13T03:15:55+00:00 from `results/metrics/path_evaluation.json` and test-split predictions (no retraining).

- Split: source-gene grouped, sizes {'train': 6060, 'val': 1260, 'test': 1366} (test: 905 positive / 461 negative).
- Gene overlap across splits: {'pairs': {'train-val': {'source': 0, 'target': 11, 'endpoint': 12, 'all': 165}, 'train-test': {'source': 0, 'target': 8, 'endpoint': 9, 'all': 140}, 'val-test': {'source': 0, 'target': 8, 'endpoint': 9, 'all': 122}}, 'duplicate_path_ids_across_splits': 0, 'duplicate_node_sequences_across_splits': 0, 'required_disjoint_scope': 'source', 'leakage_detected': False}
- GNN (test): accuracy 0.939 | balanced accuracy 0.939 | macro-F1 0.932 | ROC-AUC 0.987 | PR-AUC 0.994
- Majority baseline: accuracy 0.337 | balanced accuracy 0.500 | macro-F1 0.252 | ROC-AUC 0.500 | PR-AUC 0.663
- Logistic-regression baseline: accuracy 0.925 | balanced accuracy 0.926 | macro-F1 0.917 | ROC-AUC 0.982 | PR-AUC 0.990

## Ablations (retrained variants, same test split)

| Method | Accuracy | Balanced acc. | Macro F1 | ROC-AUC | PR-AUC | MCC (derived) |
|---|---|---|---|---|---|---|
| full_gnn | 0.939 | 0.939 | 0.932 | 0.987 | 0.994 | 0.8654 |
| majority | 0.337 | 0.500 | 0.252 | 0.500 | 0.663 | 0.0 |
| logistic_regression | 0.925 | 0.926 | 0.917 | 0.982 | 0.990 | 0.8364 |
| no_gene_metadata | 0.936 | 0.934 | 0.929 | 0.987 | 0.993 | 0.8594 |
| no_reactome | 0.880 | 0.876 | 0.868 | 0.963 | 0.981 | 0.7386 |
| no_relation | 0.933 | 0.928 | 0.926 | 0.986 | 0.993 | 0.8518 |
| no_string | 0.938 | 0.938 | 0.931 | 0.984 | 0.992 | 0.8636 |

## Rankings

- `gene_ranking.csv`: endpoint genes aggregated from test path probabilities (mean/max probability, fraction predicted positive).
- `path_ranking.csv`: test paths ranked by predicted positive probability with pathways, relations and evidence IDs.

## Not computed

- Calibration (ECE/Brier/reliability): no calibration implementation exists in `src/evaluation/metrics.py`.
- Strict gene-disjoint (strict_endpoints / strict_all_nodes) evaluation: collapses to one connected component on this dense graph by design (see `src/training/splits.py`); cancer-type-disjoint evaluation is unavailable (no cancer_context in the dataset).

Caveat: Software validation is not scientific validation. Metrics are only as meaningful as the reviewed labels, the number of independent genes/paths, and the leakage controls; small test sets give unstable estimates.
