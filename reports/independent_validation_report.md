# Independent validation report (Prompt 3)

Single automated literature pass; no second reviewer, so no agreement statistic. Edge-supported decision does not imply complete-path-in-context support.

- Sampled: 80 database-backed test paths (40 label-1 + 40 label-0 by original annotation, seed 42).
- Independent decisions: {'1': 38, 'U': 39, '0': 3} (1=all edges supported, 0=no edge supported, U=partial/unresolved).
- Decided cases with model predictions: 41.

Model vs independent decisions: accuracy 0.659, balanced accuracy 0.662, macro-F1 0.502, ROC-AUC 0.596, MCC 0.1754757045775456, sensitivity 0.6578947368421053, specificity 0.6666666666666666.
Confusion matrix: [[2, 1], [13, 25]]

Per-path PMIDs, sentences and decisions: `data/validation/independent_annotation_sample.csv`.
