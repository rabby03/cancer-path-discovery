# Independent validation protocol (Prompt 3)

## Purpose
Evaluate the trained Path GNN against literature evidence that was **not** used to
produce the original database-derived labels, without retraining on the test set.

## Evidence separation
- **A. Original annotation evidence** (training labels): STRING scores/edges,
  Reactome disease/hallmark flags, NCBI Gene role text, Stage-2 rule scores.
- **B. Independent validation evidence** (this protocol): freshly retrieved PubMed
  publications, searched per adjacent gene pair with a cancer+mechanism query.
  Original annotation scores are never used as validation labels.

## Sampling
Test-split paths only (the model never trained on them), restricted to
database-source-backed paths (the 309 PMID-backed paths already have literature
labels from Stages 4–5 and are excluded so the validation evidence is new for
these paths). Stratified random sample: 40 label-1 + 40 label-0 database paths
(seed 42; labels used only to stratify the sample size, never shown to the
search procedure). Sampling frame and seed are recorded in the output CSV.

## Per-edge review rule
For each adjacent pair (A,B): PubMed query
`("A" AND "B" AND (cancer OR carcinoma OR tumor OR tumour OR neoplasm OR malignancy)
AND (interact* OR phosphorylat* OR bind* OR regulat* OR activat* OR inhibit* OR
complex OR mediat* OR recruit* OR associat* OR ubiquitin* OR degrad* OR stabil* OR signal*))`
(`TP53` also searched as `p53`), top 5 hits. An edge is **supported** if a title or a
single abstract sentence names both genes (symbol or `p53` alias for TP53) with a
mechanism verb; abbreviation sections are excluded. The exact supporting sentence
and PMID are recorded.

## Path outcomes (three-way, no forced labels)
- `1` — every edge supported (edge-supported; complete-path-in-cancer-context
  support is **not** inferred from per-edge papers unless a single publication
  names ≥3 path genes, which is flagged separately in the CSV).
- `0` — no edge supported.
- `U` — unresolved/partial (excluded from binary evaluation, never counted as 0).

## Reviewer agreement
Single automated literature review pass (this script). No second independent
reviewer was available, so no inter-rater agreement statistic (Cohen's kappa)
can be computed; this limitation is stated in the validation report. A human
reviewer should adjudicate the `U` cases and spot-check `1`/`0` decisions
before any journal submission relies on these labels.

## Model evaluation
The existing checkpoint's stored test predictions are compared with the
independent decisions (decided cases only): accuracy, balanced accuracy,
macro-F1, ROC-AUC, MCC, sensitivity, specificity, confusion matrix via
`src/evaluation/metrics.py`. The model is **not** retrained. Small decided
samples make estimates unstable — counts are always reported alongside metrics.

## Failure handling
PubMed failures are recorded per query (`search_status`); a failed edge search
yields `U`, never `0`.
