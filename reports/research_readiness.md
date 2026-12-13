# Prompt 0 — Repository Architecture & Research Readiness Assessment

Generated 2026-12-13 by direct inspection and numeric recomputation from stored
files (no manuscript number was taken on trust). Companion: `PROJECT_AUDIT.md`
(full audit from the earlier completion pass).

## 1. Repository architecture

```mermaid
flowchart LR
    SEED[data/seed_cancer_genes.csv<br/>22 seeds, 15 labelled drivers] --> ENR[enrich_dataset.py<br/>src/enrichment/]
    ENR -->|STRING partners + network| STR[(string_interactions.csv<br/>4,127 functional / 4,290 physical)]
    ENR -->|MyGene symbol/alias queries| MG[(gene_metadata.csv<br/>277/279 genes)]
    ENR -->|Reactome Content/Analysis routes| REA[(reactome_pathways.csv<br/>4,657 rows / 270 genes)]
    STR --> GRP[build_graph.py<br/>src/graph/builder.py]
    MG --> GRP
    REA --> GRP
    GRP --> G[(data/graph/<br/>1,308 nodes / 13,074 edges)]
    G --> GEN[generate_candidate_paths.py<br/>relation-aware DFS, ≤4 hops, 50/pair cap]
    GEN --> CP[(candidate_paths 5,250 initial<br/>+3,517 collected negatives = 8,686)]
    CP --> ANN[Staged annotation<br/>scoring → sub-event dive → PubMed<br/>sentence verification → balancing]
    ANN --> DS[(path_annotations.csv<br/>8,686 labels + provenance)]
    DS --> TR[train_path_gnn.py<br/>src/training/ Path GNN]
    TR --> CK[(best_path_gnn.pt)]
    CK --> EV[evaluate_path_gnn.py<br/>baselines + ablations]
    EV --> RES[(path_evaluation.json<br/>predictions, rankings, reports)]
    STR -. "same evidence classes reused as inputs (circularity)" .-> TR
    REA -.-> TR
```

Key modules: enrichment (`src/enrichment/{http,mygene,reactome,string_db,pipeline}.py`),
graph (`src/graph/builder.py`), paths (`src/paths/path_generator.py`), dataset
(`src/dataset/{annotations,path_dataset}.py`), model (`src/models/path_gnn.py`,
native relation-aware message passing, no PyG), training/evaluation
(`src/training/{splits,trainer,pipeline}.py`, `src/evaluation/metrics.py`),
CLI wrappers at repo root. Legacy dead code: `src/model.py`, `src/build_graph.py`,
`train.py`, `train_demo.py` (gene-role smoke demos, not used by the live pipeline).

## 2. Verified vs unverified manuscript claims (recomputed 2026-12-13)

| Claim | Stored source | Recomputed | Verdict |
|---|---|---|---|
| Graph 1,308 nodes / 13,074 edges | `data/graph/*` | 1,308 / 13,074 ✓ | Verified |
| Final dataset 8,686 (4,343/4,343) | `path_annotations.csv` | 8,686; 4,343×1, 4,343×0 ✓ | Verified |
| 309 PMID-backed, all edge-supported | `paper_validation_detailed.csv` | 309 rows; 309 `all_edges_supported=True` ✓ | Verified (edge-level; complete-path literature support is not separately recorded) |
| GNN test acc/balacc/Macro-F1/ROC-AUC 0.939/0.939/0.932/0.987 | `path_evaluation.json` | 0.9385/0.9387/0.9322/0.9872 ✓ | Verified (single seed 42) |
| Five-seed balanced accuracy 0.932 ± 0.004 | `multi_seed_ablation.json` | 0.9318 ± 0.0044, 65-epoch cap, test_n=1,366 ✓ | Verified |
| Logistic regression macro-F1 0.917 | `path_evaluation.json` | 0.9173 ✓ | Verified |
| Majority baseline accuracy 0.338 | `path_evaluation.json` | 0.3375 with train-prevalence implementation; test-set majority proportion is 0.663 | **Misleading as reported** — see Critical #1 |
| Source-gene-disjoint split | `split_assignment.json` + candidate paths | Source overlap 0 for all split pairs ✓; endpoint overlap 9–12 genes; all-gene overlap 122–165 genes | Verified for source scope only |
| Initial 5,250 paths saturated 50/pair cap | `path_generation_manifest.json` | 5,250 paths; 13 sources truncated; ~1.97M pair-limit rejections ✓ | Verified |

## 3. Critical methodological problems (severity-ranked)

1. **HIGH — Majority baseline is mis-implemented/misreported.** `pipeline.py` predicts
   the *training* majority class (negative, because the grouped train split happens to
   be negative-majority), yielding 0.338 accuracy on a 66%-positive test set. A
   majority classifier should be reported as the constant classifier achieving
   max(class prevalence) *without test leakage* — i.e. both train-majority (0.338,
   explained) and the test majority proportion (0.663, oracle) must be distinguished.
   Fix in Prompt 4.
2. **HIGH — Label–feature circularity.** Labels derive from STRING scores, Reactome
   disease/hallmark flags and NCBI role text — the same evidence classes used as GNN
   inputs. Performance partly measures rule re-learning. Independent validation
   (Prompt 3) is the remedy; until then claims must stay at "reproducing the
   annotation rule".
3. **HIGH — Split is source-gene-disjoint only.** Target genes (8–11) and all genes
   (122–165) overlap across splits; strict modes collapse to 1 component. Manuscript
   must not imply full gene-disjoint evaluation.
4. **MEDIUM — Transductive graph statistics.** Degree/mean-score features are computed
   over the full graph before splitting.
5. **MEDIUM — Candidate-set selection bias.** 50/pair shortest-first cap saturates for
   every pair; collected negatives are length-3/4 only, so class correlates with path
   length (see Prompt 1 distributions). Sampling improvement is Prompt 2.
6. **MEDIUM — No calibration, no ranking metrics, no CIs.** Probability quality and
   path/gene ranking performance are unmeasured (Prompt 4/5).
7. **MEDIUM — Annotation provenance is heterogeneous.** 309 paths have per-edge PubMed
   sentence proof; 8,377 have database-source provenance only. Complete-path (vs
   per-edge) literature support is not recorded. Negative = "no established
   cancer-association evidence", not biological unrelatedness.
8. **LOW — Engineering:** no checkpoint resume (`weights_only=False` load), ablation
   epoch provenance unrecorded, `muti_seed.py` executes at import with hard-coded
   paths, legacy dead modules retained.

## 4. Exact files requiring modification (roadmap mapping)

| Prompt | Files |
|---|---|
| 1 Dataset audit | new `src/dataset/audit.py`, `scripts/dataset_audit.py`, `tests/test_dataset_audit.py`; outputs `reports/dataset_audit.*`, `reports/*_statistics.csv`, `reports/annotation_quality.csv` |
| 2 Path sampling | `src/paths/path_generator.py` (add stratified sampler + manifest fields), `configs/default.yaml` (`path_generation.sampling`), `tests/test_graph_paths.py` additions |
| 3 Independent validation | new `scripts/independent_annotation.py`, `data/validation/` protocol + dataset, `src/evaluation/metrics.py` (MCC/sensitivity/specificity/calibration) |
| 4 Evaluation fix | `src/training/pipeline.py` (majority baseline + extra sklearn baselines), `src/evaluation/metrics.py`, `scripts/run_flat_baselines.py`, manuscript numbers in `report.tex`, `submission/elsevier/main.tex` |
| 5 Ablations | `src/dataset/path_dataset.py` (new masks: no_edge_evidence, no_path_context, no_gene_role, no_message_passing), `src/training/trainer.py` (no-MP variant), ablation runner script |
| 6 Interpretation | extend `src/evaluation/interpretation.py`, new `scripts/biological_analysis.py`, `results/reports/biological_interpretations.md` refresh + case studies |
| 7 Figures/supplement | new `scripts/make_manuscript_figures.py`, `submission/elsevier/figs/fig2..fig5`, integrate into `submission/elsevier/main.tex`, supplementary S5–S7 |

## 5. Prioritized roadmap

Prompt 1 (audit framework + reports) → Prompt 4 (baseline correction + extra
baselines + calibration; cheap, high reviewer value) → Prompt 7 figures
(mechanical, from existing results) → Prompt 6 interpretation analysis →
Prompt 2 sampler (implemented + compared, dataset not silently replaced) →
Prompt 3 independent validation protocol + sampled literature test set →
Prompt 5 extended ablations (implementation + single-seed screen; five-seed
full grid is ~5 h CPU and is scheduled as a background run, not fabricated).
