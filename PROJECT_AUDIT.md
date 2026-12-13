# Project Audit — Evidence-Grounded Cancer Driver Gene Prioritization through Path-Level Heterogeneous Graph Learning

Audit date: 2026-12-13. Scope: full directory inspection (source, data schemas, manifests, tests, logs).
No existing dataset or checkpoint was overwritten during the audit. Baseline tests before changes:
`python3 -m pytest -q` → **36 passed, 1 skipped** (live-API test skipped without `--live`).

## 1. Existing architecture

```
data/seed_cancer_genes.csv (22 seeds, 15 labelled drivers)
  -> enrich_dataset.py / src/enrichment/pipeline.run_enrichment
       STRING expansion (interaction_partners rounds + network completion)
       -> MyGene.info metadata for seeds + discovered proteins
       -> Reactome pathways (UniProt/Ensembl Content Service, symbol Analysis Service fallback)
       -> data/enriched/{string_interactions.csv, string_physical_interactions.csv,
                         proteins.csv, gene_metadata.csv, reactome_pathways.csv, enrichment_manifest.json}
  -> build_graph.py / src/graph/builder.build_graph_tables + save_graph
       -> data/graph/{nodes.csv, edges.csv, graph.json, graph_metadata.json, graph.pt}
  -> generate_candidate_paths.py / src/paths/path_generator.generate_candidate_paths
       -> data/candidate_paths/{candidate_paths.jsonl, candidate_paths.csv,
                                path_evidence.jsonl, path_generation_manifest.json}
  -> annotation (staged evidence scoring + PubMed deep dives; scripts/collect_new_negatives.py,
     scripts/iterative_paper_search.py, scripts/automated_paper_check.py,
     scripts/validate_sources.py, scripts/verify_papers_detailed.py)
       -> data/annotations/{path_annotations.csv, path_label_sources.csv,
                            path_source_validation.csv, paper_validation_detailed.csv, ...}
  -> train_path_gnn.py / src/training/pipeline.run_training
       (prepare_labeled -> grouped split -> PathGNN -> results/models/best_path_gnn.pt)
  -> evaluate_path_gnn.py / run_evaluation (+ --ablations)
       -> results/metrics/path_evaluation.json, results/predictions/path_predictions.csv
  -> validate_dataset.py (structural validation driver)
```

Configuration is centralised in `configs/default.yaml` (paths, enrichment, graph, path generation,
model, training) and loaded via `src/common.load_config`; relative paths resolve against the project root.

Legacy/dead code (not part of the live pipeline, still runnable): `src/model.py` + `src/build_graph.py`
+ `train.py` (gene-role classifier smoke test) and `train_demo.py`. They are superseded by
`src/models/path_gnn.py` + `src/graph/builder.py` + `train_path_gnn.py`.

## 2. Datasets and schemas (verified by inspection, 2026-12-13)

| File | Rows | Schema highlights |
|---|---|---|
| `data/seed_cancer_genes.csv` | 22 | `gene_symbol,cancer_role,label_source,label_confidence,is_seed,description`; 15 labelled drivers (7 oncogenes, 8 tumour suppressors), 7 unlabelled intermediates |
| `data/enriched/string_interactions.csv` | 4,127 | STRING functional ≥700; raw float + `*_1000`, 7 channel scores, `network_type`, `source`, `endpoint` |
| `data/enriched/string_physical_interactions.csv` | 4,290 | STRING physical subnetwork ≥400 |
| `data/enriched/proteins.csv` | 279 | `gene_symbol,string_id,is_seed,discovered_round,node_origin`; 22 seeds + 257 discovered |
| `data/enriched/gene_metadata.csv` | 277 | MyGene: entrez/ensembl/uniprot/gene_name/type/summary; 2 missing (`PHB`, `SLC9A3R1`) |
| `data/enriched/reactome_pathways.csv` | 4,657 | `gene_symbol,reactome_id,pathway_name,species,pathway_url,mapping_method`; 270/279 genes mapped |
| `data/graph/nodes.csv` | 1,308 | 15 `cancer_gene` + 264 `intermediate_protein` + 1,029 `pathway`; 21 columns incl. provenance |
| `data/graph/edges.csv` | 13,074 | 4,127 `protein_association` + 4,290 `physical_interaction` (undirected, sign `unknown`) + 4,657 `member_of` |
| `data/candidate_paths/candidate_paths.jsonl` | 8,686 | final labelled set (initial generation was 5,250; +3,517 collected negatives, −81 unknowns removed); per-path nodes/edges/confidences/relations/directions/signs/pathways |
| `data/candidate_paths/path_evidence.jsonl` | 8,686 | per-hop full evidence-edge dicts + pathway membership evidence |
| `data/annotations/path_annotations.csv` | 8,686 | `path_id,label,validated_from_paper`; 4,343×`1` / 4,343×`0`; 309 PMID-backed, 8,377 database-source |
| `data/annotations/path_label_sources.csv` | 8,686 | + `path_genes,source_type,n_papers,papers` |
| `results/predictions/path_predictions.csv` | 1,366 | test-split predictions: probability, logit path score, MC-dropout std, evidence IDs |
| `results/models/best_path_gnn.pt` | — | checkpoint: state_dict + model/train config + versions (inference-loadable) |

Derived deliverables added in this completion pass (from existing outputs, no new API calls):
`data/enriched/intermediate_proteins.csv` (257), `data/enriched/network_expansion_manifest.json`,
`data/graph/{heterogeneous_graph.pt, graph_nodes.csv, graph_edges.csv, graph_validation.json}`,
`data/dataset/path_dataset.{jsonl,csv}` + `annotation_manifest.json` (8,686 rows).

## 3. Current enrichment results (live run 2026-12-11, `enrichment_manifest.json`)

- STRING: `success`, 0 failed / 0 empty requests; 4,127 functional + 4,290 physical edges after merge; 257 new proteins.
- MyGene.info: `success`, 277/279 genes; empty: `PHB`, `SLC9A3R1` (explicitly recorded, never reported as success-with-data).
- Reactome: `success`, 270/279 genes with pathways; 9 empty explicitly listed as unmapped.
- Per-source manifest blocks record endpoints, query parameters, requested/successful/failed/empty counts,
  retry totals, HTTP status-code histograms, first-50 errors (with total), timestamps, cache/preserved-record counts.
- Exit code is non-zero unless every selected source is `success` (or `skipped`).

## 4. Known bugs found (and status)

Fixed in this completion pass:

1. `src/enrichment/mygene.py` — unguarded `float(_score)` could abort parsing; now safe-converted. Dead `stats.empty += 0` removed.
2. `src/enrichment/pipeline.py` — a malformed MyGene/Reactome per-gene response could abort the whole enrichment (only `try/finally` around loops). Now per-gene `try/except` records the gene as failed with the exception and continues; `_coerce_string` no longer raises on malformed pre-existing STRING rows.
3. `src/evaluation/metrics.py` — crashed on empty inputs; now returns an explicit undefined-metrics dict.
4. `src/training/splits.py` — `detect_leakage` assumed exactly 3 splits (`range(3)`); now iterates all split-name pairs.
5. `src/dataset/annotations.py` — `"NaN"` (capitalised) passed the non-empty-source check; now case-insensitive (`"", nan, none, null`).
6. `src/models/path_gnn.py` — MC-dropout `predict` could leave the model in train mode on exception; wrapped in `try/finally`.
7. `src/training/trainer.py` — `epochs=0` crashed on `load_state_dict(None)`; now validated (`epochs >= 1`) and best-state restore is guarded.
8. `src/training/pipeline.py` — evaluation silently shrank splits when annotation IDs disappeared; now records `split_ids_skipped_not_in_samples`. Caveat wording updated to paper/source-verified labels.
9. `scripts/iterative_paper_search.py` — pre-existing syntax error (stray closing `"""` mid-docstring) prevented compilation; fixed.

Still open (documented, not silently ignored):

- Graph statistics (`GraphStats`: degree/mean score) are computed over the full graph before splitting (transductive). Strict gene-disjoint splits therefore share aggregate statistics. Mitigation would require recomputing stats per split.
- Checkpoints contain no optimizer/epoch/RNG state → no training resume; `weights_only=False` pickle loading (same in dataset loader). Treat checkpoint files as trusted-input only.
- `no_relation` ablation is honoured only at model-construction time (`trainer.py`), not as a dataset mask; applying it at predict time to a relation-specific checkpoint is a silent no-op.
- `evaluate_path_gnn.py` ablation retraining defaults to 35 epochs (CLI-overridable) and ablation output entries carry no epoch/seed provenance.
- Split size tolerance (`tol=0.10`) is best-effort: a class-complete split outside tolerance is accepted and recorded, not rejected.
- Reactome Analysis Service route requests only the first 500 pathways; caches have no TTL/fingerprint invalidation; STRING has no response cache.
- `validate_dataset.py` assumes seed columns exist (KeyError instead of a validation error on malformed seeds) and does not verify path node/edge IDs against the graph tables.
- `muti_seed.py` executes at import, uses hard-coded absolute paths, and is not packaged/tested as a CLI.

## 5. Missing implementations (vs task specification) — status after this pass

| Task item | Status |
|---|---|
| §2 MyGene/Reactome repair + source-level reporting | Implemented previously; per-gene failure isolation and safe parsing repaired this pass. Manifest already records requests/success/failure/empty/retries/errors/timestamps per source. |
| §3 STRING expansion + `intermediate_proteins.csv` / `network_expansion_manifest.json` | Expansion implemented previously (partners rounds + network completion, dedupe, self-loop rejection, scores/channels preserved). Deliverable files now exported from existing outputs. |
| §4 Heterogeneous graph + validation | Implemented (3 node types present in data; cancer-type/biological-process nodes not created because no such data — by design, no fabricated nodes). `heterogeneous_graph.pt`, `graph_nodes/edges.csv`, `graph_validation.json` now exported. No PyG dependency: native PyTorch tensor dict (`node_index`, `edge_index_dict`). |
| §5 Candidate paths | Implemented with all required fields (see DATA_DICTIONARY.md); combined path confidence is represented by mean/min edge scores + path score fields rather than a single fabricated confidence. |
| §6 Path dataset + annotation states + template | Dataset export added (`data/dataset/path_dataset.*`, `annotation_manifest.json`); template regenerated for all 8,686 paths. Curated driver resources (COSMIC Census/OncoKB/IntOGen/CIViC) are **not integrated** (licensing/access) — endpoint roles remain the supplied seed list; recorded in DATA_DICTIONARY/METHODOLOGY. |
| §7 Path GNN + heads | Single path-classification head exists. Gene-level prioritization is provided by aggregation of path predictions (`src/evaluation/interpretation.py`), not a learned gene head. Calibrated probabilities: **not implemented** (MC-dropout std is an uncalibrated uncertainty signal). Checkpoint resume: not implemented. |
| §8 Gene-disjoint evaluation + baselines/ablations | `source_gene` grouping is the default; `strict_endpoints`/`strict_all_nodes` are implemented and raise rather than fall back — on the current dense graph they collapse to 1 component, so strict results are unavailable by design (documented). Baselines: majority + logistic regression. Ablations: no_string, no_reactome, no_gene_metadata, no_relation. Exported: `evaluation_results.json`, `evaluation_report.md`, `ablation_results.csv`, `gene_ranking.csv`, `path_ranking.csv`. MCC is derived from stored confusion matrices; calibration metrics are explicitly reported as not computed. |
| §9 Biological interpretation | Added: `src/evaluation/interpretation.py` + `scripts/generate_discovery_report.py` → `results/reports/gene_discovery_report.{json,csv}`, `biological_interpretations.md`. Grounding rules enforced (undirected = association only). |
| §7 `predict.py` CLI | Added (loads checkpoint, predicts a saved split or all labelled paths). |
| §11 Tests | Existing 36 offline tests retained; added `tests/test_deliverables.py` (interpretation ranking, metrics empty-guard, 2-split leakage detection, NaN-source rejection, missing-checkpoint CLI). Suite: 43 passed, 1 skipped. |
| §12 Docs | `README.md` (existing, updated), this audit, `METHODOLOGY.md`, `DATA_DICTIONARY.md`, `EXPERIMENTS.md` added. |

## 6. Data-quality issues

- 2 genes lack MyGene metadata (`PHB`, `SLC9A3R1`); 9 lack Reactome pathways — kept explicit as missing, never treated as absent evidence.
- `participates_in` relation is schema-only (0 edges); `regulates` has 0 edges (no user-supplied regulatory file), so every hop direction/sign is `unknown` and path orientation is alphabetical.
- `cancer_context` is null for all paths; no cancer-type nodes/edges exist (no TCGA/cBioPortal/DepMap/COSMIC/IntOGen integration).
- Graph validation (live data): 0 duplicate node/edge IDs, 0 invalid endpoint refs, scores within range, all signs `unknown`, protein graph = 1 connected component (279 nodes) — strict gene-disjoint splitting is therefore impossible on this graph by design.
- Candidate generation caps truncate heavily (original 5,250 paths saturated the 50/pair cap; ~1.97M pair-limit rejections recorded in the generation manifest).
- Collected negatives (3,517) are length-3/4 paths selected round-robin by source gene — a length/source skew in the negative class.
- Existing multi-seed file (`results/metrics/multi_seed_ablation.json`, 35-epoch cap, test_n=747) describes the superseded imbalanced snapshot, not the final balanced dataset; the 65-epoch rerun on the balanced split supersedes it once completed (see EXPERIMENTS.md).
- 3 of 904 unique PMIDs in the union of annotation files have empty abstracts in PubMed fetch (paths still fully supported via other PMIDs; detailed verification is 309/309).
- Labels are paper/source-verified automated annotations (309 paths PMID-backed with per-edge sentence proof; 8,377 database-source-backed). Label–feature circularity applies: labels derive from evidence classes (STRING/Reactome/NCBI) also used as model inputs.

## 7. Proposed implementation changes (remaining)

1. Calibration: temperature scaling on the validation split + ECE/Brier/reliability reporting in `compute_metrics`.
2. Ranking metrics: path-ranking Recall@k/NDCG within endpoint pairs; gene-ranking Hits@k against held-out endpoint genes.
3. Inductive graph statistics: recompute `GraphStats` per split (or drop degree/score aggregates from features) for strict gene-disjoint evaluation.
4. Checkpoint resume: save optimizer/epoch/RNG state; switch loading to `weights_only=True` with an explicit allowlist, or document trusted-input handling.
5. External validation when licensing permits: COSMIC Cancer Gene Census / IntOGen endpoint enrichment and TCGA co-mutation checks as *evaluation-only* data (never model features).
6. Reactome pagination beyond 500 pathways; cache TTL/fingerprinting; per-gene STRING partner attribution.
7. Record ablation epoch/seed provenance in evaluation output; enforce or explicitly waive split-size tolerance.
8. Package `muti_seed.py` as a proper CLI (arguments, `__main__` guard, config-relative paths) and back the 65-epoch balanced rerun.
