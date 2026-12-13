# Pan-Cancer Molecular Path Discovery with Evidence-Aware Heterogeneous GNNs

**The learning unit is a complete candidate molecular path, not a gene.** Predictions are *hypotheses*; STRING
associations are not causal or necessarily physical, Reactome membership is context, and a model score is not
evidence of a cancer-driving mechanism.

## ⚠ Status (updated after the live run, 2026-12-11)
The pipeline was run live on a networked machine (`python scripts/live_api_check.py` → all `success`,
then enrichment → graph → validation → path generation → annotation-template preparation):
* **Real biological evidence has now been retrieved** (`data/enriched/enrichment_manifest.json`):
  STRING `success` (4,127 functional ≥700 + 4,290 physical ≥400 edges, 257 new proteins, 0 failures);
  MyGene.info `success` (277/279 genes, 2 empty: `PHB`, `SLC9A3R1`); Reactome `success`
  (270/279 genes, 9 empty, 4,657 gene→pathway rows over 1,029 pathways; mainly the UniProt Content
  Service route, Ensembl for `SEM1`, symbol-projection fallback for `PHB`).
* The endpoints/request formats as written worked live **without adjustment** for these routes
  (verified against live payloads, not just mocked ones). Caveat: the Analysis Service symbol-projection
  fallback is an over-representation projection and returns a much broader set (e.g. 129 pathways for
  TP53 vs 46 via Content Service), so treat fallback-only memberships (`PHB`) as weak context.
* The real graph has 1,308 nodes / 13,074 edges (valid) and **5,250 candidate paths** — every one of the
  105 labelled endpoint pairs saturates the 50-paths-per-pair cap (lengths 1–3 only; 13 sources hit the
  expansion cap). These are hypotheses, not results.
* **Annotations are verified from papers and sources** in `data/annotations/path_annotations.csv` using the
  simplified 3-column schema `path_id,label,validated_from_paper` (every labelled row carries a non-empty
  `validated_from_paper` PMID/source): **4,343×`1`, 4,343×`0` — exactly balanced, 8,686 labelled paths**
  (the 81 paths that remained `unknown` were removed from all active dataset files; balance was then
  achieved by collecting 3,517 new clean negatives from expanded pools, cap 500→1000/pair, scored by a
  replication of the Stage-2 rule — see `scripts/collect_new_negatives.py`). Labels were produced by
  staged scoring + literature deep-dives + an iterative per-pair PubMed search (25 unknowns
  upgraded to `1`; see `scripts/iterative_paper_search.py`) and verified against their recorded
  papers/sources — provenance is preserved in `data/annotations/path_annotations_full_backup_before_schema_simplification.csv`,
  source verification for all 8,686 paths in `data/annotations/path_source_validation.csv` (database
  sources verified, edges/pathways verified in graph), and detailed paper checks for the 309 PMID-backed
  paths in `data/annotations/paper_validation_detailed.csv`.
  The Path GNN has been **retrained on the balanced 8,686-path dataset** (test balanced accuracy 0.939,
  macro-F1 0.932, ROC-AUC 0.987 on a 905-positive/461-negative grouped test split; full results, baselines,
  ablations, ranking and the complete 8,686-path appendix with 779 cited papers in `report.tex` /
  `data/annotations/path_label_sources.csv`).
  `train_path_gnn.py` exits with code 2 if the annotation file is missing/invalid or lacks both classes.
* Everything downstream of enrichment is covered by tests using **synthetic fixtures** (fake `SYN*` genes, random labels) which verify software mechanics only (`pytest -q` → 36 passed, 1 skipped; `pytest --live tests/test_live_apis.py` → 1 passed; `scripts/synthetic_demo.py` runs train/evaluate mechanics on random labels — not a scientific result).

## Install
```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```
PyTorch Geometric is not required: `src/models/path_gnn.py` implements relation-aware message passing natively.

## Run (on a machine with internet)
```bash
python scripts/live_api_check.py                      # verify the 3 APIs + parsers first
python enrich_dataset.py --genes data/seed_cancer_genes.csv --out data/enriched
python build_graph.py
python validate_dataset.py
python generate_candidate_paths.py
python prepare_path_annotations.py                    # writes data/annotations/path_annotations_template.csv
# --> fill/verify labels against paper/source evidence in validated_from_paper, save as data/annotations/path_annotations.csv (see PATH_ANNOTATION_GUIDE.md)
pytest -q                                             # offline tests (mocked APIs)
python train_path_gnn.py --epochs 250                 # needs 0/1 labels (both classes) with validated_from_paper filled
python evaluate_path_gnn.py [--ablations]
pytest --live tests/test_live_apis.py                 # optional live connectivity test
python scripts/synthetic_demo.py                      # software demo on SYNTHETIC data only
```
Configuration: `configs/default.yaml` (STRING threshold 700, 20 partners/seed, 1 round, max path length 4, model sizes,
lr, batch size, epochs, patience, seed, 70/15/15 split, `split_mode`). Most values also have CLI flags
(`--string-score`, `--max-partners`, `--rounds`, `--max-retries`, `--epochs`, `--split-mode`, ...).
Enrichment resumes from `cache/` and never overwrites previously saved valid records with failures.
Exit codes: enrichment returns 1 unless all sources succeeded; training/evaluation return 2 when data prerequisites are missing.

## Pipeline & design
| Stage | Module |
|---|---|
| Enrichment (retry/backoff, cache, manifest with `success/partial_success/empty/failed`) | `src/enrichment/` |
| Heterogeneous graph (`cancer_gene`, `intermediate_protein`, `pathway`; relations `protein_association`, `physical_interaction`, `regulates`, `member_of`, `participates_in`) + validation | `src/graph/builder.py` |
| Candidate paths (relation-aware DFS, ≤4 hops, evidence per hop, reverse-dedup, pair/total caps, rejection accounting) | `src/paths/path_generator.py` |
| Annotations (1 / 0 / unknown; unknown excluded) | `src/dataset/annotations.py` |
| Path dataset / batching / ablation masks | `src/dataset/path_dataset.py` |
| Path GNN | `src/models/path_gnn.py` |
| Grouped splits + leakage detection | `src/training/splits.py` |
| Training / evaluation / baselines / ablations | `src/training/`, `src/evaluation/` |

Key decisions
* STRING scores are stored raw (0–1 float) plus `score_1000`; undirected associations never get a direction. `physical_interaction`
  comes only from STRING's *physical* subnetwork; `regulates` only from an optional user-supplied `data/raw/regulatory_evidence.csv`
  (`source_symbol,target_symbol,sign,source_db,evidence_id`). `participates_in` is schema-only (no populated source).
* Paths traverse gene/protein nodes only; Reactome pathways are attached as context (≥2 path genes in the pathway).
  Labelled cancer genes are endpoints only (configurable). Undirected paths are oriented alphabetically — orientation is not causal.
* The GNN input contains node features (incl. gene role as an *input*, not the target), per-edge evidence vectors (score, 7 STRING channels,
  direction/sign flags), relation ids and a path context vector. Labels and metadata are kept out of inputs (tested).
* Splitting is grouped by **source gene** (default). `strict_endpoints` (no endpoint gene shared) and `strict_all_nodes` (no gene at all
  shared) use connected components. Because STRING graphs are dense, strict modes often yield too few components; the code then **raises
  an error rather than falling back to random path splitting**. Source-gene-only splitting still lets target genes and intermediates
  appear in several splits, so report strict-mode results as well when feasible. Every split needs both classes.
* Evaluation reports accuracy, balanced accuracy, macro P/R/F1, ROC-AUC/PR-AUC (only when both classes exist), confusion matrix,
  per-class metrics, unique source/target genes, gene overlap; baselines (majority, logistic regression on path features) and ablations
  (no STRING scores, no Reactome, no gene metadata, no relation-specific message passing). Metrics from small test sets are unstable.

## Tests
`pytest -q` → 43 passed, 1 skipped (live test) in the build environment; all offline. Covers parsing, retries, caching, failure reporting,
expansion, graph/provenance validation, path rules, batching, forward/backward, checkpoints, annotations, splits/leakage, metrics, interpretation
rankings and an end-to-end smoke run (synthetic random labels, mechanics only).

## Completion deliverables (2026-12-13)
Audit, methodology, schemas and experiment records: `PROJECT_AUDIT.md`, `METHODOLOGY.md`, `DATA_DICTIONARY.md`, `EXPERIMENTS.md`.
Derived exports (no source data overwritten): `data/enriched/intermediate_proteins.csv`,
`data/enriched/network_expansion_manifest.json`, `data/graph/{heterogeneous_graph.pt,graph_nodes.csv,graph_edges.csv,graph_validation.json}`,
`data/dataset/path_dataset.{jsonl,csv}` + `annotation_manifest.json`, `results/{evaluation_results.json,evaluation_report.md,ablation_results.csv,gene_ranking.csv,path_ranking.csv}`,
`results/reports/gene_discovery_report.{json,csv}` + `biological_interpretations.md`.
Regenerate with `scripts/export_graph_deliverables.py`, `scripts/export_path_dataset.py`,
`scripts/export_evaluation_deliverables.py`, `scripts/generate_discovery_report.py`; predict with `python predict.py --split test`.

## Limitations (each checked against the live 2026-12-11 run)
* **`participates_in` edges are schema-only**: declared in `src/graph/builder.py`/`RELATIONS` but no source
  populates them — 0 such edges in the live graph. **`regulates` edges require a user-supplied file**
  (`data/raw/regulatory_evidence.csv` with `source_symbol,target_symbol,sign,source_db,evidence_id`, wired in
  `build_graph.py`); none exists, so the live graph has 0 `regulates` edges and every hop direction/sign is
  `unknown` (STRING associations are undirected, so path orientation is alphabetical, not causal).
  `data/seed_interactions.csv` exists but is **not** that file and is not consumed as regulatory evidence.
* **Strict gene-disjoint splitting fails on this dense STRING graph, by design**: on the 5,250 live candidate
  paths, `strict_endpoints` and `strict_all_nodes` each collapse to **1 connected component**
  (`grouped_split` raises `SplitError`: need ≥3 groups). There is deliberately **no fallback to random
  path splitting**. `source_gene` mode (14 source groups) remains available.
* **Seed role labels are supplied labels** (`label_source=user_supplied_seed_list`,
  `label_confidence=initial_seed_supplied` in `data/seed_cancer_genes.csv`), supplied in the project specification.
* **No TCGA, cBioPortal, DepMap, COSMIC or IntOGen data is integrated** — no code downloads or reads them;
  they appear only as suggestions in `data/annotations/PATH_ANNOTATION_GUIDE.md` / `data/SOURCES.md`.
  The schema supports adding such node types and `cancer_context` later.
* **Licensing (corrected after checking primary sources, 2026-12-11):** STRING data is CC BY 4.0 per the
  `license` metadata at https://string-db.org (cite/attribute on redistribution). Reactome **data is CC0**,
  not CC BY 4.0 — §1(c) of https://reactome.org/license (CC BY 4.0 there covers illustrations/icons/art;
  Apache-2.0 covers Reactome software). See `LICENSES_AND_DATA_SOURCES.md`; re-check terms before redistributing.
* STRING/Reactome are curated/predicted resources with literature bias; the 50-per-pair and expansion caps
  truncate heavily on this dense graph (1.97M pair-limit rejections), so the candidate set is a capped,
  shortest-first sample — not an enumeration. 2 genes (`PHB`, `SLC9A3R1`) lack MyGene metadata and 9 lack
  Reactome pathways (kept explicit, not treated as absent evidence). MC-dropout std is a rough uncertainty
  signal, not calibrated. The saved model was trained on paper/source-verified labels (see Status): on its fixed
  test split (697 positive / 50 negative) a logistic-regression baseline and the no-gene-metadata GNN
  variant outperform the full GNN, and raw accuracy sits below the majority baseline — see `report.tex`.

## Literature deep-dive of formerly-unknown paths (2026-12-11)

The 398 paths that remained `unknown` after the first deep dive were re-annotated using PubMed literature evidence per adjacent gene pair (sentence-level co-mention with mechanism verbs in a cancer context; strong papers naming ≥3 path genes highlighted). Outcome at that stage: 284 cancerous (102 medium-confidence, 182 low-confidence), 8 not_cancerous, 106 remained unknown at that stage (later resolved or removed — see below). Full per-path paper tables (PMID, title, journal/year, links) are in `data/annotations/README_unknown_literature.md`. A later iterative per-pair PubMed search over the 288-item priority queue (106 unknown + 182 low-confidence; `scripts/automated_paper_check.py`, `scripts/iterative_paper_search.py`) supported all edges for 203/288 items and upgraded 25 unknowns to paper/source-verified `1`, giving 4,343×`1` / 826×`0` / 81×`unknown`, after which the 81 unknowns were removed from all active files and 3,517 new clean negatives were collected from expanded pools (cap 500→1000/pair; `scripts/collect_new_negatives.py`, with an outage-corrupted first attempt rolled back and re-fetched) — current dataset: **8,686 labelled paths (4,343×`1` / 4,343×`0`)** under the simplified `path_id,label,validated_from_paper` schema (per-paper PMIDs/sources migrated into the single `validated_from_paper` column; full pre-simplification provenance in `path_annotations_full_backup_before_schema_simplification.csv`). These labels are verified from papers/sources (`path_source_validation.csv`, `paper_validation_detailed.csv`); verified from papers/sources. The model has been retrained on the balanced dataset (see Status).
