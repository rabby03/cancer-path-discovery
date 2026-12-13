# Methodology

Research question: prioritise potential cancer driver genes by learning from
biologically meaningful **paths** in a heterogeneous gene–protein–pathway network,
rather than from individual gene features or generic connectivity. The learning unit
is a complete candidate molecular path between driver-gene endpoints. Paths are
hypotheses; STRING associations are undirected and not necessarily physical or causal,
Reactome membership is context, and a model score is not evidence of a
cancer-driving mechanism.

## 1. Enrichment (live sources, cached, retrying)

Entry point `enrich_dataset.py` → `src/enrichment/pipeline.run_enrichment`
(config: `configs/default.yaml` → `enrichment`).

- **STRING** (species 9606, CC BY 4.0): `interaction_partners` rounds
  (default 1 round, ≤20 partners/seed, score ≥700) discover partner proteins;
  `network` completion (functional ≥700, physical ≥400) then adds edges among all
  known proteins (seed–seed, seed–intermediate, intermediate–intermediate).
  Scores stored raw (0–1) plus `score_1000`; channel scores preserved; undirected
  pairs deduplicated keeping the highest combined score; self-loops rejected.
- **MyGene.info**: per-gene `symbol:` query with `alias:` fallback; exact-symbol
  human hits only; Entrez/Ensembl/UniProt identifiers validated by regex; multiple
  exact hits resolved by API `_score` with a warning recorded.
- **Reactome**: UniProt Content Service → Ensembl Content Service → symbol
  Analysis Service projection fallback; `R-HSA-*` IDs and `Homo sapiens` species
  enforced; route recorded per row (`mapping_method`).
- HTTP layer (`src/enrichment/http.py`): timeout, exponential backoff, `Retry-After`
  honoured (≤60 s), retryable statuses {429, 500, 502, 503, 504} plus
  timeout/connection errors. Per-source statistics (requests, successes, failures,
  empties, retries, status codes, errors, timestamps) are written to
  `enrichment_manifest.json`; status is `success` only when records exist and no
  request failed — empty results are reported as `empty`, never as success.
  One gene/source failure does not abort the remaining sources.
- Results resume from `cache/` and previously saved valid records are preserved
  (never overwritten by failures). Exit code is non-zero unless every selected
  source succeeded.

Licensing: STRING CC BY 4.0; Reactome data CC0 (see `LICENSES_AND_DATA_SOURCES.md`).

## 2. Heterogeneous graph

`build_graph.py` → `src/graph/builder.py`. Node types: `cancer_gene` (seed with an
oncogene/tumour-suppressor role), `intermediate_protein`, `pathway`.
Relations: `protein_association` (STRING functional, undirected, sign unknown),
`physical_interaction` (STRING physical subnetwork only, undirected, sign unknown),
`member_of` (gene→Reactome pathway, directed, sign unknown),
`regulates` (only from an optional user-supplied
`data/raw/regulatory_evidence.csv`; none exists currently, so 0 edges),
`participates_in` (schema-only, 0 edges). Every edge carries source DB, evidence ID,
URL, retrieval timestamp, mapping method and score scale. Undirected associations are
never given a direction; unknown sign stays `unknown`.

Validation (`validate_graph`) checks duplicate IDs, invalid types/relations/scores,
missing endpoints, canonical undirected orientation, provenance presence and
relation endpoint-type constraints. Outputs: `nodes.csv`, `edges.csv`, `graph.json`,
`graph_metadata.json`, `graph.pt` (tensor dict for the native PyTorch model; no
PyTorch Geometric dependency).

## 3. Candidate path generation

`generate_candidate_paths.py` → `src/paths/path_generator.py`. Relation-aware DFS over
gene/protein nodes only (pathways are context, attached when ≥2 path genes share a
pathway). Labelled cancer genes are endpoints only (configurable). Constraints:
max path length (default 4 hops), min STRING score (700), cycle avoidance,
reverse-orientation dedup for undirected paths, per-pair cap (50) with
shortest/highest-evidence-first retention, global cap, per-source expansion cap with
rejection accounting in the manifest. Undirected paths are oriented canonically
(alphabetical) — orientation is not causal.

## 4. Evidence-aware annotation

States: `1` = evidence-supported cancer-driving path, `0` = not-cancerous-evidence
path, `unknown`/blank = insufficient evidence (excluded from training, never treated
as 0). Schema: `path_id,label,validated_from_paper` (single validation column; every
labelled row must carry PMIDs or database source identifiers).

Stages: (1) single-flag Reactome baseline (superseded); (2) uniform 85-point
multi-evidence scoring rule (intermediate relevance 0–20, pathway 0–40, STRING edges
0–25, driver-endpoint gate); (3) full-text NCBI + Reactome sub-event deep dive of
uncertain paths; (4) per-pair PubMed sentence-level verification (both genes +
mechanism verb in one sentence/title, cancer context scored separately; 4,420 papers
screened); (5) iterative expanded PubMed search + schema simplification;
(6) class balancing by collection: expanded pools (500–1,000/pair) scored by a Stage-2
replication, 3,517 clean negatives appended. Final dataset: 8,686 paths
(4,343/4,343), of which 309 are PMID-backed (309/309 fully edge-supported after
detailed verification) and 8,377 database-source-backed. The 81 paths unresolved after
Stage 5 were removed from active files rather than retained as unknowns.

No COSMIC/OncoKB/IntOGen/CIViC data are integrated (licensing/access); endpoint roles
come from the supplied seed list. See `data/SOURCES.md`.

## 5. Path dataset and features

`src/dataset/path_dataset.py` builds in-memory samples: gene-node features (seed flag,
role one-hot, gene-type one-hot, identifier availability, log-degree, mean association
score, source/target/intermediate position flags), pathway features (size, coverage
fraction), edge features (STRING score, 7 channel scores, presence/direction/sign
flags), relation IDs, and an 8-dim path-context vector (length, mean/min edge score,
evidence completeness, direction-known fraction, pathway presence, cancer-type slot —
currently no cancer-type vocabulary). Labels and metadata are excluded from inputs
(unit-tested). Exported metadata+label view: `data/dataset/path_dataset.{jsonl,csv}`.

Limitation: graph statistics (degree, mean score) are computed over the full graph
before splitting (transductive features).

## 6. Model

`src/models/path_gnn.py`: native-PyTorch relation-aware message passing (per-relation
linear maps with edge-evidence gating, mean aggregation, LayerNorm residual; 3 layers,
hidden 64, dropout 0.2 by default), separate gene/pathway/edge encoders, pooling =
[mean genes, source, target, mean pathways, context] → MLP → single logit per path.
No gene-ID embeddings (generalises across genes by design). Optional MC-dropout at
predict time gives an uncalibrated uncertainty std (rough signal, not calibrated
probability). Gene-level prioritisation is derived by aggregating path probabilities
over endpoint incidence (`src/evaluation/interpretation.py`), not a learned head.

## 7. Splitting and leakage control

Default `source_gene` grouping: no source gene appears in more than one split
(targets/intermediates may appear in several — reported via overlap diagnostics).
`strict_endpoints` (no shared endpoint gene) and `strict_all_nodes` (no shared gene
at all) assign whole connected components and **raise an error rather than falling
back** when fewer than 3 components exist; on the current dense graph both collapse
to 1 component, so strict evaluation is unavailable by design. Duplicate path IDs and
identical node sequences across splits are detected and abort training; every split
must contain both classes.

## 8. Training and evaluation

`train_path_gnn.py` (250-epoch cap, Adam lr 1e-3, class-weighted BCE from train
prevalence, early stopping patience 30 on weighted validation loss, checkpoint =
best-validation state). `evaluate_path_gnn.py` reports accuracy, balanced accuracy,
macro precision/recall/F1, per-class metrics, ROC-AUC/PR-AUC (both classes only),
confusion matrix; baselines: majority class and flat-feature logistic regression;
ablations: no STRING scores, no Reactome context, no gene metadata, no
relation-specific message passing (retraining per ablation). Headline evaluation is
single-seed (seed 42); multi-seed confirmation is handled by `muti_seed.py`
(65-epoch cap — see EXPERIMENTS.md).

## 9. Biological interpretation

`scripts/generate_discovery_report.py` → `results/reports/gene_discovery_report.*` +
`biological_interpretations.md`. Rankings aggregate test-split path probabilities by
endpoint gene/role; every reported field (pathways, relations, evidence IDs) comes
from stored records. Undirected associations are described as associations only.

## 10. Reproducibility

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python scripts/live_api_check.py            # verify the 3 APIs + parsers live
python enrich_dataset.py --genes data/seed_cancer_genes.csv --out data/enriched
python build_graph.py
python validate_dataset.py
python generate_candidate_paths.py
python prepare_path_annotations.py          # template -> reviewers verify -> path_annotations.csv
python train_path_gnn.py --epochs 250
python evaluate_path_gnn.py --ablations
python muti_seed.py                          # multi-seed (65-epoch cap)
python predict.py --split test               # predictions for a saved split
python scripts/export_graph_deliverables.py  # section 3/4 derived files
python scripts/export_path_dataset.py        # section 6 dataset export + template
python scripts/export_evaluation_deliverables.py
python scripts/generate_discovery_report.py
python -m pytest -q                          # offline tests (mocked APIs)
SRC_LIVE=1 python -m pytest --live -q        # optional live connectivity test
```
