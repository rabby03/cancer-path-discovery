# Data Dictionary

Column meanings for the principal datasets. Schemas were verified against the files
on 2026-12-13 (see PROJECT_AUDIT.md). `—` marks fields that are always empty/null in
the current live data.

## Inputs / seeds
`data/seed_cancer_genes.csv` (22 rows): `gene_symbol`, `cancer_role`
(oncogene/tumor_suppressor or blank), `label_source` (`user_supplied_seed_list`),
`label_confidence` (`initial_seed_supplied` / `not_applicable`), `is_seed`,
`description`. 15 labelled drivers are path endpoints; the other 7 are unlabelled
intermediates.

## Enrichment outputs (`data/enriched/`)
- `string_interactions.csv` (4,127) / `string_physical_interactions.csv` (4,290):
  `gene_a, gene_b, string_id_a, string_id_b, ncbi_taxon_id` (9606),
  `combined_score` (raw STRING float 0–1), `combined_score_1000` (int),
  channel scores `score_neighborhood/fusion/cooccurrence/coexpression/experimental/database/textmining`
  (float or empty), `network_type`, `source`, `endpoint` (retrieval endpoint),
  `retrieved_at`. Undirected pairs; no causal semantics.
- `proteins.csv` (279): `gene_symbol, string_id, is_seed, discovered_round`
  (0=seed, 1=STRING expansion), `node_origin` (`seed` / `string_expansion`).
- `intermediate_proteins.csv` (257, derived): non-seed proteins with
  `n_functional/n_physical_interactions`, `n_seed_partners`, `seed_partners`,
  `max_combined_score_1000`.
- `gene_metadata.csv` (277): MyGene record per requested symbol —
  `matched_symbol, entrez_id, ensembl_id, uniprot_id, gene_name, gene_type, summary,
  organism, source, query_used` (`symbol:`/`alias:`), `warnings, retrieved_at`.
  Missing genes are absent rows (see manifest `empty_items`), never fabricated.
- `reactome_pathways.csv` (4,657): `gene_symbol, entrez_id, reactome_id (R-HSA-*),
  pathway_name, species, pathway_url, source, mapping_method`
  (UniProt/ENSEMBL Content Service or symbol Analysis Service projection), `retrieved_at`.
- `enrichment_manifest.json`: per-source blocks (requests/success/failed/empty/retries/
  status codes/errors/timestamps) + `network_expansion_manifest.json` derived summary
  (endpoint-class counts: functional seed–seed 142, seed–intermediate 1,368,
  intermediate–intermediate 2,617; physical 82 / 1,231 / 2,977).

## Heterogeneous graph (`data/graph/`)
- `nodes.csv` / `graph_nodes.csv` (1,308): `node_id` (`GENE:<SYM>` / `PATHWAY:<STID>`),
  `node_type` (`cancer_gene`/`intermediate_protein`/`pathway`), `symbol`, identifiers,
  `gene_name/gene_type`, `cancer_role`, `label_source/confidence`, `is_seed`,
  `node_origin`, `discovered_round`, `string_id`, `cancer_type` (— always empty),
  `metadata_status`, pathway fields (`pathway_name/species/pathway_url`), `evidence_source`, `retrieved_at`.
- `edges.csv` / `graph_edges.csv` (13,074): `edge_id, source, target, relation, directed,
  direction` (`undirected` | `source_to_target`), `sign` (`unknown` for all current edges),
  `score_raw` (0–1 where applicable, empty for `member_of`), `score_1000`, `score_scale`,
  `evidence_channels` (JSON), `source_db, evidence_id, evidence_url, retrieved_at, mapping_method, notes`.
- `graph.json`: same tables as arrays. `graph.pt` / `heterogeneous_graph.pt`: torch dict
  `{node_index: {type: {node_id: idx}}, edge_index_dict: {"src|relation|dst": LongTensor[2,E]}}`.
- `graph_metadata.json`: counts, validation result, allowed types/relations, environment.
  `graph_validation.json`: recomputed checks (duplicates, invalid refs/scores, isolated
  nodes, components, unresolved mappings).

## Candidate paths (`data/candidate_paths/`, 8,686 final)
`candidate_paths.jsonl` per path: `path_id` (`CP_NNNNNN`), `nodes` (ordered node IDs),
`gene_symbols`, `edges` (per-hop summaries: `from,to,relations,edge_ids,primary_edge_id,
combined_score_1000,direction,sign,evidence_sources`), `source_gene, target_gene,
intermediate_proteins, pathways, pathway_names, pathway_coverage` (pathway → covering genes),
`edge_confidences`, `evidence_channels` (relation names per hop — note: not STRING channels),
`evidence_sources, evidence_database_ids` (graph edge IDs), `relation_sequence,
directions, signs, path_length` (hops), `source/target_cancer_role`,
`cancer_context` (— always null), `evidence_completeness`, `direction_known_fraction`,
`min/mean_edge_score_1000`, `annotation_status/annotation_label/note` (generation-time;
authoritative labels live in the annotation files). `candidate_paths.csv` is the flattened
view. `path_evidence.jsonl`: per-path `hops[]` with full evidence-edge dicts and
`pathway_membership_evidence`. `path_generation_manifest.json`: parameters, counts,
rejection accounting, truncated sources.

## Annotations & derived dataset (`data/annotations/`, `data/dataset/`)
- `path_annotations.csv` (8,686): `path_id, label` (1/0), `validated_from_paper`
  (PMIDs `PMID:…;…` or `STRING;Reactome;NCBI Gene` source identifiers; non-empty for every
  labelled row — this is the training input).
- `path_label_sources.csv`: + `path_genes, source_type` (`paper_pmids` 309 /
  `database_source` 8,377), `n_papers, papers` (PMID: authors (year) title list).
- `path_source_validation.csv`: per-path verification — `n_pmids`, resolved counts,
  `paper_sentence_supported_edges`, `paper_edge_supporting_pmids` (JSON),
  graph/pathway/metadata coverage, `database_sources_verified`, `validation_method`.
- `paper_validation_detailed.csv` (309): per-edge PubMed sentence proof (`edge_proof` JSON:
  pmid, source title/abstract sentence, cancer-in-sentence flag, exact sentence),
  `all_edges_supported`, `verification_status`.
- `path_dataset.{jsonl,csv}` (derived, 8,686): metadata join of paths + labels + provenance
  (model features are built separately in memory; labels here are metadata, never inputs).
- `path_annotations_template.csv`: `label=unknown` template for all 8,686 paths.
- Backups (`*_backup_*.csv`, `uncertain_deep_dive.json`, `README_unknown_literature.md`):
  pre-simplification provenance; not training inputs.

## Results (`results/`)
- `metrics/path_evaluation.json`: test-split GNN metrics (accuracy, balanced accuracy,
  macro P/R/F1, per-class, ROC-AUC, PR-AUC, confusion matrix), majority + logistic-regression
  baselines, ablations, split sizes, gene-overlap/leakage diagnostics. MCC is derived in
  `evaluation_results.json` from the stored confusion matrices.
- `metrics/multi_seed_ablation.json`: multi-seed runs (see EXPERIMENTS.md for which snapshot).
- `predictions/path_predictions.csv` (1,366 test paths): `path_id, predicted_label,
  positive_probability` (sigmoid), `path_score` (logit of probability),
  `uncertainty_mc_dropout_std` (uncalibrated), true `label`, `path` (genes joined by `>`),
  `supporting_evidence_ids` (graph edge IDs).
- `evaluation_results.json`, `evaluation_report.md`, `ablation_results.csv`,
  `gene_ranking.csv` (endpoint gene × role aggregates), `path_ranking.csv` (test paths by
  probability) — derived exports (section 8).
- `reports/gene_discovery_report.{json,csv}` + `biological_interpretations.md` (section 9).
- `models/best_path_gnn.pt`: checkpoint (state_dict, model_config, full config, versions, timestamp).
- `training_history.csv`: per-epoch train/validation loss.
