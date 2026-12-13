# Dataset audit (Prompt 1)

Generated 2026-12-13T03:33:56+00:00 by `scripts/dataset_audit.py` (read-only over existing files).

- Paths checked: 8686; passing all checks: **8686**; with issues: 0
- Issue counts: none
- Duplicate node sequences: 0

## Label distributions

- By hop count × label: `{'1|0': 50, '1|1': 20, '2|0': 438, '2|1': 1135, '3|0': 3431, '3|1': 3188, '4|0': 424}`
- Unique endpoint pairs: 105; unique intermediates: 232
- Top intermediates: `{'CTNNB1': 619, 'STAT3': 581, 'SIRT1': 497, 'PARP1': 472, 'GSK3B': 447, 'PIK3CD': 405, 'HSP90AA1': 397, 'CASP3': 381, 'SRC': 343, 'HSP90AB1': 333, 'PIK3R1': 294, 'RAF1': 287, 'AKT1': 274, 'AR': 273, 'PIK3CB': 271, 'MDM2': 269, 'PIK3CG': 256, 'MTOR': 247, 'SNAI1': 222, 'CDK4': 217, 'PTK2': 198, 'MAPK3': 180, 'HDAC2': 175, 'FOXO3': 172, 'SP1': 172, 'SMARCA4': 158, 'HDAC1': 152, 'CDK2': 147, 'CDH2': 146, 'PCNA': 145}`
- Mean edge score (STRING 0–1000) by label: `{'1': {'n': 4343, 'mean': 960.1508220124338, 'min': 702.0, 'max': 999.0}, '0': {'n': 4343, 'mean': 888.3760603269629, 'min': 701.0, 'max': 999.0}}`
- Reactome pathways per path by label: `{'1': {'n': 4343, 'mean': 15.938752014736357, 'min': 1, 'max': 107}, '0': {'n': 4343, 'mean': 1.8982270320055261, 'min': 0, 'max': 14}}`

## Annotation tiers (how labels were produced)
- `database_fulltext_deep_dive|0`: 197
- `database_fulltext_deep_dive|1`: 327
- `database_stage2_rule_collected_negative|0`: 3517
- `database_stage2_rule|0`: 629
- `database_stage2_rule|1`: 3707
- `literature_edge_supported_pmid|1`: 309

## Original vs final collection
- Initial generation: 5250 paths, by hops {2: 1586, 3: 3594, 1: 70}
- Final dataset by hops: {'1': 70, '2': 1573, '3': 6619, '4': 424}
- Collected negatives: 3517 paths, by hops {'3': 3093, '4': 424}, labels {'0': 3517}

## Interpretation
- Label 1 = cancer-associated evidence recorded for the path. Label 0 = no established cancer-association evidence in the recorded sources; it is **not** proof that a pathway is biologically unrelated to cancer.
- Literature support for PMID-backed paths is recorded at **edge level** (`paper_validation_detailed.csv`: every edge of all 309 paths has a supporting abstract sentence/title). Complete-path literature support (one publication supporting the whole path in a cancer context) is **not separately recorded** and is not inferred here.
- Database-backed paths (8,377) have STRING/Reactome/NCBI Gene provenance, not per-path literature verification.
- Circularity: STRING/Reactome/NCBI evidence used for annotation overlaps evidence classes used as model inputs (see `reports/research_readiness.md`).

Full machine-readable audit: `reports/dataset_audit.json`; per-path quality: `reports/annotation_quality.csv`.
