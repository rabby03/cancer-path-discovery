# Release notes

## v1.0.0 — 2026-12-13 (pre-release packaging; Zenodo DOI to be minted on GitHub release)

### Highlights
- Live enrichment from STRING (functional + physical), Reactome and MyGene.info/NCBI Gene with caching, retries and per-source manifests.
- Heterogeneous graph: 1,308 nodes / 13,074 edges; validated (0 invalid refs/duplicates).
- 8,686 candidate paths with evidence-traced labels (309 PMID-backed, 309/309 fully edge-supported).
- Relation-aware Path GNN: single-seed test balanced accuracy 0.939; five-seed 0.932 ± 0.004 (65-epoch cap, fixed split).
- Corrected flat-feature baselines (5 seeds): random forest 0.941 ± 0.002, gradient boosting 0.940, MLP 0.938 ± 0.003, logistic regression 0.926 — flat features capture most signal.
- Calibration audit: ECE 0.021, Brier 0.044 for stored GNN test probabilities.
- Dataset audit (Prompt 1): all 8,686 paths pass structural validation; hop/Reactome distribution biases quantified.
- Independent literature-validation protocol + sampled test set (Prompt 3); biological interpretation reports (Prompt 6); manuscript figures (Prompt 7).
- Elsevier CAS manuscript package for Computers in Biology and Medicine under `submission/elsevier/` (author identity + repository DOI to be inserted by the authors).

### Known limitations
- Label–feature circularity (labels derived from STRING/Reactome/NCBI evidence also used as inputs).
- Source-gene-grouped split only; strict gene-disjoint splits collapse to one component on this dense graph.
- Trained-model probabilities are not calibrated by construction (post-hoc ECE is low on the test split); MC-dropout std is uncalibrated.
- No COSMIC/OncoKB/IntOGen/TCGA integration (licensing/access).

### Tests
`python -m pytest -q` → 43 passed, 1 skipped (live test requires `--live` and internet).
