# Prompt 8 — Substantive scientific changes to the manuscript

Manuscript: `submission/elsevier/main.tex` (Elsevier CAS single-column, compiles to 12 pages).
All changes use actual repository results; no metric or publication was invented.

## Title / front matter
- Title changed to the proposed: “Evidence-Traced Annotation and Relation-Aware Graph Learning of Candidate Cancer-Associated Molecular Paths”; short title updated accordingly.
- Abstract rewritten: final balanced-dataset numbers, five-seed results, corrected baselines context, calibration pointer, and explicit constraints (cancer-associated evidence ≠ causation; absence of evidence ≠ irrelevance; edge-level vs complete-path support distinguished; independent-validation *protocol* established — no numeric independent-validation claim until its run completes).
- Highlights retained (4 bullets, ≤85 chars; wording unchanged where accurate).
- Keywords unchanged.

## Structure & scientific strengthening
- **New Related Work section** covering network medicine, PPI networks, cancer driver analysis, pathway analysis, heterogeneous graph learning/GNNs in biology, and literature-based evidence extraction, citing verified references (STRING 2021, Reactome 2022, Hallmarks 2011, Vogelstein 2013, Bailey 2018 TCGA driver characterization, Sanchez-Vega 2018, TCGA breast portraits 2012, network medicine 2011, GCN/GAT/R-GCN/MPNN, GNN review 2020). Total bibliography: 13 entries, all BibTeX-clean.
- **Introduction constraints strengthened**: STRING functional ≠ physical/causal; Reactome = context not proof; undirected edges cannot establish direction; label 0 ≠ biological irrelevance; edge vs complete-path support distinguished.
- **Dataset characterization (new Fig. 2 + text)**: hop×label distribution (hop-4 = 100% collected negatives), intermediate frequencies, STRING/Reactome separation by label — quantifying selection bias and circularity instead of hiding them.
- **Model performance (new Fig. 3)**: ROC, precision–recall, confusion matrix from stored test predictions.
- **Ablations & robustness (new Fig. 4)**: single-run ablations + five-seed full vs no-gene-metadata results.
- **Corrected baselines (major revision point)**: majority row clarified (train-prevalence classifier 0.338 vs oracle test proportion 0.663); new five-seed flat baselines reported honestly — random forest 0.941 ± 0.002, gradient boosting 0.940, MLP 0.938 ± 0.003 vs Path GNN 0.932 ± 0.004 — and the GNN repositioned as a competitive structured model, not an accuracy breakthrough. Calibration reported (ECE 0.021, Brier 0.044).
- **Case studies (new Fig. 5 + text)**: three PMID-backed paths with per-edge sentence proof; explicitly no complete-path-in-context claim.
- **Independent validation subsection**: protocol only (stratified database-backed test sample, fresh per-edge PubMed searches, three-way 1/0/U decisions, single automated pass/no second reviewer limitation). Numeric results are inserted only when the sampled run completes (marked with an internal TODO comment in the source; no values are claimed in the text).
- **Limitations expanded**: single-run ablations, single-pass independent validation, hop/Reactome distribution biases (via Fig. 2 discussion), transductive graph statistics (repository audit; manuscript limitations cross-reference the audit findings).
- **Data availability / CRediT / declarations**: finalized standard statements; author identity and repository DOI remain author-supplied placeholders (see `submission/elsevier/README_SUBMISSION.md`).

## Figures / supplementary
- Fig. 1 pipeline (existing separate PDF), Fig. 2 dataset, Fig. 3 performance, Fig. 4 ablation/seeds, Fig. 5 case studies — all vector PDFs in `submission/elsevier/figs/`, referenced in text.
- Supplementary updated: S1–S4 (labels/sources, source validation, detailed PMID evidence, candidate paths) + S5 generation statistics, S6 configuration, S7 five-seed results, S8 flat baselines, plus `Independent_validation_protocol.md`.

## Explicitly not claimed
- Independent-validation performance is reported only at the sampled, decided-case level above (no complete-path-in-context claim).
- No complete-path causal/cancer-type claims; no pan-cancer claim per path.
- No exhaustive enumeration claim (50/pair cap saturation stated).
- No DOI (minted only via an actual Zenodo release).
