# Biological interpretation analysis

Generated 2026-12-13T03:37:27+00:00 by `scripts/biological_analysis.py` from stored records.
Model confidence and evidence strength are reported separately and are not combined into a single score.
STRING associations are undirected: edges below are associations with evidence, not activation/inhibition/causation.

## Intermediate proteins

- Unique intermediates: 232; most frequent overall: CTNNB1 (619), STAT3 (581), SIRT1 (497), PARP1 (472), GSK3B (447), PIK3CD (405), HSP90AA1 (397), CASP3 (381), SRC (343), HSP90AB1 (333).
- Shared across the most source genes: SIRT1 (14 sources), HSP90AA1 (14 sources), MDM2 (14 sources), SMARCA4 (14 sources), PCNA (14 sources).
- Intermediates appearing in PMID-backed (fully edge-supported) paths: PCNA (44), MTOR (31), PARP1 (26), MLH1 (24), PTK2 (16).

Full table: `results/reports/intermediate_frequency_by_label.csv`.

## Reactome pathway enrichment (positive vs negative paths)

Fisher exact test (greater), Benjamini-Hochberg correction over 422 tested pathways (≥10 paths). Full table: `results/reports/pathway_enrichment.csv`. Top enriched:

| Pathway | ID | Pos. paths | Neg. paths | q (BH) |
|---|---|---|---|---|
| RAF/MAP kinase cascade | PATHWAY:R-HSA-5673001 | 1208 | 0 | 0 |
| PI5P, PP2A and IER3 Regulate PI3K/AKT Signaling | PATHWAY:R-HSA-6811558 | 975 | 0 | 1.02e-318 |
| Signaling by ERBB2 KD Mutants | PATHWAY:R-HSA-9664565 | 944 | 0 | 8.86e-308 |
| PIP3 activates AKT signaling | PATHWAY:R-HSA-1257604 | 976 | 5 | 9.47e-308 |
| Signaling by ERBB2 ECD mutants | PATHWAY:R-HSA-9665348 | 932 | 0 | 1.02e-303 |
| Signaling by moderate kinase activity BRAF mutants | PATHWAY:R-HSA-6802946 | 835 | 0 | 1.16e-269 |
| Paradoxical activation of RAF signaling by kinase inactive BRAF | PATHWAY:R-HSA-6802955 | 835 | 0 | 1.16e-269 |
| Signaling downstream of RAS mutants | PATHWAY:R-HSA-9649948 | 835 | 0 | 1.16e-269 |
| Downstream signal transduction | PATHWAY:R-HSA-186763 | 902 | 13 | 6.24e-268 |
| MAP2K and MAPK activation | PATHWAY:R-HSA-5674135 | 828 | 0 | 2.01e-267 |
| Signaling by high-kinase activity BRAF mutants | PATHWAY:R-HSA-6802948 | 828 | 0 | 2.01e-267 |
| Signaling by BRAF and RAF1 fusions | PATHWAY:R-HSA-6802952 | 828 | 0 | 2.01e-267 |
| Signaling by RAF1 mutants | PATHWAY:R-HSA-9656223 | 828 | 0 | 2.01e-267 |
| Constitutive Signaling by Aberrant PI3K in Cancer | PATHWAY:R-HSA-2219530 | 819 | 0 | 2.58e-264 |
| Constitutive Signaling by Ligand-Responsive EGFR Cancer Variants | PATHWAY:R-HSA-1236382 | 760 | 0 | 6.48e-244 |

## Case studies (PMID-backed, per-edge literature proof)

### CP_003553: EGFR -> STUB1 -> MYC

- Model prediction (test split): positive probability 0.451
- Reactome context: Downregulation of ERBB2 signaling
- Edge GENE:EGFR–GENE:STUB1 (physical_interaction/protein_association, STRING score 999): PMID:33775711 — “While EGFR phosphorylation was decreased by brigatinib, vorinostat reduced total EGFR-3M (L858R/T790M/C797S) proteins through STUB1-mediated ubiquitination and degradation.”
- Edge GENE:STUB1–GENE:MYC (physical_interaction/protein_association, STRING score 973): PMID:41257424 — “Recent evidence suggests that STUB1 (CHIP) is implicated in various cancer types, influencing tumorigenesis by regulating the degradation of oncogenic and tumor suppressor proteins, viz., c-Myc, PTEN, p53 etc.”
- Note: per-edge literature support does not by itself prove the complete path operates as a mechanism in any specific cancer type; no cancer-type context is recorded for this path.

### CP_004052: ERBB2 -> PTK2 -> PTEN

- Model prediction (test split): positive probability 0.652
- Reactome context: RAF/MAP kinase cascade
- Edge GENE:ERBB2–GENE:PTK2 (physical_interaction/protein_association, STRING score 998): PMID:27251275 — “In addition to ERBB2, other amplicon-associated highly phosphorylated kinases were identified, including CDK12, PAK1, PTK2, RIPK2 and TLK2.”
- Edge GENE:PTK2–GENE:PTEN (physical_interaction/protein_association, STRING score 999): PMID:38497492 — “Here, we examine current knowledge of the mechanisms and functions of autophagy in highly plastic and aggressive melanoma as a model disease of human malignancy, while highlighting emerging dimensions indicating that autophagy is at play beyond its classical f”
- Note: per-edge literature support does not by itself prove the complete path operates as a mechanism in any specific cancer type; no cancer-type context is recorded for this path.

### CP_004953: PIK3CA -> PTK2 -> PTEN

- Model prediction (test split): positive probability 0.983
- Reactome context: Synthesis of PIPs at the plasma membrane; Downstream TCR signaling; VEGFA-VEGFR2 Pathway; RAF/MAP kinase cascade; Extra-nuclear estrogen signaling
- Edge GENE:PIK3CA–GENE:PTK2 (physical_interaction/protein_association, STRING score 994): PMID:43115603 — “Network pharmacology analysis revealed 72 overlapping breast cancer-associated targets, and PPI analysis highlighted five major hub proteins: SRC, PIK3CA, EGFR, PIK3R1, and PTK2.”
- Edge GENE:PTK2–GENE:PTEN (physical_interaction/protein_association, STRING score 999): PMID:38497492 — “Here, we examine current knowledge of the mechanisms and functions of autophagy in highly plastic and aggressive melanoma as a model disease of human malignancy, while highlighting emerging dimensions indicating that autophagy is at play beyond its classical f”
- Note: per-edge literature support does not by itself prove the complete path operates as a mechanism in any specific cancer type; no cancer-type context is recorded for this path.

## Cancer context

No per-path cancer-type annotation exists in the current dataset (`cancer_context` is null for all paths), so no pan-cancer or cancer-type-specific claim is made for individual paths. Pathway names above may indicate cancer-relevant processes but are context, not case-level evidence.
