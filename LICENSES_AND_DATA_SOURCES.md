# Data sources, endpoints and licensing (verify current terms before redistribution)

| Source | Endpoints used | Notes |
|---|---|---|
| STRING v12-series (https://string-db.org) | `https://string-db.org/api/json/interaction_partners`, `.../network` | CC BY 4.0 (verified 2026-12-11 against the `license` field in https://string-db.org homepage metadata: "Creative Commons Attribution 4.0 International", https://creativecommons.org/licenses/by/4.0/) — cite STRING (Szklarczyk et al.) and include attribution when redistributing. Scores: floats 0–1 (×1000 = threshold scale). Association confidence only. |
| MyGene.info (https://mygene.info) | `https://mygene.info/v3/query` | Aggregates sources (NCBI Entrez, Ensembl, UniProt…), each with its own terms; check https://docs.mygene.info. |
| Reactome (https://reactome.org) | Content Service `/ContentService/data/mapping/{resource}/{id}/pathways`; Analysis Service `/AnalysisService/identifiers/projection` | **Data: CC0** (Creative Commons Public Domain Dedication) — verified 2026-12-11 against the Reactome License Agreement, §1(c) "Data", at https://reactome.org/license ("All data in the Reactome database and files derived from that data are licensed under CC0 … Attribution is encouraged but not required"). This corrects an earlier note here that Reactome data was CC BY 4.0. Note §1(a)–(b) differ by content type: pathway illustrations/icons/art/branding are CC BY 4.0 and Reactome software is Apache-2.0 (with exceptions) — only the database data used here is CC0. Cite Reactome as good practice. |
| Seed gene roles | `data/seed_cancer_genes.csv` | Supplied by the project specification; `label_source=user_supplied_seed_list`, not experimentally generated. |

No restricted or licensed datasets (e.g. COSMIC, controlled-access TCGA) are downloaded or included. API versions and retrieval timestamps are
recorded in the enrichment manifest and in each record (`retrieved_at`). Records retrieved in the live enrichment run of 2026-12-11 are
covered by the terms above; re-check https://reactome.org/license and https://string-db.org before any redistribution, as terms can change.
Software: MIT-style, no warranty. Predictions are research hypotheses, not clinical or causal claims.
