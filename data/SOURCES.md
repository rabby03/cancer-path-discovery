# Data provenance and limitations

`seed_cancer_genes.csv` contains a small set of established cancer genes with broad
oncogene/tumor-suppressor role labels, intended only as starter/reference labels.
The labels are not patient-derived observations and are not sufficient for model
validation. For rigorous work, obtain the current Cancer Gene Census/IntOGen
downloads and preserve their release, license, and evidence fields.

`seed_interactions.csv` is a small, manually curated illustrative pathway-edge
starter set based on well-known pathway/regulatory relationships. It is NOT a
complete experimentally verified interactome and should not be treated as a
benchmark. `provenance_note` is a pathway-level description, not a per-edge
primary-paper citation. The enrichment script downloads current interaction and
pathway evidence from public services to replace/augment this starter data.

Recommended primary sources:
- cBioPortal datasets/API: https://docs.cbioportal.org/downloads/
- NCI Genomic Data Commons API: https://gdc.cancer.gov/developers/gdc-application-programming-interface-api
- STRING API: https://string-db.org/help/api/
- Reactome Content Service: https://reactome.org/ContentService/
- COSMIC Cancer Gene Census: https://cancer.sanger.ac.uk/census (registration/licensing may apply)
- IntOGen: https://www.intogen.org/

The included seed files are deliberately small so the project runs without a
large download. The project is a research scaffold, not a clinically validated
diagnostic or a causal inference system.
