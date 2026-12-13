# Path Annotation Guide

Candidate paths in `data/candidate_paths/candidate_paths.jsonl` are **hypotheses**. Labels are
verified from papers and sources — every labelled row in `data/annotations/path_annotations.csv`
carries the PMID(s) or database source(s) in `validated_from_paper` from which it was verified.

## Workflow
1. `python prepare_path_annotations.py` → `data/annotations/path_annotations_template.csv`
   (every candidate path listed with `label=unknown`).
2. Copy the template to `data/annotations/path_annotations.csv` (the file training reads).
3. Verify each path using `data/candidate_paths/path_evidence.jsonl` plus the literature/databases below.
4. Fill the fields. Leave `label=unknown` for anything unresolved.
5. `python validate_dataset.py` checks the file.

Verification evidence: `data/annotations/path_source_validation.csv` (all 8,686 paths: database
sources verified, edges/pathways verified in graph) and
`data/annotations/paper_validation_detailed.csv` (detailed paper checks for the 309 PMID-backed paths).

## Label states
| value | meaning |
|---|---|
| `1` | Paper/source evidence supports a cancer-driving mechanism for this path in the stated context. |
| `0` | Paper/source evidence explicitly does **not** support the mechanism/context (e.g. a study testing and refuting it). |
| `unknown` (or blank) | Insufficient evidence / unresolved. **Excluded from supervised training. Never treat as 0.** |

Do **not** label a path `1` merely because it contains an oncogene or tumor suppressor.
Do **not** label a path `0` merely because you found no evidence. Absence of evidence = `unknown`.

## Fields (single validation column)
The annotation file has exactly 3 columns:

| Column | Meaning |
|---|---|
| `path_id` | Candidate path identifier (pre-filled by the template) |
| `label` | `1` (evidence supports), `0` (evidence refutes), or `unknown` (excluded from training) |
| `validated_from_paper` | **The only validation column.** For every labelled (0/1) row: the PMID(s) or source identifier(s) — `;`-separated, e.g. `PMID:12345;PMID:67890` or a database identifier — from which the label was verified |

Labelled rows (0/1) require a non-empty `validated_from_paper`. `unknown` rows leave it blank.

## Reading the evidence
* `protein_association` = STRING functional association — **undirected**, not necessarily physical, not causal.
* `physical_interaction` = STRING physical subnetwork.
* `regulates` = directional evidence from a supplied regulatory file; sign may still be `unknown`.
* Reactome pathways listed on a path are **context**, not proof the path operates in that pathway.
* Orientation (source→target) of an undirected path is alphabetical, not causal.

## Example row (illustrative format only; NOT a real annotation)
```
path_id,label,validated_from_paper
CP_000123,1,PMID:0000000
```

## Suggested external validation resources (use only legally accessible data)
TCGA, cBioPortal, DepMap, COSMIC (licensed - check terms), IntOGen.
