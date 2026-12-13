#!/usr/bin/env python
"""Export the path-level dataset files (task section 6) from existing outputs.

Joins candidate_paths.jsonl + path_annotations.csv + path_label_sources.csv
into data/dataset/path_dataset.{jsonl,csv} (metadata + label + provenance;
model features are built in memory by src/dataset/path_dataset.py and labels
are never used as model inputs) and data/dataset/annotation_manifest.json.
Also regenerates data/annotations/path_annotations_template.csv (all paths,
label=unknown) via src.dataset.annotations.write_template.
No source dataset is modified.
"""
import csv, json, sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve, utc_now, write_json
from src.dataset.annotations import write_template


def main():
    ann = {r["path_id"]: r for r in csv.DictReader(open(resolve("data/annotations/path_annotations.csv")))}
    src = {r["path_id"]: r for r in csv.DictReader(open(resolve("data/annotations/path_label_sources.csv")))}
    rows = []
    for line in open(resolve("data/candidate_paths/candidate_paths.jsonl")):
        p = json.loads(line)
        a = ann.get(p["path_id"], {})
        s = src.get(p["path_id"], {})
        rows.append({
            "path_id": p["path_id"],
            "label": a.get("label", ""),
            "validated_from_paper": a.get("validated_from_paper", ""),
            "source_type": s.get("source_type", ""),
            "n_papers": s.get("n_papers", ""),
            "source_gene": p.get("source_gene", ""),
            "target_gene": p.get("target_gene", ""),
            "gene_symbols": "->".join(p.get("gene_symbols", [])),
            "nodes": ";".join(p.get("nodes", [])),
            "intermediate_proteins": ";".join(p.get("intermediate_proteins", [])),
            "path_length": p.get("path_length", ""),
            "relations": ";".join("/".join(map(str, r)) if isinstance(r, list) else str(r) for r in p.get("relation_sequence", [])),
            "edge_confidences": ";".join(str(x) for x in p.get("edge_confidences", [])),
            "mean_edge_score_1000": p.get("mean_edge_score_1000", ""),
            "min_edge_score_1000": p.get("min_edge_score_1000", ""),
            "directions": ";".join(p.get("directions", [])),
            "signs": ";".join(p.get("signs", [])),
            "pathways": ";".join(p.get("pathways", [])),
            "pathway_names": ";".join(p.get("pathway_names", [])),
            "evidence_sources": ";".join(p.get("evidence_sources", [])),
            "evidence_database_ids": ";".join(p.get("evidence_database_ids", [])),
        })
    out_dir = resolve("data/dataset"); out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "path_dataset.jsonl", "w") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")
    with open(out_dir / "path_dataset.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    manifest = {
        "generated_at": utc_now(),
        "provenance": ("Joined from data/candidate_paths/candidate_paths.jsonl, "
                       "data/annotations/path_annotations.csv and path_label_sources.csv by "
                       "scripts/export_path_dataset.py; no new labels were created."),
        "n_paths": len(rows),
        "label_counts": dict(Counter(r["label"] for r in rows)),
        "source_type_counts": dict(Counter(r["source_type"] for r in rows)),
        "label_definitions": {
            "1": "evidence-supported cancer-driving path (paper/source-verified)",
            "0": "not-cancerous-evidence path",
            "unknown": "insufficient evidence (excluded from supervised training; never treated as 0)",
        },
        "files": ["path_dataset.jsonl", "path_dataset.csv"],
        "template": "../annotations/path_annotations_template.csv",
        "leakage_note": ("Label and provenance columns in this export are metadata only; model features are "
                         "constructed by src/dataset/path_dataset.py without label access (tested)."),
        "resources_note": ("No COSMIC Cancer Gene Census, OncoKB, IntOGen or CIViC data are integrated in the "
                           "current dataset (licensing/access); endpoint driver roles come from the supplied seed list. "
                           "See data/SOURCES.md."),
    }
    write_json(out_dir / "annotation_manifest.json", manifest)
    write_template(resolve("data/annotations/path_annotations_template.csv"), [r["path_id"] for r in rows])
    print(f"path_dataset: {len(rows)} rows -> data/dataset/path_dataset.{{jsonl,csv}}")
    print("labels:", manifest["label_counts"], "source types:", manifest["source_type_counts"])
    print("regenerated data/annotations/path_annotations_template.csv (label=unknown template)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
