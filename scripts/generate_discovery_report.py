#!/usr/bin/env python
"""Generate the biological interpretation deliverables (task section 9).

Reads test-split predictions (results/predictions/path_predictions.csv) and
candidate-path metadata, then writes:
  results/reports/gene_discovery_report.json
  results/reports/gene_discovery_report.csv   (gene ranking + top paths)
  results/reports/biological_interpretations.md

All reported fields come from stored records; undirected STRING associations
are reported as associations only (see src/evaluation/interpretation.py).
"""
import csv, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve, utc_now, write_json
from src.evaluation.interpretation import build_gene_ranking, build_path_ranking, render_markdown_report


def main():
    preds = list(csv.DictReader(open(resolve("results/predictions/path_predictions.csv"))))
    paths = {}
    for line in open(resolve("data/candidate_paths/candidate_paths.jsonl")):
        p = json.loads(line)
        paths[p["path_id"]] = {
            "path_genes": "->".join(p.get("gene_symbols", [])),
            "source_gene": p.get("source_gene", ""), "target_gene": p.get("target_gene", ""),
            "intermediate_proteins": ";".join(p.get("intermediate_proteins", [])),
            "pathway_names": ";".join(p.get("pathway_names", [])),
            "relation_sequence": ";".join("/".join(map(str, r)) if isinstance(r, list) else str(r) for r in p.get("relation_sequence", [])),
            "evidence_sources": ";".join(p.get("evidence_sources", [])),
        }
    gene_ranking = build_gene_ranking(preds, paths)
    path_ranking = build_path_ranking(preds, paths)
    scope = ("Test-split model predictions only (results/predictions/path_predictions.csv, "
             f"{len(preds)} paths). Scores are model probabilities for candidate paths, not biological evidence.")
    report = {
        "generated_at": utc_now(), "scope": scope,
        "n_predictions": len(preds),
        "gene_ranking": gene_ranking,
        "top_paths": path_ranking[:100],
        "interpretation_notes": [
            "STRING associations are undirected; no activation/inhibition/causation is claimed.",
            "Reactome pathways are context (membership), not proof of operation in that pathway.",
            "Gene scores aggregate incident path probabilities by endpoint role; they are not independent driver evidence.",
        ],
    }
    out_dir = resolve("results/reports"); out_dir.mkdir(parents=True, exist_ok=True)
    write_json(out_dir / "gene_discovery_report.json", report)
    with open(out_dir / "gene_discovery_report.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["section", "rank", "gene_or_path", "score", "details"])
        w.writeheader()
        for r in gene_ranking:
            w.writerow({"section": "gene_" + r["endpoint_role"], "rank": r["rank"], "gene_or_path": r["gene"],
                        "score": round(r["mean_positive_probability"], 6),
                        "details": f"n_paths={r['n_paths']};max={r['max_positive_probability']:.4f};top={r['top_path_ids']}"})
        for r in path_ranking[:100]:
            w.writerow({"section": "path", "rank": r["rank"], "gene_or_path": r["path_genes"],
                        "score": round(r["positive_probability"], 6),
                        "details": f"pathways={r['pathway_names']};relations={r['relation_sequence']};evidence={r['supporting_evidence_ids']}"})
    (out_dir / "biological_interpretations.md").write_text(
        render_markdown_report(gene_ranking, path_ranking, scope_note=scope, generated_at=report["generated_at"]))
    print(f"genes ranked: {len(gene_ranking)}; paths ranked: {len(path_ranking)}")
    print("wrote results/reports/gene_discovery_report.{json,csv} and biological_interpretations.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
