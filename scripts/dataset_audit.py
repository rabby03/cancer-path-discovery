#!/usr/bin/env python
"""Dataset validation and annotation audit (Prompt 1).

Reads existing candidate paths, graph tables and annotation/provenance files
(read-only) and writes reports/dataset_audit.json, reports/dataset_audit.md,
reports/path_length_statistics.csv, reports/endpoint_statistics.csv,
reports/evidence_statistics.csv and reports/annotation_quality.csv.
Nothing is relabelled; label 0 means "no established cancer-association
evidence", never proof of biological unrelatedness.
"""
import csv, json, sys
from collections import Counter, defaultdict
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve, utc_now, write_json
from src.dataset.audit import annotation_tier, audit_paths, distribution_stats


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    paths = [json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl"))]
    nodes = read_csv(resolve("data/graph/nodes.csv"))
    edges = read_csv(resolve("data/graph/edges.csv"))
    ann = {r["path_id"]: r for r in read_csv(resolve("data/annotations/path_annotations.csv"))}
    src = {r["path_id"]: r for r in read_csv(resolve("data/annotations/path_label_sources.csv"))}
    srcval = {r["path_id"]: r for r in read_csv(resolve("data/annotations/path_source_validation.csv"))}
    detailed = {r["path_id"]: r for r in read_csv(resolve("data/annotations/paper_validation_detailed.csv"))}
    gen_manifest = json.loads((resolve("data/candidate_paths/path_generation_manifest.json")).read_text())

    issues, path_summary = audit_paths(paths, {r["node_id"] for r in nodes}, {r["edge_id"] for r in edges}, ann)
    dist = distribution_stats(paths, ann)

    # annotation quality per path
    quality = []
    tier_counts = Counter()
    for p in paths:
        pid = p["path_id"]; a = ann.get(pid, {}); s = src.get(pid, {}); sv = srcval.get(pid, {}); d = detailed.get(pid, {})
        tier = annotation_tier(pid, a, s); tier_counts[(tier, a.get("label", ""))] += 1
        complete_edges = d.get("all_edges_supported", "") if d else ""
        if not d and sv.get("n_pmids") not in ("", "0", None):
            complete_edges = sv.get("paper_sentence_supported_edges", "")
        quality.append({
            "path_id": pid, "label": a.get("label", ""), "annotation_tier": tier,
            "source_type": s.get("source_type", ""),
            "validated_from_paper": a.get("validated_from_paper", ""),
            "n_pmids": sv.get("n_pmids", ""), "pmids_resolved": sv.get("n_pmids_resolved_in_pubmed", ""),
            "paper_sentence_supported_edges_source_validation": sv.get("paper_sentence_supported_edges", ""),
            "all_edges_supported_detailed": complete_edges,
            "complete_path_literature_support_recorded": "not_recorded",
            "database_sources_verified": sv.get("database_sources_verified", ""),
            "validation_issues": ";".join(issues.get(pid, [])),
        })

    # original (5,250) vs final (8,686) collection differences
    orig_by_len = {int(k): v for k, v in gen_manifest.get("paths_by_length", {}).items()}
    final_by_len = Counter(p["path_length"] for p in paths)
    collected = [p for p in paths if int(p["path_id"].split("_")[1]) >= 5251]
    race = {
        "initial_generation_total": gen_manifest.get("total_paths"),
        "initial_by_length_hops": orig_by_len,
        "final_by_length_hops": {str(k): v for k, v in sorted(final_by_len.items())},
        "collected_negatives_n": len(collected),
        "collected_negatives_by_length": {str(k): v for k, v in sorted(Counter(p["path_length"] for p in collected).items())},
        "collected_negatives_labels": dict(Counter(ann[p["path_id"]]["label"] for p in collected if p["path_id"] in ann)),
    }

    # evidence-source combinations by label (per-hop evidence_sources flattened per path)
    ev_combo = Counter()
    for p in paths:
        combo = tuple(sorted({s for hop in p.get("edges", []) for s in hop.get("evidence_sources", [])}))
        ev_combo[(combo, ann.get(p["path_id"], {}).get("label", ""))] += 1

    audit = {
        "generated_at": utc_now(),
        "provenance": "scripts/dataset_audit.py over existing data/candidate_paths, data/graph and data/annotations files (read-only).",
        "path_validation": path_summary,
        "distributions": dist,
        "annotation_tiers_by_label": {f"{k[0]}|{k[1]}": v for k, v in tier_counts.items()},
        "evidence_source_combinations_by_label": {f"{'+'.join(k[0])}|{k[1]}": v for k, v in ev_combo.most_common(30)},
        "original_vs_final_collection": race,
        "label_interpretation": {
            "1": "cancer-associated evidence (paper/source-verified)",
            "0": "no established cancer-association evidence (NOT proof of biological unrelatedness)",
            "complete_path_literature_support": "not separately recorded; literature support is recorded at edge level for PMID-backed paths",
        },
        "n_paths_passing_all_checks": len(paths) - path_summary["n_paths_with_issues"],
    }
    out = resolve("reports"); out.mkdir(parents=True, exist_ok=True)
    write_json(out / "dataset_audit.json", audit)
    with open(out / "annotation_quality.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(quality[0])); w.writeheader(); w.writerows(quality)
    with open(out / "path_length_statistics.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["hop_count", "label", "n_paths"])
        for k in sorted(dist["by_hop_count_label"], key=lambda x: (int(x.split("|")[0]), x)):
            hop, lab = k.split("|"); w.writerow([hop, lab, dist["by_hop_count_label"][k]])
    pair_rows = Counter()
    for p in paths:
        pair_rows[(p["source_gene"], p["target_gene"], ann.get(p["path_id"], {}).get("label", ""))] += 1
    with open(out / "endpoint_statistics.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["source_gene", "target_gene", "label", "n_paths"])
        for (s, t, lab), n in sorted(pair_rows.items()):
            w.writerow([s, t, lab, n])
    with open(out / "evidence_statistics.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["evidence_source_combination", "label", "n_paths"])
        for (combo, lab), n in ev_combo.most_common():
            w.writerow(["+".join(combo), lab, n])

    md = [
        "# Dataset audit (Prompt 1)", "",
        f"Generated {audit['generated_at']} by `scripts/dataset_audit.py` (read-only over existing files).", "",
        f"- Paths checked: {path_summary['n_paths']}; passing all checks: **{audit['n_paths_passing_all_checks']}**; with issues: {path_summary['n_paths_with_issues']}",
        f"- Issue counts: {path_summary['issue_counts'] or 'none'}",
        f"- Duplicate node sequences: {path_summary['duplicate_node_sequences']}",
        "", "## Label distributions", "",
        f"- By hop count × label: `{dist['by_hop_count_label']}`",
        f"- Unique endpoint pairs: {dist['n_endpoint_pairs']}; unique intermediates: {dist['n_unique_intermediates']}",
        f"- Top intermediates: `{dist['intermediate_frequency_top30']}`",
        f"- Mean edge score (STRING 0–1000) by label: `{dist['mean_edge_score_by_label']}`",
        f"- Reactome pathways per path by label: `{dist['n_pathways_by_label']}`",
        "", "## Annotation tiers (how labels were produced)",
    ]
    for k, v in sorted(audit["annotation_tiers_by_label"].items()):
        md.append(f"- `{k}`: {v}")
    md += [
        "", "## Original vs final collection",
        f"- Initial generation: {race['initial_generation_total']} paths, by hops {orig_by_len}",
        f"- Final dataset by hops: {race['final_by_length_hops']}",
        f"- Collected negatives: {race['collected_negatives_n']} paths, by hops {race['collected_negatives_by_length']}, labels {race['collected_negatives_labels']}",
        "", "## Interpretation",
        "- Label 1 = cancer-associated evidence recorded for the path. Label 0 = no established cancer-association evidence in the recorded sources; it is **not** proof that a pathway is biologically unrelated to cancer.",
        "- Literature support for PMID-backed paths is recorded at **edge level** (`paper_validation_detailed.csv`: every edge of all 309 paths has a supporting abstract sentence/title). Complete-path literature support (one publication supporting the whole path in a cancer context) is **not separately recorded** and is not inferred here.",
        "- Database-backed paths (8,377) have STRING/Reactome/NCBI Gene provenance, not per-path literature verification.",
        "- Circularity: STRING/Reactome/NCBI evidence used for annotation overlaps evidence classes used as model inputs (see `reports/research_readiness.md`).",
        "", "Full machine-readable audit: `reports/dataset_audit.json`; per-path quality: `reports/annotation_quality.csv`.", "",
    ]
    (out / "dataset_audit.md").write_text("\n".join(md))
    print(f"paths={len(paths)} passing={audit['n_paths_passing_all_checks']} with_issues={path_summary['n_paths_with_issues']}")
    print("issues:", path_summary["issue_counts"])
    print("wrote reports/dataset_audit.{json,md}, path_length_statistics.csv, endpoint_statistics.csv, evidence_statistics.csv, annotation_quality.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
