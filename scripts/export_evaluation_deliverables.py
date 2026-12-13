#!/usr/bin/env python
"""Export evaluation deliverables (task section 8) from existing results.

Derives, without retraining or inventing metrics:
  results/evaluation_results.json  (structured copy of path_evaluation.json
                                     + derived MCC values + multi-seed note)
  results/evaluation_report.md     (human-readable report)
  results/ablation_results.csv     (ablations from path_evaluation.json)
  results/gene_ranking.csv         (endpoint-gene aggregation of test predictions)
  results/path_ranking.csv         (test predictions ranked by probability)

Calibration metrics are NOT computed here (no calibration code exists in the
project yet); the report states this explicitly instead of fabricating values.
"""
import csv, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import resolve, utc_now, write_json
from src.evaluation.interpretation import build_gene_ranking, build_path_ranking


def mcc(cm):
    (tn, fp), (fn, tp) = cm["matrix"][0], cm["matrix"][1]
    den = ((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) ** 0.5
    return ((tp * tn - fp * fn) / den) if den else 0.0


def main():
    ev = json.loads((resolve("results/metrics/path_evaluation.json")).read_text())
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
    with open(resolve("results/gene_ranking.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(gene_ranking[0])); w.writeheader(); w.writerows(gene_ranking)
    with open(resolve("results/path_ranking.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["rank"] + [k for k in path_ranking[0] if k != "rank"]); w.writeheader(); w.writerows(path_ranking)

    ablations = ev.get("ablations") if isinstance(ev.get("ablations"), dict) else {}
    abl_rows = []
    for name, m in [("full_gnn", ev.get("gnn", {})), ("majority", ev.get("baseline_majority_class", {})),
                    ("logistic_regression", ev.get("baseline_path_feature_logreg", {}))] + sorted(ablations.items()):
        if not isinstance(m, dict) or "accuracy" not in m:
            continue
        abl_rows.append({"method": name, "accuracy": m.get("accuracy"), "balanced_accuracy": m.get("balanced_accuracy"),
                         "macro_precision": m.get("macro_precision"), "macro_recall": m.get("macro_recall"),
                         "macro_f1": m.get("macro_f1"), "roc_auc": m.get("roc_auc"), "pr_auc": m.get("pr_auc"),
                         "mcc_derived_from_confusion_matrix": round(mcc(m["confusion_matrix"]), 4) if m.get("confusion_matrix") else ""})
    with open(resolve("results/ablation_results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(abl_rows[0])); w.writeheader(); w.writerows(abl_rows)

    multi = json.loads((resolve("results/metrics/multi_seed_ablation.json")).read_text())
    out = {
        "exported_at": utc_now(),
        "provenance": ("Derived by scripts/export_evaluation_deliverables.py from "
                       "results/metrics/path_evaluation.json (single-seed, balanced 8,686-path dataset) "
                       "and results/predictions/path_predictions.csv (test split). No retraining was performed."),
        "evaluation_scope": ev.get("evaluation_scope"),
        "split_mode": "source_gene (grouped by source gene; targets/intermediates may appear in other splits)",
        "split_sizes": ev.get("split_sizes"),
        "gene_overlap_across_splits": ev.get("gene_overlap_across_splits"),
        "gnn": ev.get("gnn"), "baseline_majority_class": ev.get("baseline_majority_class"),
        "baseline_path_feature_logreg": ev.get("baseline_path_feature_logreg"),
        "ablations": ablations,
        "ablation_and_baseline_table": abl_rows,
        "mcc_note": "MCC values in ablation_and_baseline_table are derived arithmetically from the stored confusion matrices.",
        "calibration": "Not computed: the project has no calibration implementation (no ECE/Brier/reliability analysis in src/evaluation/metrics.py).",
        "ranking_files": ["gene_ranking.csv", "path_ranking.csv"],
        "ranking_scope": "Test-split predictions only (1,366 paths); scores are model probabilities, not biological evidence.",
        "multi_seed_existing_file": {
            "seeds": multi.get("seeds"), "epochs_per_run_cap": multi.get("epochs_per_run_cap"),
            "test_n": multi.get("test_n"),
            "note": ("Balanced-dataset multi-seed rerun (muti_seed.py, 65-epoch cap, fixed saved split, "
                     "test_n=1366), completed 2026-12-13. It supersedes the earlier superseded-snapshot "
                     "run (35-epoch cap, test_n=747); see EXPERIMENTS.md."),
            "summary_mean_std": multi.get("summary_mean_std"),
        },
        "caveat": ev.get("caveat"),
    }
    write_json(resolve("results/evaluation_results.json"), out)

    def fmt(m):
        return (f"accuracy {m['accuracy']:.3f} | balanced accuracy {m['balanced_accuracy']:.3f} | "
                f"macro-F1 {m['macro_f1']:.3f} | ROC-AUC {m['roc_auc']:.3f} | PR-AUC {m['pr_auc']:.3f}")
    lines = [
        "# Evaluation report", "",
        f"Exported: {out['exported_at']} from `results/metrics/path_evaluation.json` and test-split predictions (no retraining).", "",
        f"- Split: source-gene grouped, sizes {ev.get('split_sizes')} (test: 905 positive / 461 negative).",
        f"- Gene overlap across splits: {ev.get('gene_overlap_across_splits')}",
        f"- GNN (test): {fmt(ev['gnn'])}",
        f"- Majority baseline: {fmt(ev['baseline_majority_class'])}",
        f"- Logistic-regression baseline: {fmt(ev['baseline_path_feature_logreg'])}",
        "", "## Ablations (retrained variants, same test split)", "",
        "| Method | Accuracy | Balanced acc. | Macro F1 | ROC-AUC | PR-AUC | MCC (derived) |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in abl_rows:
        lines.append(f"| {r['method']} | {r['accuracy']:.3f} | {r['balanced_accuracy']:.3f} | {r['macro_f1']:.3f} | {r['roc_auc']:.3f} | {r['pr_auc']:.3f} | {r['mcc_derived_from_confusion_matrix']} |")
    lines += [
        "", "## Rankings",
        "", "- `gene_ranking.csv`: endpoint genes aggregated from test path probabilities (mean/max probability, fraction predicted positive).",
        "- `path_ranking.csv`: test paths ranked by predicted positive probability with pathways, relations and evidence IDs.",
        "", "## Not computed",
        "", "- Calibration (ECE/Brier/reliability): no calibration implementation exists in `src/evaluation/metrics.py`.",
        "- Strict gene-disjoint (strict_endpoints / strict_all_nodes) evaluation: collapses to one connected component on this dense graph by design (see `src/training/splits.py`); cancer-type-disjoint evaluation is unavailable (no cancer_context in the dataset).",
        "", f"Caveat: {ev.get('caveat')}", "",
    ]
    (resolve("results/evaluation_report.md")).write_text("\n".join(lines))
    print(f"gene_ranking: {len(gene_ranking)} rows; path_ranking: {len(path_ranking)} rows; ablations: {len(abl_rows)} rows")
    print("wrote results/evaluation_results.json, evaluation_report.md, ablation_results.csv, gene_ranking.csv, path_ranking.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
