#!/usr/bin/env python
"""Publication figures for the Elsevier manuscript (Prompt 7).

All figures are derived from stored results only (no retraining):
  Fig2 dataset characterization   <- candidate paths + annotations
  Fig3 model performance          <- test predictions + path_evaluation.json
  Fig4 ablation / seed robustness <- path_evaluation.json + multi_seed_ablation.json
  Fig5 case-study paths           <- paper-backed paths with per-edge PubMed proof
Outputs vector PDFs in submission/elsevier/figs/.
"""
import csv, json, sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_curve
from src.common import resolve

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "figure.dpi": 200})
OUT = resolve("submission/elsevier/figs"); OUT.mkdir(parents=True, exist_ok=True)


def read_csv(p):
    with open(p, newline="", encoding="utf-8") as f: return list(csv.DictReader(f))


def fig2():
    paths = [json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl"))]
    ann = {r["path_id"]: r["label"] for r in read_csv(resolve("data/annotations/path_annotations.csv"))}
    hops = sorted({p["path_length"] for p in paths})
    inter = Counter(g for p in paths for g in p["intermediate_proteins"])
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4))
    ax = axes[0][0]
    pos = [sum(1 for p in paths if p["path_length"] == h and ann[p["path_id"]] == "1") for h in hops]
    neg = [sum(1 for p in paths if p["path_length"] == h and ann[p["path_id"]] == "0") for h in hops]
    ax.bar([str(h) for h in hops], pos, label="label 1")
    ax.bar([str(h) for h in hops], neg, bottom=pos, label="label 0")
    ax.set_title("A. Paths by hop count and label"); ax.set_xlabel("Hop count"); ax.set_ylabel("Paths"); ax.legend(frameon=False)
    ax = axes[0][1]
    names = [g for g, _ in inter.most_common(12)][::-1]
    ax.barh(names, [inter[g] for g in names])
    ax.set_title("B. Most frequent intermediate proteins"); ax.set_xlabel("Paths containing protein")
    ax = axes[1][0]
    scores = {lab: [p["mean_edge_score_1000"] for p in paths if ann[p["path_id"]] == lab] for lab in ("1", "0")}
    ax.boxplot([scores["1"], scores["0"]], vert=False, tick_labels=["label 1", "label 0"])
    ax.set_title("C. Mean STRING edge score by label (/1000)"); ax.set_xlabel("Mean edge score")
    ax = axes[1][1]
    npw = {lab: [len(p["pathways"]) for p in paths if ann[p["path_id"]] == lab] for lab in ("1", "0")}
    ax.boxplot([npw["1"], npw["0"]], vert=False, tick_labels=["label 1", "label 0"])
    ax.set_title("D. Reactome pathways per path by label"); ax.set_xlabel("Pathways covering ≥2 path genes")
    fig.tight_layout(); fig.savefig(OUT / "fig2_dataset.pdf"); plt.close(fig)


def fig3():
    preds = read_csv(resolve("results/predictions/path_predictions.csv"))
    y = np.array([int(float(r["label"])) for r in preds]); p = np.array([float(r["positive_probability"]) for r in preds])
    ev = json.loads((resolve("results/metrics/path_evaluation.json")).read_text())
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
    fpr, tpr, _ = roc_curve(y, p)
    axes[0].plot(fpr, tpr, label=f"Path GNN (AUC={roc_auc(y,p):.3f})")
    axes[0].plot([0, 1], [0, 1], "--", color="grey")
    axes[0].set_title("A. ROC curve"); axes[0].set_xlabel("False positive rate"); axes[0].set_ylabel("True positive rate"); axes[0].legend(frameon=False, fontsize=8)
    prec, rec, _ = precision_recall_curve(y, p)
    axes[1].plot(rec, prec, label=f"Path GNN (AP={average_precision_score(y,p):.3f})")
    axes[1].set_title("B. Precision–recall curve"); axes[1].set_xlabel("Recall"); axes[1].set_ylabel("Precision"); axes[1].legend(frameon=False, fontsize=8)
    cm = np.array(ev["gnn"]["confusion_matrix"]["matrix"])
    im = axes[2].imshow(cm, cmap="Blues")
    axes[2].set_title("C. Confusion matrix (test)"); axes[2].set_xticks([0, 1]); axes[2].set_xticklabels(["pred 0", "pred 1"])
    axes[2].set_yticks([0, 1]); axes[2].set_yticklabels(["true 0", "true 1"])
    for i in range(2):
        for j in range(2):
            axes[2].text(j, i, str(cm[i, j]), ha="center", va="center", color="white" if cm[i, j] > cm.max() / 2 else "black")
    fig.tight_layout(); fig.savefig(OUT / "fig3_performance.pdf"); plt.close(fig)


def roc_auc(y, p):
    from sklearn.metrics import roc_auc_score
    return roc_auc_score(y, p)


def fig4():
    ev = json.loads((resolve("results/metrics/path_evaluation.json")).read_text())
    ms = json.loads((resolve("results/metrics/multi_seed_ablation.json")).read_text())
    methods = [("Full GNN", ev["gnn"]), ("Logistic reg.", ev["baseline_path_feature_logreg"]),
               ("No STRING", ev["ablations"]["no_string"]), ("No Reactome", ev["ablations"]["no_reactome"]),
               ("No gene metadata", ev["ablations"]["no_gene_metadata"]), ("No relation MP", ev["ablations"]["no_relation"])]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    vals = [m["balanced_accuracy"] for _, m in methods]
    axes[0].barh([n for n, _ in methods][::-1], vals[::-1])
    axes[0].set_title("A. Single-run ablation (balanced accuracy)"); axes[0].set_xlabel("Balanced accuracy"); axes[0].set_xlim(0.8, 0.96)
    for meth, color in (("full", "tab:blue"), ("no_gene_metadata", "tab:orange")):
        skill = ms["summary_mean_std"][meth]["balanced_accuracy"]["values"]
        axes[1].scatter([meth] * len(skill), skill, color=color, zorder=3)
        axes[1].errorbar(meth, ms["summary_mean_std"][meth]["balanced_accuracy"]["mean"],
                         yerr=ms["summary_mean_std"][meth]["balanced_accuracy"]["std"], color=color, capsize=4)
    axes[1].set_title("B. Five-seed robustness (65-epoch cap)"); axes[1].set_ylabel("Balanced accuracy")
    axes[1].set_xticks([0, 1]); axes[1].set_xticklabels(["full", "no gene\nmetadata"])
    axes[1].set_ylim(0.90, 0.95)
    fig.tight_layout(); fig.savefig(OUT / "fig4_ablation_seeds.pdf"); plt.close(fig)


def fig5():
    detailed = {r["path_id"]: r for r in read_csv(resolve("data/annotations/paper_validation_detailed.csv"))}
    paths = {p["path_id"]: p for p in (json.loads(l) for l in open(resolve("data/candidate_paths/candidate_paths.jsonl")))}
    # representative: PMID-backed positives with intermediates, prefer shorter paths + diverse endpoints
    cand = [pid for pid, r in detailed.items() if r["label"] == "1" and 3 <= len(paths[pid]["gene_symbols"]) <= 4]
    cand.sort(key=lambda pid: (len(paths[pid]["gene_symbols"]), pid))
    chosen, used_src = [], set()
    for pid in cand:
        src = paths[pid]["source_gene"]
        if src in used_src: continue
        chosen.append(pid); used_src.add(src)
        if len(chosen) == 3: break
    fig, axes = plt.subplots(len(chosen), 1, figsize=(7.2, 1.35 * len(chosen)))
    if len(chosen) == 1: axes = [axes]
    for ax, pid in zip(axes, chosen):
        p = paths[pid]; genes = p["gene_symbols"]
        xs = np.linspace(0.06, 0.94, len(genes))
        ax.plot(xs, [0] * len(genes), color="tab:blue", lw=2, zorder=1)
        for x, g, e in zip(xs, genes, p["edges"]):
            ax.scatter([x], [0], s=900, color="tab:orange" if g in p["intermediate_proteins"] else "tab:blue", zorder=2)
            ax.text(x, 0, g, ha="center", va="center", fontsize=7, color="white", weight="bold")
        for i, e in enumerate(p["edges"]):
            mx = (xs[i] + xs[i + 1]) / 2
            ax.text(mx, 0.16, f"{'/'.join(e['relations'])}\n{e['combined_score_1000']}", ha="center", va="bottom", fontsize=7)
        ax.set_xlim(0, 1); ax.set_ylim(-0.45, 0.55); ax.axis("off")
        ax.set_title(f"{pid}: {' → '.join(genes)}  (orange = intermediate; edge labels = relation / STRING score)", fontsize=9, loc="left")
    fig.tight_layout(); fig.savefig(OUT / "fig5_case_studies.pdf"); plt.close(fig)
    print("case-study paths:", chosen)


def main():
    fig2(); print("fig2 done")
    fig3(); print("fig3 done")
    fig4(); print("fig4 done")
    fig5(); print("fig5 done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
