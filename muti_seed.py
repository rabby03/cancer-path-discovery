import sys, json, statistics, pathlib
sys.path.insert(0, "/home/rabby/Downloads/cancer_path_discovery")
from src.common import load_config, resolve, read_json
from src.training.pipeline import prepare_labeled
from src.training.trainer import train_model, predict_samples
from src.evaluation.metrics import compute_metrics

cfg = load_config(None)
P = cfg["paths"]
EPOCHS = 65
cfg["training"]["epochs"] = EPOCHS
samples, vocab, dsinfo = prepare_labeled(cfg, resolve(P["paths_dir"]), resolve(P["graph_dir"]), resolve(P["reviewed_annotations"]))
by_id = {s["meta"]["path_id"]: s for s in samples}
split_ids = read_json(resolve(P["results_dir"]) / "metrics" / "split_assignment.json")
split = {k: [by_id[p] for p in v if p in by_id] for k, v in split_ids.items()}
print(f"trainable={len(samples)} split={ {k: len(v) for k, v in split.items()} } dsinfo={dsinfo}", flush=True)

SEEDS = [1, 42, 100, 1000, 2000]
METHODS = {"full": None, "no_gene_metadata": {"no_gene_metadata": True}}
results = {}
for mname, abl in METHODS.items():
    results[mname] = []
    for seed in SEEDS:
        cfg["training"]["seed"] = seed
        print(f"\n=== method={mname} seed={seed} ===", flush=True)
        model, hist, info = train_model(split["train"], split["val"], cfg, abl, vocab, None, verbose=True)
        preds = predict_samples(model, split["test"], device="cpu", mc_samples=0, threshold=0.5)
        mets = compute_metrics([p["label"] for p in preds], [p["positive_probability"] for p in preds], 0.5)
        mets.update({"seed": seed, "epochs_run": info["epochs_run"], "best_val_loss": info["best_val_loss"]})
        results[mname].append(mets)
        print(f"RESULT {mname} seed={seed}: acc={mets['accuracy']:.3f} balacc={mets['balanced_accuracy']:.3f} macroF1={mets['macro_f1']:.3f} ROC={mets['roc_auc']:.3f} epochs_run={info['epochs_run']}", flush=True)

summary = {}
for mname, rows in results.items():
    summary[mname] = {}
    for k in ("accuracy", "balanced_accuracy", "macro_f1", "roc_auc", "pr_auc"):
        vals = [r[k] for r in rows if r.get(k) is not None]
        summary[mname][k] = {"mean": round(statistics.mean(vals), 4), "std": round(statistics.pstdev(vals), 4), "values": [round(v, 4) for v in vals]}
out = {"seeds": SEEDS, "epochs_per_run_cap": EPOCHS, "split": "fixed saved split_assignment.json (same test split for all runs)",
       "test_n": len(split["test"]), "summary_mean_std": summary, "per_run": results}
path = pathlib.Path("/home/rabby/Downloads/cancer_path_discovery/results/metrics/multi_seed_ablation.json")
path.write_text(json.dumps(out, indent=1))
print("\n=== SUMMARY (mean ± std over seeds) ===")
for m in summary: print(m, summary[m])
print("saved", path)
