#!/usr/bin/env python
"""Single-seed screening runs for the newly implemented ablations (Prompt 5).

New masks relative to the original four: no_gene_role, no_edge_evidence,
no_path_context, no_message_passing. Fixed saved split, seed 42, 65-epoch cap
(early stopping applies). This is a screen, not the five-seed grid: for the
full five-seed ablation grid, loop seeds [1, 42, 100, 1000, 2000] over these
same flags (each run is minutes-scale on CPU; the full grid is ~5 h).
Writes results/ablation_screen_results.json.
"""
import copy, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import load_config, read_json, resolve, utc_now, write_json
from src.evaluation.metrics import compute_metrics, mcc_sensitivity_specificity
from src.training.pipeline import prepare_labeled
from src.training.trainer import predict_samples, train_model

NEW_ABLATIONS = ("no_gene_role", "no_edge_evidence", "no_path_context", "no_message_passing")


def main():
    cfg = load_config(None); P = cfg["paths"]
    cfg = copy.deepcopy(cfg); cfg["training"]["epochs"] = 65; cfg["training"]["seed"] = 42
    samples, vocab, _ = prepare_labeled(cfg, resolve(P["paths_dir"]), resolve(P["graph_dir"]), resolve(P["reviewed_annotations"]))
    by_id = {s["meta"]["path_id"]: s for s in samples}
    split_ids = read_json(resolve(P["results_dir"]) / "metrics" / "split_assignment.json")
    split = {k: [by_id[p] for p in v if p in by_id] for k, v in split_ids.items()}
    results = {}
    for name in NEW_ABLATIONS:
        flag = {name: True}
        print(f"\n=== ablation={name} seed=42 ===", flush=True)
        model, _hist, info = train_model(split["train"], split["val"], cfg, flag, vocab, None, verbose=True)
        preds = predict_samples(model, split["test"], ablation=flag, mc_samples=0)
        y = [p["label"] for p in preds]; prob = [p["positive_probability"] for p in preds]
        m = compute_metrics(y, prob); extra = mcc_sensitivity_specificity(y, prob)
        results[name] = {"seed": 42, "epochs_cap": 65, "epochs_run": info["epochs_run"],
                         "best_val_loss": info["best_val_loss"], "metrics": m, "extra": extra}
        print(f"RESULT {name}: balacc={m['balanced_accuracy']:.3f} macroF1={m['macro_f1']:.3f} ROC={m['roc_auc']:.3f} MCC={extra['mcc']:.3f} epochs_run={info['epochs_run']}", flush=True)
    out = {"generated_at": utc_now(), "note": "Single-seed (42) screening runs for newly implemented ablations; not five-seed means.",
           "split": "fixed saved split_assignment.json", "results": results}
    write_json(resolve("results/ablation_screen_results.json"), out)
    print("saved results/ablation_screen_results.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
