#!/usr/bin/env python
"""Evaluate the trained path GNN on the held-out gene-disjoint test split + baselines/ablations."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from src.common import load_config, resolve
from src.training.pipeline import TrainingDataError, run_evaluation


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config"); ap.add_argument("--annotations"); ap.add_argument("--ablations", action="store_true")
    ap.add_argument("--epochs", type=int, default=35, help="epochs for ablation retraining during evaluation (default: 35)")
    a = ap.parse_args(argv); cfg = load_config(a.config); cfg["training"]["epochs"] = a.epochs; P = cfg["paths"]
    try:
        out = run_evaluation(cfg, resolve(P["paths_dir"]), resolve(P["graph_dir"]), resolve(a.annotations or P["reviewed_annotations"]),
                             resolve(P["results_dir"]), a.ablations)
    except TrainingDataError as e:
        print(f"EVALUATION NOT POSSIBLE:\n{e}", file=sys.stderr); return 2
    print({k: out["gnn"][k] for k in ("n_evaluated", "accuracy", "balanced_accuracy", "macro_f1", "roc_auc", "pr_auc")})
    print(out["caveat"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
