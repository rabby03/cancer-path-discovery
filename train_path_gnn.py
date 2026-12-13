#!/usr/bin/env python
"""Train the path-level GNN on REVIEWED path annotations. Fails loudly if none exist."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from src.common import load_config, resolve
from src.training.pipeline import TrainingDataError, run_training


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config"); ap.add_argument("--epochs", type=int); ap.add_argument("--seed", type=int)
    ap.add_argument("--batch-size", type=int); ap.add_argument("--lr", type=float)
    ap.add_argument("--annotations"); ap.add_argument("--cpu", action="store_true")
    ap.add_argument("--split-mode", choices=["source_gene", "strict_endpoints", "strict_all_nodes"])
    a = ap.parse_args(argv)
    cfg = load_config(a.config); t = cfg["training"]
    for k, v in (("epochs", a.epochs), ("seed", a.seed), ("batch_size", a.batch_size), ("lr", a.lr), ("split_mode", a.split_mode)):
        if v is not None:
            t[k] = v
    P = cfg["paths"]
    import torch
    try:
        r = run_training(cfg, resolve(P["paths_dir"]), resolve(P["graph_dir"]), resolve(a.annotations or P["reviewed_annotations"]),
                         resolve(P["results_dir"]), verbose=True, device=torch.device("cpu") if a.cpu else None)
    except TrainingDataError as e:
        print(f"TRAINING NOT POSSIBLE:\n{e}", file=sys.stderr)
        return 2
    print("training complete:", r["split_sizes"], r["info"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
