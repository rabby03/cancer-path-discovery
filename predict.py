#!/usr/bin/env python
"""Predict path labels/probabilities for a saved split (or all labelled paths).

Loads the checkpoint written by train_path_gnn.py, builds labelled samples
with the same pipeline used in training, and writes one row per selected
path with the predicted label, positive probability, model path score and
supporting graph-evidence IDs. Predictions are model scores for candidate
paths (hypotheses), not biological evidence of a cancer-driving mechanism.
"""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd
from src.common import load_config, read_json, resolve
from src.training.pipeline import prepare_labeled
from src.training.trainer import load_checkpoint, predict_samples


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config")
    ap.add_argument("--split", choices=["train", "val", "test", "all"], default="test",
                    help="which saved split to predict (default: test)")
    ap.add_argument("--checkpoint")
    ap.add_argument("--annotations")
    ap.add_argument("--out")
    ap.add_argument("--mc-samples", type=int, default=None, help="override MC-dropout samples (0 = deterministic)")
    ap.add_argument("--cpu", action="store_true")
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    P = cfg["paths"]
    results_dir = resolve(P["results_dir"])
    ck_path = Path(a.checkpoint) if a.checkpoint else results_dir / "models" / "best_path_gnn.pt"
    if not ck_path.exists():
        print(f"NO CHECKPOINT at {ck_path}. Run train_path_gnn.py first.", file=sys.stderr)
        return 2
    samples, vocab, _ = prepare_labeled(cfg, resolve(P["paths_dir"]), resolve(P["graph_dir"]),
                                         resolve(a.annotations or P["reviewed_annotations"]))
    by_id = {s["meta"]["path_id"]: s for s in samples}
    if a.split == "all":
        selected = samples
    else:
        split_ids = read_json(results_dir / "metrics" / "split_assignment.json")
        ids = [p for p in split_ids.get(a.split, []) if p in by_id]
        missing = len(split_ids.get(a.split, [])) - len(ids)
        if missing:
            print(f"WARNING: {missing} {a.split} path IDs in split_assignment.json are not in the labelled samples and were skipped.", file=sys.stderr)
        selected = [by_id[p] for p in ids]
    if not selected:
        print(f"NO SAMPLES selected for split={a.split}.", file=sys.stderr)
        return 2
    device = "cpu" if a.cpu else None
    model, _ck = load_checkpoint(ck_path, device=device or "cpu")
    mc = a.mc_samples if a.mc_samples is not None else cfg["training"]["mc_dropout_samples"]
    preds = predict_samples(model, selected, device=device, mc_samples=mc, threshold=0.5)
    rows = [{**{k: v for k, v in p.items() if k not in ("nodes", "gene_symbols", "supporting_evidence_ids")},
             "path": ">".join(p["gene_symbols"]),
             "supporting_evidence_ids": ";".join(p["supporting_evidence_ids"])} for p in preds]
    out = Path(a.out) if a.out else results_dir / "predictions" / f"predictions_{a.split}.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"wrote {len(rows)} predictions (split={a.split}) to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
