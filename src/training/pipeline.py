"""Shared training / evaluation workflows (used by CLIs and tests)."""
from __future__ import annotations
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from src.common import read_json, read_jsonl, set_seed, software_versions, utc_now, write_json
from src.dataset.annotations import AnnotationError, load_reviewed
from src.dataset.path_dataset import ABLATIONS, apply_ablation, build_samples
from src.evaluation.metrics import compute_metrics
from src.graph.builder import load_graph_tables
from src.training.splits import SplitError, detect_leakage, grouped_split
from src.training.trainer import (get_device, load_checkpoint, predict_samples, save_checkpoint, train_model)


class TrainingDataError(RuntimeError):
    pass


def prepare_labeled(cfg, paths_dir, graph_dir, annotations_path):
    pj = Path(paths_dir) / "candidate_paths.jsonl"
    if not pj.exists() or pj.stat().st_size == 0:
        raise TrainingDataError(f"No candidate paths at {pj}. Run enrichment -> build_graph.py -> generate_candidate_paths.py "
                                "first. (If enrichment APIs failed, check data/enriched/enrichment_manifest.json.)")
    paths = read_jsonl(pj)
    try:
        ann = load_reviewed(annotations_path, {p["path_id"] for p in paths})
    except AnnotationError as e:
        raise TrainingDataError(str(e)) from e
    if len(ann) == 0:
        raise TrainingDataError("Annotation file contains no reviewed labels (all unknown). Supervised training requires "
                                "reviewed 0/1 labels; unknown paths are excluded and never treated as negatives.")
    classes = ann["label"].value_counts().to_dict()
    if len(classes) < 2 or min(classes.values()) < 3:
        raise TrainingDataError(f"Class distribution {classes} is insufficient: need >=3 reviewed examples of BOTH classes.")
    labels = dict(zip(ann["path_id"], ann["label"]))
    nodes, edges = load_graph_tables(graph_dir)
    vocab = cfg["model"].get("cancer_type_vocab", [])
    kept = [p for p in paths if p["path_id"] in labels]
    seq = [tuple(p["nodes"]) for p in kept]
    if len(set(seq)) != len(seq):
        raise TrainingDataError("Duplicate node-sequence paths among annotated samples; deduplicate before training.")
    samples = build_samples(kept, nodes, edges, labels, vocab)
    return samples, vocab, {"n_candidate_paths": len(paths), "n_reviewed_labeled": len(ann), "class_counts": {str(k): int(v) for k, v in classes.items()},
                            "n_unknown_excluded": len(paths) - len(ann)}


def run_training(cfg, paths_dir, graph_dir, annotations_path, results_dir, verbose=False, device=None):
    results_dir = Path(results_dir)
    for sub in ("models", "metrics", "predictions"):
        (results_dir / sub).mkdir(parents=True, exist_ok=True)
    samples, vocab, dsinfo = prepare_labeled(cfg, paths_dir, graph_dir, annotations_path)
    t = cfg["training"]
    meta = [s["meta"] for s in samples]; labels = [s["label"] for s in samples]
    try:
        split, sinfo = grouped_split(meta, labels, (t["train_frac"], t["val_frac"], t["test_frac"]), t["seed"], t["split_mode"])
    except SplitError as e:
        raise TrainingDataError(f"Split failure: {e}") from e
    leak = detect_leakage(split, meta, t["split_mode"])
    if leak["leakage_detected"]:
        raise TrainingDataError(f"Leakage detected: {leak}")
    tr, va = [samples[i] for i in split["train"]], [samples[i] for i in split["val"]]
    model, hist, info = train_model(tr, va, cfg, None, vocab, device, verbose)
    save_checkpoint(results_dir / "models" / "best_path_gnn.pt", model, cfg, {"vocab": vocab, "train_info": info})
    pd.DataFrame(hist).to_csv(results_dir / "training_history.csv", index=False)
    write_json(results_dir / "metrics" / "training_config.json", {"config": cfg, "software_versions": software_versions(), "seed": t["seed"], "trained_at": utc_now()})
    write_json(results_dir / "metrics" / "dataset_manifest.json", {**dsinfo, "split_info": sinfo, "split_sizes": {k: len(v) for k, v in split.items()},
                                                                  "leakage_report": leak, "training_info": info, "note": "Labels are paper/source-verified (validated_from_paper)."})
    write_json(results_dir / "metrics" / "split_assignment.json", {k: [meta[i]["path_id"] for i in v] for k, v in split.items()})
    return {"split_sizes": {k: len(v) for k, v in split.items()}, "leakage": leak, "info": info, "dataset": dsinfo}


def _flat_features(s):
    x = s["x_gene"]
    return np.concatenate([s["ctx"].numpy(), x.mean(0).numpy(), s["edge_attr"].mean(0).numpy() if len(s["edge_attr"]) else np.zeros(14)])


def run_evaluation(cfg, paths_dir, graph_dir, annotations_path, results_dir, run_ablations=False, device=None):
    results_dir = Path(results_dir)
    ck_path = results_dir / "models" / "best_path_gnn.pt"
    if not ck_path.exists():
        raise TrainingDataError(f"No checkpoint at {ck_path}. Run train_path_gnn.py first (requires reviewed labels).")
    samples, vocab, dsinfo = prepare_labeled(cfg, paths_dir, graph_dir, annotations_path)
    by_id = {s["meta"]["path_id"]: s for s in samples}
    split_ids = read_json(results_dir / "metrics" / "split_assignment.json")
    split = {k: [by_id[p] for p in v if p in by_id] for k, v in split_ids.items()}
    _missing_split = {k: len(v) - len(split[k]) for k, v in split_ids.items() if len(v) != len(split[k])}
    model, ck = load_checkpoint(ck_path)
    thr = 0.5
    preds = predict_samples(model, split["test"], device="cpu", mc_samples=cfg["training"]["mc_dropout_samples"], threshold=thr)
    ytest = [p["label"] for p in preds]; prob = [p["positive_probability"] for p in preds]
    out = {"evaluated_at": utc_now(), "software_versions": software_versions(),
           "evaluation_scope": "test split only; gene-disjoint per training split_mode",
           "caveat": ("Software validation is not scientific validation. Metrics are only as meaningful as the paper/source-verified labels, "
                      "the number of independent genes/paths, and the leakage controls; small test sets give unstable estimates."),
           "split_sizes": {k: len(v) for k, v in split.items()}, "gnn": compute_metrics(ytest, prob, thr)}
    if _missing_split:
        out["split_ids_skipped_not_in_samples"] = _missing_split
    meta = {k: [s["meta"] for s in v] for k, v in split.items()}
    out["gene_overlap_across_splits"] = detect_leakage(_index_split(meta), _flat_meta(meta), cfg["training"]["split_mode"])
    tm = meta["test"]
    out["unique_source_genes_test"] = len({m["source_gene"] for m in tm}); out["unique_target_genes_test"] = len({m["target_gene"] for m in tm})
    ytr = [s["label"] for s in split["train"]]
    maj = int(round(np.mean(ytr)) ) if len(ytr) else 0
    out["baseline_majority_class"] = compute_metrics(ytest, [float(maj)] * len(ytest), thr)
    try:
        lr = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=cfg["training"]["seed"])
        lr.fit(np.stack([_flat_features(s) for s in split["train"]]), ytr)
        out["baseline_path_feature_logreg"] = compute_metrics(ytest, lr.predict_proba(np.stack([_flat_features(s) for s in split["test"]]))[:, 1], thr)
    except Exception as e:
        out["baseline_path_feature_logreg"] = {"error": str(e)}
    if run_ablations:
        out["ablations"] = {}
        for name in ABLATIONS:
            flag = {name: True}
            m2, _, _ = train_model(split["train"], split["val"], cfg, flag, vocab, device, verbose=True)
            p2 = predict_samples(m2, split["test"], device="cpu", ablation=flag, threshold=thr)
            out["ablations"][name] = compute_metrics([p["label"] for p in p2], [p["positive_probability"] for p in p2], thr)
    else:
        out["ablations"] = "not run (use --ablations)"
    (results_dir / "metrics").mkdir(parents=True, exist_ok=True); (results_dir / "predictions").mkdir(parents=True, exist_ok=True)
    write_json(results_dir / "metrics" / "path_evaluation.json", out)
    rows = [{**{k: v for k, v in p.items() if k not in ("nodes", "gene_symbols", "supporting_evidence_ids")},
             "path": ">".join(p["gene_symbols"]), "supporting_evidence_ids": ";".join(p["supporting_evidence_ids"])} for p in preds]
    pd.DataFrame(rows).to_csv(results_dir / "predictions" / "path_predictions.csv", index=False)
    return out


def _index_split(meta):
    out, k = {}, 0
    for name, lst in meta.items():
        out[name] = list(range(k, k + len(lst))); k += len(lst)
    return out


def _flat_meta(meta):
    return [m for lst in meta.values() for m in lst]
