#!/usr/bin/env python
"""SOFTWARE DEMONSTRATION ON SYNTHETIC DATA (fake gene names SYN*, random labels).
Shows graph -> paths -> dataset -> GNN forward/backward -> split -> train -> evaluate mechanics when real
evidence/labels are unavailable. NOTHING here is biological evidence or a scientific result."""
import json, sys, tempfile
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "tests"))
import torch, torch.nn.functional as F
from src.common import load_config, write_jsonl
from src.dataset import path_dataset as pdm
from src.graph.builder import build_graph_tables, save_graph
from src.paths.path_generator import generate_candidate_paths
from src.training.pipeline import run_evaluation, run_training
from src.training.trainer import make_model
from synth import write_enriched, write_seed
from test_model_training import synthetic_annotations

tmp = Path(tempfile.mkdtemp()); cfg = load_config()
write_seed(tmp / "seed.csv"); write_enriched(tmp / "enr")
nodes, edges = build_graph_tables(tmp / "seed.csv", tmp / "enr"); save_graph(nodes, edges, tmp / "graph")
paths, ev, man = generate_candidate_paths(nodes, edges, dict(cfg["path_generation"], max_paths_per_pair=3))
write_jsonl(tmp / "paths" / "candidate_paths.jsonl", paths)
print(f"[SYNTHETIC] nodes={len(nodes)} edges={len(edges)} paths={len(paths)} by_length={man['paths_by_length']}")
b = pdm.collate(pdm.build_samples(paths[:8], nodes, edges, {p['path_id']: i % 2 for i, p in enumerate(paths[:8])}))
m = make_model(cfg); out = m(b); loss = F.binary_cross_entropy_with_logits(out, b["label"].float()); loss.backward()
print(f"[SYNTHETIC] forward shape={tuple(out.shape)} loss={loss.item():.4f} grad_norm={sum(p.grad.norm() for p in m.parameters() if p.grad is not None):.3f}")
synthetic_annotations(paths).to_csv(tmp / "ann.csv", index=False)
cfg["training"].update(epochs=30, patience=8)
r = run_training(cfg, tmp / "paths", tmp / "graph", tmp / "ann.csv", tmp / "res", device=torch.device("cpu"))
print("[SYNTHETIC] split sizes", r["split_sizes"], "leakage:", r["leakage"]["leakage_detected"])
o = run_evaluation(cfg, tmp / "paths", tmp / "graph", tmp / "ann.csv", tmp / "res")
print("[SYNTHETIC] test metrics on RANDOM labels (expected ~chance):", {k: o["gnn"][k] for k in ("n_evaluated", "accuracy", "roc_auc")})
print("NOT A SCIENTIFIC RESULT.")
