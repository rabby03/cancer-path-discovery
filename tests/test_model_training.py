import json
import numpy as np
import pandas as pd
import pytest
import torch
import torch.nn.functional as F
from src.common import load_config, write_jsonl, read_json
from src.dataset import path_dataset as pdm
from src.dataset.annotations import AnnotationError, COLUMNS, load_reviewed, validate_annotations
from src.evaluation.metrics import compute_metrics
from src.graph.builder import build_graph_tables, save_graph
from src.models.path_gnn import PathGNN
from src.paths.path_generator import generate_candidate_paths
from src.training.pipeline import TrainingDataError, run_evaluation, run_training
from src.training.splits import SplitError, detect_leakage, grouped_split
from src.training.trainer import load_checkpoint, make_model, save_checkpoint
from synth import write_enriched, write_seed


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("w")
    write_seed(tmp / "seed.csv"); write_enriched(tmp / "enr")
    nodes, edges = build_graph_tables(tmp / "seed.csv", tmp / "enr")
    save_graph(nodes, edges, tmp / "graph")
    cfg = load_config()
    paths, ev, man = generate_candidate_paths(nodes, edges, dict(cfg["path_generation"], max_paths_per_pair=3))
    write_jsonl(tmp / "paths" / "candidate_paths.jsonl", paths)
    return tmp, nodes, edges, paths, cfg


def synthetic_annotations(paths, n=None, seed=0):
    """SYNTHETIC random labels, test-only, to exercise mechanics. Not biology."""
    rng = np.random.RandomState(seed); rows = []
    for p in (paths if n is None else paths[:n]):
        lab = int(rng.rand() < 0.5)
        rows.append({"path_id": p["path_id"], "label": lab, "validated_from_paper": "SYNTHETIC"})
    return pd.DataFrame(rows, columns=COLUMNS).astype(object)


def test_path_samples_features_and_batching(world):
    _, nodes, edges, paths, _ = world
    samples = pdm.build_samples(paths[:40], nodes, edges)
    dims = pdm.feature_dims()
    lens = {s["x_gene"].shape[0] for s in samples}
    assert len(lens) > 1                                              # variable length
    for s in samples:
        assert s["x_gene"].shape[1] == dims["gene_dim"] == len(pdm.GENE_FEATURES)
        assert s["edge_attr"].shape[1] == dims["edge_dim"] and s["ctx"].shape[0] == dims["ctx_dim"]
        assert s["label"] == -1 and torch.isfinite(s["x_gene"]).all()
        assert s["edge_index"].max() < s["x_gene"].shape[0] + s["x_path"].shape[0]
    b = pdm.collate(samples[:7])
    assert b["x_gene"].shape[0] == sum(s["x_gene"].shape[0] for s in samples[:7]) and b["num_graphs"] == 7
    assert b["edge_index"].max() < b["x_gene"].shape[0] + b["x_path"].shape[0]
    assert (b["gene_batch"][b["source_idx"]] == torch.arange(7)).all() and (b["gene_batch"][b["target_idx"]] == torch.arange(7)).all()


def test_no_label_leakage_into_inputs(world):
    _, nodes, edges, paths, _ = world
    a = pdm.build_samples(paths[:5], nodes, edges, {p["path_id"]: 1 for p in paths[:5]})
    b = pdm.build_samples(paths[:5], nodes, edges, {p["path_id"]: 0 for p in paths[:5]})
    for x, y in zip(a, b):
        for k in ("x_gene", "x_path", "edge_index", "edge_rel", "edge_attr", "ctx"):
            assert torch.equal(x[k], y[k])


def test_ablation_masks(world):
    _, nodes, edges, paths, _ = world
    s = next(s for s in pdm.build_samples(paths, nodes, edges) if s["x_path"].shape[0] > 0)
    assert apply(s, "no_reactome")["x_path"].shape[0] == 0 and (apply(s, "no_reactome")["edge_rel"] != pdm.REL_ID["member_of"]).all()
    assert apply(s, "no_string")["edge_attr"][:, pdm.STRING_COLS].abs().sum() == 0
    assert apply(s, "no_gene_metadata")["x_gene"][:, pdm.GENE_METADATA_COLS].abs().sum() == 0
    assert s["edge_attr"][:, pdm.STRING_COLS].abs().sum() > 0          # original untouched


def apply(s, name):
    return pdm.apply_ablation(s, {name: True})


def test_dataset_serialization_preserves_identity(world, tmp_path):
    _, nodes, edges, paths, _ = world
    ds = pdm.PathDataset(pdm.build_samples(paths[:20], nodes, edges))
    ds.save(tmp_path / "d.pt"); ds2 = pdm.PathDataset.load(tmp_path / "d.pt")
    assert ds.path_ids == ds2.path_ids and torch.equal(ds[3]["x_gene"], ds2[3]["x_gene"]) and ds2[3]["meta"]["path_id"] == ds[3]["meta"]["path_id"]


def _batch(world, n=8, labels=True):
    _, nodes, edges, paths, _ = world
    return pdm.collate(pdm.build_samples(paths[:n], nodes, edges, {p["path_id"]: i % 2 for i, p in enumerate(paths[:n])} if labels else None))


def test_gnn_forward_shape_loss_backward(world):
    cfg = world[4]; torch.manual_seed(0)
    model = make_model(cfg); b = _batch(world)
    out = model(b)
    assert out.shape == (8,) and torch.isfinite(out).all()
    loss = F.binary_cross_entropy_with_logits(out, b["label"].float(), pos_weight=torch.tensor(1.5))
    loss.backward()
    grads = [p.grad for p in model.parameters() if p.grad is not None]
    assert grads and all(torch.isfinite(g).all() for g in grads) and sum(g.abs().sum() for g in grads) > 0
    # relation-specific weights actually receive gradient for used relations
    assert model.layers[0].rel_lin[0].weight.grad.abs().sum() > 0


def test_gnn_is_relation_aware_and_not_a_bag_of_genes(world):
    cfg = world[4]; torch.manual_seed(1); model = make_model(cfg).eval(); b = _batch(world, 6)
    base = model(b)
    b2 = dict(b); b2["edge_rel"] = (b["edge_rel"] + 1) % 5
    assert not torch.allclose(base, model(b2))                         # relation types matter
    b3 = dict(b); b3["edge_attr"] = torch.zeros_like(b["edge_attr"])
    assert not torch.allclose(base, model(b3))                         # evidence matters
    # permuting edges (message passing) changes output vs. no edges
    b4 = dict(b); b4["edge_index"] = b["edge_index"][:, :0]; b4["edge_rel"] = b["edge_rel"][:0]; b4["edge_attr"] = b["edge_attr"][:0]
    assert not torch.allclose(base, model(b4))


def test_predict_outputs_and_determinism(world):
    cfg = world[4]; model = make_model(cfg); b = _batch(world, 5, labels=False)
    p1, p2 = model.predict(b), model.predict(b)
    assert [x["positive_probability"] for x in p1] == [x["positive_probability"] for x in p2]          # deterministic
    x = p1[0]
    assert set(x) >= {"path_id", "predicted_label", "positive_probability", "path_score", "nodes", "supporting_evidence_ids"}
    assert 0 <= x["positive_probability"] <= 1 and x["supporting_evidence_ids"] == b["meta"][0]["evidence_ids"]
    u = model.predict(b, mc_samples=5)
    assert all(v["uncertainty_mc_dropout_std"] is not None for v in u)


def test_checkpoint_roundtrip(world, tmp_path):
    cfg = world[4]; torch.manual_seed(3); model = make_model(cfg).eval(); b = _batch(world, 5)
    save_checkpoint(tmp_path / "m.pt", model, cfg, {"x": 1})
    m2, ck = load_checkpoint(tmp_path / "m.pt")
    assert torch.allclose(model(b), m2(b)) and ck["extra"] == {"x": 1} and "software_versions" in ck


def test_annotation_loading_and_unknown_exclusion(world, tmp_path):
    paths = world[3]; ids = {p["path_id"] for p in paths}
    df = synthetic_annotations(paths, 6)
    df.loc[0, "label"] = "unknown"; df.loc[1, "label"] = ""
    df.loc[1, "validated_from_paper"] = ""
    df.to_csv(tmp_path / "a.csv", index=False)
    got = load_reviewed(tmp_path / "a.csv", ids)
    assert len(got) == 4 and set(got["label"]) <= {0, 1}                     # unknown/blank excluded, never converted to 0
    assert not (set(got["path_id"]) & {df.loc[0, "path_id"], df.loc[1, "path_id"]})


def test_annotation_validation_errors(world, tmp_path):
    ids = {p["path_id"] for p in world[3]}
    df = synthetic_annotations(world[3], 3)
    bad = df.copy(); bad.loc[0, "label"] = "maybe"
    assert any("invalid label" in e for e in validate_annotations(bad, ids))
    bad = df.copy(); bad.loc[0, "path_id"] = "CP_999999"
    assert any("not in candidate" in e for e in validate_annotations(bad, ids))
    bad = df.copy(); bad.loc[0, "validated_from_paper"] = ""; bad.loc[0, "label"] = 1
    assert any("validated_from_paper" in e for e in validate_annotations(bad, ids))
    bad = pd.concat([df, df.iloc[[0]]])
    assert any("duplicate" in e for e in validate_annotations(bad, ids))
    with pytest.raises(AnnotationError, match="not found"):
        load_reviewed(tmp_path / "missing.csv")


def _meta(paths, idx=None):
    return [{"path_id": p["path_id"], "source_gene": p["source_gene"], "target_gene": p["target_gene"], "gene_symbols": p["gene_symbols"], "nodes": p["nodes"]} for p in paths]


def test_gene_disjoint_split_integrity(world):
    paths = world[3]; meta = _meta(paths); labels = [i % 2 for i in range(len(paths))]
    split, info = grouped_split(meta, labels, seed=1)
    all_idx = sum(split.values(), []); assert sorted(all_idx) == list(range(len(paths)))              # partition
    rep = detect_leakage(split, meta, "source_gene")
    assert not rep["leakage_detected"] and all(v["source"] == 0 for v in rep["pairs"].values())
    # determinism
    assert grouped_split(meta, labels, seed=1)[0] == split


def test_strict_mode_and_failure_without_fallback(world):
    paths = world[3]; meta = _meta(paths); labels = [i % 2 for i in range(len(paths))]
    with pytest.raises(SplitError, match="need >=3"):           # dense graph = one connected component: strict split impossible
        grouped_split(meta, labels, seed=1, mode="strict_endpoints")
    comps = []                                                  # 8 disjoint gene components, 6 paths each
    for c in range(8):
        for k in range(6):
            comps.append({"path_id": f"p{c}_{k}", "source_gene": f"S{c}", "target_gene": f"T{c}", "gene_symbols": [f"S{c}", f"M{c}", f"T{c}"], "nodes": [f"S{c}", f"M{c}{k}", f"T{c}"]})
    lab = [i % 2 for i in range(len(comps))]
    for mode in ("strict_endpoints", "strict_all_nodes"):
        split, _ = grouped_split(comps, lab, seed=2, mode=mode)
        rep = detect_leakage(split, comps, mode)
        assert not rep["leakage_detected"] and all(v["all"] == 0 for v in rep["pairs"].values())
    two = [m for m in meta if m["source_gene"] in {"SYNL00", "SYNL01"}]
    with pytest.raises(SplitError, match="need >=3"):
        grouped_split(two, [i % 2 for i in range(len(two))])
    one_class = [0] * len(meta)
    with pytest.raises(SplitError, match="both"):
        grouped_split(meta, one_class)
    leaky = {"train": [0, 1], "val": [2], "test": [3]}
    m4 = [dict(meta[0], path_id="a"), dict(meta[0], path_id="b", nodes=["x"]), dict(meta[0], path_id="c", nodes=["y"]), dict(meta[0], path_id="d", nodes=["z"])]
    assert detect_leakage(leaky, m4, "source_gene")["leakage_detected"]


def test_metrics_values_and_inapplicable_auc():
    m = compute_metrics([0, 0, 1, 1], [0.1, 0.4, 0.35, 0.8])
    assert m["accuracy"] == 0.75 and m["confusion_matrix"]["matrix"] == [[2, 0], [1, 1]]
    assert m["roc_auc"] == pytest.approx(0.75) and m["pr_auc"] == pytest.approx(0.8333, abs=1e-3) and m["balanced_accuracy"] == 0.75
    assert m["per_class"]["1"]["recall"] == 0.5 and m["macro_f1"] == pytest.approx((0.8 + 0.6667) / 2, abs=1e-3)
    one = compute_metrics([1, 1, 1], [0.9, 0.2, 0.7])
    assert one["roc_auc"] is None and one["pr_auc"] is None and one["balanced_accuracy"] is None


def test_training_fails_clearly_without_reviewed_labels(world, tmp_path):
    tmp, _, _, _, cfg = world
    with pytest.raises(TrainingDataError, match="not found"):
        run_training(cfg, tmp / "paths", tmp / "graph", tmp / "none.csv", tmp_path / "r")
    pd.DataFrame(columns=COLUMNS).to_csv(tmp_path / "empty.csv", index=False)
    with pytest.raises(TrainingDataError, match="no reviewed labels"):
        run_training(cfg, tmp / "paths", tmp / "graph", tmp_path / "empty.csv", tmp_path / "r")
    one = synthetic_annotations(world[3], 20); one["label"] = 0
    one.to_csv(tmp_path / "one.csv", index=False)
    with pytest.raises(TrainingDataError, match="insufficient"):
        run_training(cfg, tmp / "paths", tmp / "graph", tmp_path / "one.csv", tmp_path / "r")
    with pytest.raises(TrainingDataError, match="No candidate paths"):
        run_training(cfg, tmp_path / "nopaths", tmp / "graph", tmp_path / "one.csv", tmp_path / "r")


def test_end_to_end_smoke_train_and_evaluate(world, tmp_path):
    """SOFTWARE SMOKE TEST with SYNTHETIC random labels: verifies mechanics only, not science."""
    tmp, _, _, paths, cfg = world
    synthetic_annotations(paths, 150).to_csv(tmp_path / "ann.csv", index=False)
    cfg = json.loads(json.dumps(cfg)); cfg["training"].update(epochs=3, batch_size=16, patience=5, mc_dropout_samples=3)
    r = run_training(cfg, tmp / "paths", tmp / "graph", tmp_path / "ann.csv", tmp_path / "res", device=torch.device("cpu"))
    assert not r["leakage"]["leakage_detected"] and sum(r["split_sizes"].values()) == min(150, len(paths))
    for f in ("models/best_path_gnn.pt", "training_history.csv", "metrics/training_config.json", "metrics/dataset_manifest.json", "metrics/split_assignment.json"):
        assert (tmp_path / "res" / f).exists(), f
    out = run_evaluation(cfg, tmp / "paths", tmp / "graph", tmp_path / "ann.csv", tmp_path / "res", run_ablations=True)
    assert {"gnn", "baseline_majority_class", "baseline_path_feature_logreg", "gene_overlap_across_splits", "caveat"} <= set(out)
    assert set(out["ablations"]) == set(pdm.ABLATIONS) and out["gnn"]["n_evaluated"] == r["split_sizes"]["test"]
    assert not out["gene_overlap_across_splits"]["leakage_detected"]
    pr = pd.read_csv(tmp_path / "res" / "predictions" / "path_predictions.csv")
    assert len(pr) == out["gnn"]["n_evaluated"] and {"path_id", "positive_probability", "label"} <= set(pr.columns)
    assert (tmp_path / "res" / "metrics" / "path_evaluation.json").exists()
