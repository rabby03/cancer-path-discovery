"""Tests for dataset/path validation and annotation-tier audit (Prompt 1)."""
import pytest
from src.dataset.audit import annotation_tier, audit_paths, distribution_stats

NODES = {"GENE:APC", "GENE:AKT1", "GENE:ATM", "GENE:TP53"}
EDGES = {"E1", "E2", "E3"}


def _path(pid="CP_000001", nodes=("GENE:APC", "GENE:AKT1", "GENE:ATM"), **kw):
    genes = [n.split(":")[1] for n in nodes]
    edges = [{"edge_ids": [f"E{i+1}"], "relations": ["protein_association"],
              "direction": "undirected", "sign": "unknown"} for i in range(len(nodes) - 1)]
    p = {"path_id": pid, "nodes": list(nodes), "gene_symbols": genes, "edges": edges,
         "source_gene": genes[0], "target_gene": genes[-1],
         "intermediate_proteins": genes[1:-1], "path_length": len(nodes) - 1,
         "relation_sequence": [["protein_association"]] * (len(nodes) - 1),
         "evidence_database_ids": [f"E{i+1}" for i in range(len(nodes) - 1)],
         "mean_edge_score_1000": 900, "pathways": ["PATHWAY:R-HSA-1"]}
    p.update(kw)
    return p


def test_clean_path_passes():
    ann = {"CP_000001": {"label": "1", "validated_from_paper": "PMID:123"}}
    issues, summary = audit_paths([_path()], NODES, EDGES, ann)
    assert summary["n_paths_with_issues"] == 0 and issues == {}


def test_reverse_duplicate_detected():
    p1 = _path()
    p2 = _path(pid="CP_000002", nodes=("GENE:ATM", "GENE:AKT1", "GENE:APC"))
    _, summary = audit_paths([p1, p2], NODES, EDGES, {})
    assert summary["issue_counts"].get("reverse_duplicate_path") == 1


def test_missing_edge_and_provenance_detected():
    p = _path()
    p["edges"][0]["edge_ids"] = ["E_MISSING"]
    ann = {"CP_000001": {"label": "1", "validated_from_paper": ""}}
    _, summary = audit_paths([p], NODES, EDGES, ann)
    assert summary["issue_counts"]["evidence_edge_not_in_graph"] == 1
    assert summary["issue_counts"]["missing_provenance_for_labelled_path"] == 1


def test_annotation_tiers():
    assert annotation_tier("CP_000001", {"label": "1"}, {"source_type": "paper_pmids"}) == "literature_edge_supported_pmid"
    assert annotation_tier("CP_005251", {"label": "0"}, {"source_type": "database_source"}) == "database_stage2_rule_collected_negative"
    assert annotation_tier("CP_000010", {"label": "1", "validated_from_paper": "STRING;Reactome;NCBI Gene (full-text deep dive, see x)"},
                           {"source_type": "database_source"}) == "database_fulltext_deep_dive"


def test_new_ablation_masks():
    import torch
    from src.dataset.path_dataset import GENE_FEATURES, apply_ablation
    s = {"x_gene": torch.ones(3, len(GENE_FEATURES)), "x_path": torch.ones(2, 3),
         "edge_attr": torch.ones(4, 14), "ctx": torch.ones(1, 8),
         "edge_index": torch.zeros(2, 4, dtype=torch.long), "edge_rel": torch.zeros(4, dtype=torch.long)}
    out = apply_ablation(s, {"no_gene_role": True})
    role_cols = [GENE_FEATURES.index(f"role_{r}") for r in ("oncogene", "tumor_suppressor", "unknown")]
    assert out["x_gene"][:, role_cols].abs().sum() == 0
    assert out["x_gene"][:, 0].sum() == 3  # is_seed untouched
    out = apply_ablation(s, {"no_edge_evidence": True, "no_path_context": True})
    assert out["edge_attr"].abs().sum() == 0 and out["ctx"].abs().sum() == 0
    assert s["edge_attr"].abs().sum() == 56  # original untouched


def test_calibration_and_mcc():
    from src.evaluation.metrics import calibration_metrics, mcc_sensitivity_specificity
    y = [0, 0, 1, 1]; p = [0.1, 0.4, 0.6, 0.9]
    c = calibration_metrics(y, p)
    assert abs(c["brier"] - sum((a - b) ** 2 for a, b in zip(p, y)) / 4) < 1e-9
    assert c["ece"] == pytest.approx(0.25)
    e = mcc_sensitivity_specificity(y, p)
    assert e["mcc"] == 1.0 and e["sensitivity"] == 1.0 and e["specificity"] == 1.0
    assert calibration_metrics([], [])["ece"] is None


def test_stratified_sampler_is_deterministic_and_label_blind():
    from src.paths.sampling import stratified_sample_paths
    pool = []
    for i in range(30):
        length = 1 + (i % 3)
        genes = ["APC"] + [f"G{i}_{j}" for j in range(length - 1)] + ["ATM"] if length > 1 else ["APC", "ATM"]
        pool.append({"path_id": f"CP_{i:06d}", "source_gene": "APC", "target_gene": "ATM",
                     "gene_symbols": genes, "path_length": length,
                     "intermediate_proteins": genes[1:-1], "mean_edge_score_1000": 900 - i})
    sel1, st1 = stratified_sample_paths(pool, per_pair_cap=6, seed=7)
    sel2, _ = stratified_sample_paths(pool, per_pair_cap=6, seed=7)
    assert [p["path_id"] for p in sel1] == [p["path_id"] for p in sel2]
    assert len(sel1) == 6 and st1["by_length"] != {} and all(v <= 6 for v in st1["by_length"].values())


def test_evidence_split_assemble_roundtrip(tmp_path):
    from src.paths.evidence import assemble_path_evidence, split_path_evidence
    lines = [f'{{"path_id": "CP_{i:06d}", "value": "{"x" * 40}"}}\n' for i in range(60)]
    f = tmp_path / "path_evidence.jsonl"
    f.write_text("".join(lines))
    man = split_path_evidence(f, max_bytes=700)
    assert len(man["parts"]) > 1 and all(p["bytes"] <= 701 for p in man["parts"])
    f.unlink()
    out = assemble_path_evidence(tmp_path)
    assert out.read_text() == "".join(lines)


def test_evidence_assemble_missing_raises(tmp_path):
    from src.paths.evidence import assemble_path_evidence
    try:
        assemble_path_evidence(tmp_path)
        raise AssertionError("expected FileNotFoundError")
    except FileNotFoundError as e:
        assert "generate_candidate_paths" in str(e)


def test_distribution_stats():
    ann = {"CP_000001": {"label": "1"}}
    d = distribution_stats([_path()], ann)
    assert d["by_hop_count_label"]["2|1"] == 1
    assert d["n_unique_intermediates"] == 1
    assert d["mean_edge_score_by_label"]["1"]["mean"] == 900
