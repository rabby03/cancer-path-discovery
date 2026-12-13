"""Tests for interpretation reports, prediction CLI entry, and repaired guards."""
import pandas as pd
import pytest

from src.dataset.annotations import validate_annotations, COLUMNS as ANN_COLUMNS
from src.evaluation.interpretation import build_gene_ranking, build_path_ranking, render_markdown_report
from src.evaluation.metrics import compute_metrics
from src.training.splits import detect_leakage

PATHS = {
    "P1": {"path_genes": "APC->AKT1->ATM", "source_gene": "APC", "target_gene": "ATM",
           "intermediate_proteins": "AKT1", "pathway_names": "Hallmark X", "relation_sequence": "protein_association",
           "evidence_sources": "STRING"},
    "P2": {"path_genes": "APC->TP53", "source_gene": "APC", "target_gene": "TP53",
           "intermediate_proteins": "", "pathway_names": "", "relation_sequence": "physical_interaction",
           "evidence_sources": "STRING"},
}
PREDS = [
    {"path_id": "P2", "predicted_label": "1", "positive_probability": "0.9", "path_score": "2.2",
     "uncertainty_mc_dropout_std": "0.01", "label": "1", "supporting_evidence_ids": "E2"},
    {"path_id": "P1", "predicted_label": "0", "positive_probability": "0.25", "path_score": "-1.1",
     "uncertainty_mc_dropout_std": "0.05", "label": "0", "supporting_evidence_ids": "E1"},
]


def test_path_ranking_sorted_and_grounded():
    rows = build_path_ranking(PREDS, PATHS)
    assert [r["path_id"] for r in rows] == ["P2", "P1"]
    assert rows[0]["rank"] == 1 and rows[0]["pathway_names"] == ""
    assert rows[1]["intermediate_proteins"] == "AKT1"


def test_gene_ranking_aggregates_by_role():
    rows = build_gene_ranking(PREDS, PATHS)
    apc_source = [r for r in rows if r["gene"] == "APC" and r["endpoint_role"] == "source"][0]
    assert apc_source["n_paths"] == 2
    assert apc_source["mean_positive_probability"] == pytest.approx((0.9 + 0.25) / 2)
    assert apc_source["frac_predicted_positive"] == pytest.approx(0.5)
    assert apc_source["top_path_ids"].split(";")[0] == "P2"


def test_markdown_report_states_no_causality():
    md = render_markdown_report(build_gene_ranking(PREDS, PATHS), build_path_ranking(PREDS, PATHS),
                                scope_note="test fixture scope")
    assert "not causal" in md and "undirected" in md and "APC->AKT1->ATM" in md


def test_metrics_empty_input_guarded():
    m = compute_metrics([], [])
    assert m["n_evaluated"] == 0 and m["accuracy"] is None and m["roc_auc"] is None


def test_detect_leakage_two_splits():
    meta = [
        {"path_id": "P1", "nodes": ["GENE:APC"], "source_gene": "APC", "target_gene": "ATM", "gene_symbols": ["APC", "ATM"]},
        {"path_id": "P2", "nodes": ["GENE:BRCA1"], "source_gene": "BRCA1", "target_gene": "TP53", "gene_symbols": ["BRCA1", "TP53"]},
    ]
    rep = detect_leakage({"train": [0], "test": [1]}, meta, mode="strict_all_nodes")
    assert rep["leakage_detected"] is False
    assert "train-test" in rep["pairs"]


def test_annotation_nan_source_rejected():
    df = pd.DataFrame([{"path_id": "P1", "label": "1", "validated_from_paper": "NaN"}], columns=ANN_COLUMNS)
    errs = validate_annotations(df, known_path_ids={"P1"})
    assert any("validated_from_paper" in e for e in errs)


def test_predict_missing_checkpoint_returns_2(tmp_path):
    import predict as predict_cli
    rc = predict_cli.main(["--checkpoint", str(tmp_path / "nope.pt"), "--split", "test"])
    assert rc == 2
