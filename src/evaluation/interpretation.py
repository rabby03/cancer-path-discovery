"""Evidence-grounded biological interpretation reports from path predictions.

Pure functions over prediction rows (as written by ``predict.py`` /
``pipeline.run_evaluation``) joined with candidate-path metadata. Every
reported field comes from the stored prediction or candidate-path record;
no molecular mechanism is invented, and undirected STRING associations are
described as associations, never as activation, inhibition or causation.
"""
from __future__ import annotations

from collections import defaultdict


def _f(row, key, default=0.0):
    try:
        return float(row.get(key, default))
    except (TypeError, ValueError):
        return default


def build_path_ranking(predictions, paths_by_id):
    """Rank predicted paths by positive probability (descending)."""
    rows = []
    for p in predictions:
        pid = p["path_id"]
        meta = paths_by_id.get(pid, {})
        rows.append({
            "path_id": pid,
            "path_genes": meta.get("path_genes") or p.get("path", ""),
            "source_gene": meta.get("source_gene", ""),
            "target_gene": meta.get("target_gene", ""),
            "intermediate_proteins": meta.get("intermediate_proteins", ""),
            "pathway_names": meta.get("pathway_names", ""),
            "relation_sequence": meta.get("relation_sequence", ""),
            "evidence_sources": meta.get("evidence_sources", ""),
            "supporting_evidence_ids": p.get("supporting_evidence_ids", ""),
            "predicted_label": p.get("predicted_label", ""),
            "positive_probability": _f(p, "positive_probability"),
            "path_score_logit": _f(p, "path_score"),
            "uncertainty_mc_dropout_std": _f(p, "uncertainty_mc_dropout_std"),
            "true_label": p.get("label", ""),
        })
    rows.sort(key=lambda r: (-r["positive_probability"], r["path_id"]))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    return rows


def build_gene_ranking(predictions, paths_by_id):
    """Aggregate endpoint-gene ranking from path predictions.

    Each gene appears once per endpoint role it takes in predicted paths
    (``source`` / ``target``). Scores are summaries of the model's path
    probabilities, not independent gene-level evidence.
    """
    agg = defaultdict(lambda: {"n_paths": 0, "probs": [], "top": []})
    for p in predictions:
        pid = p["path_id"]
        meta = paths_by_id.get(pid, {})
        prob = _f(p, "positive_probability")
        for role, gene in (("source", meta.get("source_gene", "")), ("target", meta.get("target_gene", ""))):
            if not gene:
                continue
            a = agg[(gene, role)]
            a["n_paths"] += 1
            a["probs"].append(prob)
            a["top"].append((prob, pid))
    rows = []
    for (gene, role), a in agg.items():
        probs = a["probs"]
        rows.append({
            "gene": gene,
            "endpoint_role": role,
            "n_paths": a["n_paths"],
            "mean_positive_probability": sum(probs) / len(probs),
            "max_positive_probability": max(probs),
            "frac_predicted_positive": sum(1 for x in probs if x >= 0.5) / len(probs),
            "top_path_ids": ";".join(pid for _, pid in sorted(a["top"], reverse=True)[:3]),
        })
    rows.sort(key=lambda r: (-r["mean_positive_probability"], r["gene"], r["endpoint_role"]))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    return rows


def render_markdown_report(gene_ranking, path_ranking, *, scope_note, generated_at=""):
    """Render the evidence-grounded interpretation report (Markdown)."""
    lines = [
        "# Biological interpretation report",
        "",
        f"Generated: {generated_at}" if generated_at else "Generated: (see gene_discovery_report.json)",
        "",
        f"Scope: {scope_note}",
        "",
        "## How to read this report",
        "",
        "- Scores are model probabilities for candidate paths. They are not causal evidence.",
        "- STRING associations are undirected functional associations; they are not described as activation, inhibition, or causation.",
        "- Reactome pathways listed for a path are context (pathway membership), not proof that the path operates in that pathway.",
        "- Every field below is taken from the stored candidate-path and prediction records.",
        "",
        f"## Prioritized endpoint genes ({len(gene_ranking)} gene/role rows)",
        "",
        "| Rank | Gene | Role | Paths | Mean prob. | Max prob. | Frac. predicted + | Top paths |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in gene_ranking[:25]:
        lines.append(
            f"| {r['rank']} | {r['gene']} | {r['endpoint_role']} | {r['n_paths']} | "
            f"{r['mean_positive_probability']:.3f} | {r['max_positive_probability']:.3f} | "
            f"{r['frac_predicted_positive']:.2f} | {r['top_path_ids']} |"
        )
    lines += [
        "",
        f"## Top-ranked candidate paths (top {min(25, len(path_ranking))} of {len(path_ranking)})",
        "",
        "| Rank | Path | Prob. | Pathways | Relations | Evidence IDs |",
        "|---|---|---|---|---|---|",
    ]
    for r in path_ranking[:25]:
        lines.append(
            f"| {r['rank']} | {r['path_genes']} | {r['positive_probability']:.3f} | "
            f"{r['pathway_names']} | {r['relation_sequence']} | {r['supporting_evidence_ids']} |"
        )
    lines += [
        "",
        "## Limitations",
        "",
        "- The ranking reflects the annotation rule the model was trained to reproduce; label derivation used the same evidence classes (STRING, Reactome, NCBI Gene) that the model consumes, so scores must not be read as independent biological confirmation.",
        "- Gene rows aggregate path scores by endpoint role; a high gene score means the model assigns high probability to paths incident to that gene, not that the gene is an established driver in any specific cancer type.",
        "- No mutation, expression, or cancer-type context is attached to paths in the current dataset.",
        "",
    ]
    return "\n".join(lines)
