"""Dataset validation and annotation auditing for candidate paths (Prompt 1).

Pure functions over in-memory records so every rule is unit-testable on
synthetic fixtures. The audit never relabels anything: label ``0`` means
"no established cancer-association evidence", not proof of biological
unrelatedness, and unresolved paths are reported, never converted.
"""
from __future__ import annotations

import re
from collections import Counter, defaultdict

PATH_ID_RE = re.compile(r"^CP_\d{6}$")
ALLOWED_RELATIONS = {"protein_association", "physical_interaction", "regulates", "member_of", "participates_in"}
ALLOWED_DIRECTIONS = {"undirected", "source_to_target", "unknown"}
ALLOWED_SIGNS = {"unknown", "positive", "negative", "mixed"}


def audit_paths(paths, graph_node_ids, graph_edge_ids, annotations_by_id=None):
    """Validate every candidate path record. Returns (issues_by_path, summary_counts)."""
    annotations_by_id = annotations_by_id or {}
    issues = defaultdict(list)
    seen_ids, seen_seqs, seen_rev = {}, {}, {}
    counts = Counter()
    for p in paths:
        pid = p.get("path_id", "")
        def bad(rule):
            issues[pid].append(rule); counts[rule] += 1
        if not PATH_ID_RE.match(pid or ""):
            bad("invalid_path_id_format")
        if pid in seen_ids:
            bad("duplicate_path_id")
        seen_ids[pid] = True
        nodes, genes = p.get("nodes", []), p.get("gene_symbols", [])
        if not genes or not nodes:
            bad("empty_path"); continue
        if p.get("source_gene") != genes[0]:
            bad("source_gene_mismatch")
        if p.get("target_gene") != genes[-1]:
            bad("target_gene_mismatch")
        if nodes[0] != f"GENE:{genes[0]}" or nodes[-1] != f"GENE:{genes[-1]}":
            bad("endpoint_node_mismatch")
        if list(p.get("intermediate_proteins", [])) != genes[1:-1]:
            bad("intermediate_proteins_mismatch")
        hops = len(nodes) - 1
        if p.get("path_length") != hops:
            bad("path_length_mismatch")
        if len(p.get("edges", [])) != hops:
            bad("edge_count_mismatch")
        if len(set(nodes)) != len(nodes):
            bad("repeated_node_in_path")
        seq = tuple(nodes)
        if seq in seen_seqs:
            bad("duplicate_node_sequence")
        if seq[::-1] in seen_rev:
            bad("reverse_duplicate_path")
        seen_seqs[seq] = pid; seen_rev[seq] = pid
        for g in genes:
            if f"GENE:{g}" not in graph_node_ids:
                bad("gene_not_in_graph")
        for hop in p.get("edges", []):
            for eid in hop.get("edge_ids", []):
                if eid not in graph_edge_ids:
                    bad("evidence_edge_not_in_graph")
            for rel in hop.get("relations", []):
                if rel not in ALLOWED_RELATIONS:
                    bad("invalid_relation_type")
            if hop.get("direction") not in ALLOWED_DIRECTIONS:
                bad("invalid_direction")
            if hop.get("sign") not in ALLOWED_SIGNS:
                bad("invalid_sign")
        for eid in p.get("evidence_database_ids", []):
            if eid not in graph_edge_ids:
                bad("evidence_database_id_not_in_graph")
        ann = annotations_by_id.get(pid)
        if ann is not None:
            if ann.get("label") not in ("0", "1"):
                bad("invalid_label_value")
            if not str(ann.get("validated_from_paper", "")).strip():
                bad("missing_provenance_for_labelled_path")
    summary = {
        "n_paths": len(paths),
        "n_paths_with_issues": len([1 for v in issues.values() if v]),
        "issue_counts": dict(counts),
        "duplicate_node_sequences": sum(1 for k, c in Counter(tuple(p.get("nodes", [])) for p in paths).items() if c > 1),
        "reverse_duplicate_pairs": sum(1 for rule in [counts.get("reverse_duplicate_path", 0)]),
    }
    return dict(issues), summary


def annotation_tier(path_id, ann_row, source_row):
    """Classify how a label was produced, from stored provenance only."""
    validated = str((ann_row or {}).get("validated_from_paper", ""))
    stype = (source_row or {}).get("source_type", "")
    num = int(path_id.split("_")[1]) if PATH_ID_RE.match(path_id or "") else 0
    if stype == "paper_pmids":
        tier = "literature_edge_supported_pmid"
    elif "full-text deep dive" in validated:
        tier = "database_fulltext_deep_dive"
    elif stype == "database_source":
        tier = "database_stage2_rule"
    else:
        tier = "unknown_provenance"
    if num >= 5251 and (ann_row or {}).get("label") == "0":
        tier += "_collected_negative"
    return tier


def distribution_stats(paths, annotations_by_id):
    """Label distributions by hop count, endpoint pair, intermediates, relations, scores."""
    by_hop, by_pair, by_source = Counter(), Counter(), Counter()
    inter_freq = Counter()
    rel_combo = Counter()
    scores_by_label = defaultdict(list)
    reactome_by_label = defaultdict(list)
    for p in paths:
        lab = (annotations_by_id.get(p["path_id"]) or {}).get("label", "")
        by_hop[(p.get("path_length"), lab)] += 1
        by_pair[(p.get("source_gene"), p.get("target_gene"), lab)] += 1
        by_source[(p.get("source_gene"), lab)] += 1
        for g in p.get("intermediate_proteins", []):
            inter_freq[g] += 1
        rel_combo[tuple(tuple(r) if isinstance(r, list) else (r,) for r in p.get("relation_sequence", []))] += 1
        if p.get("mean_edge_score_1000") is not None:
            scores_by_label[lab].append(float(p["mean_edge_score_1000"]))
        reactome_by_label[lab].append(len(p.get("pathways", [])))
    def summ(vals):
        return {"n": len(vals), "mean": (sum(vals) / len(vals) if vals else None),
                "min": (min(vals) if vals else None), "max": (max(vals) if vals else None)}
    return {
        "by_hop_count_label": {f"{k[0]}|{k[1]}": v for k, v in sorted(by_hop.items(), key=lambda x: str(x[0]))},
        "by_endpoint_pair_label_top50": {f"{k[0]}->{k[1]}|{k[2]}": v for k, v in by_pair.most_common(50)},
        "n_endpoint_pairs": len({(k[0], k[1]) for k in by_pair}),
        "intermediate_frequency_top30": dict(inter_freq.most_common(30)),
        "n_unique_intermediates": len(inter_freq),
        "relation_combination_top20": {str(k): v for k, v in rel_combo.most_common(20)},
        "mean_edge_score_by_label": {k: summ(v) for k, v in scores_by_label.items()},
        "n_pathways_by_label": {k: summ(v) for k, v in reactome_by_label.items()},
    }
