"""Relation-aware candidate molecular path generation.

Traversal rules
 * Only gene/protein nodes are traversed. Pathway nodes (member_of) are *context*
   attached afterwards, never traversal steps (no gene->pathway->gene shortcuts).
 * Traversable relations: protein_association, physical_interaction, regulates.
 * Undirected edges may be traversed both ways; `regulates` only source->target.
 * Every hop must be backed by >=1 stored evidence edge with score >= min score
   (when the edge has a score).
 * No repeated nodes. Intermediates must not be labelled cancer genes unless
   `allow_labeled_intermediates`.
 * Undirected-equivalent reversed paths are deduplicated.
A candidate path is a hypothesis-generation unit; association != causality."""
from __future__ import annotations
import json
from collections import Counter, defaultdict

import pandas as pd

from src.common import SOFTWARE_VERSION, utc_now
from src.graph.builder import GENE_NODE_TYPES, KNOWN_ROLES

TRAVERSABLE = ("protein_association", "physical_interaction", "regulates")
REL_PRIORITY = {"regulates": 0, "physical_interaction": 1, "protein_association": 2}


def _edge_ok(e: dict, min_score: int) -> bool:
    s = e["score_1000"]
    if e["relation"] == "regulates":
        return e["direction"] == "source_to_target"
    return s is not None and s >= min_score


def build_adjacency(edges: pd.DataFrame, min_score: int, rejections: Counter):
    """adj[u][v] = list of evidence-edge dicts usable for the step u->v."""
    adj: dict = defaultdict(lambda: defaultdict(list))
    for r in edges.to_dict("records"):
        if r["relation"] not in TRAVERSABLE:
            rejections["non_traversable_relation_edge"] += 1
            continue
        e = dict(r)
        e["score_1000"] = None if r["score_1000"] in ("", None) or pd.isna(r["score_1000"]) else int(float(r["score_1000"]))
        if not _edge_ok(e, min_score):
            rejections["hop_rejected_below_min_score_or_no_direction"] += 1
            continue
        u, v = e["source"], e["target"]
        adj[u][v].append(e)
        if e["direction"] != "source_to_target":      # undirected or unknown-but-scored association
            if e["direction"] == "undirected":
                adj[v][u].append(e)
            else:
                rejections["unknown_direction_not_traversed_backwards"] += 1
    return adj


def _hop_summary(a, b, evs):
    evs = sorted(evs, key=lambda e: (REL_PRIORITY[e["relation"]], -(e["score_1000"] or 0), e["edge_id"]))
    dirs = {("undirected" if e["direction"] == "undirected" else e["direction"]) for e in evs}
    signs = {e["sign"] for e in evs}
    scores = [e["score_1000"] for e in evs if e["score_1000"] is not None]
    return {"from": a, "to": b, "relations": sorted({e["relation"] for e in evs}, key=REL_PRIORITY.get),
            "edge_ids": [e["edge_id"] for e in evs], "primary_edge_id": evs[0]["edge_id"],
            "combined_score_1000": max(scores) if scores else None,
            "direction": dirs.pop() if len(dirs) == 1 else "mixed", "sign": signs.pop() if len(signs) == 1 else "mixed",
            "evidence_sources": sorted({e["source_db"] for e in evs})}


def generate_candidate_paths(nodes: pd.DataFrame, edges: pd.DataFrame, params: dict):
    """Return (paths, evidence_records, manifest)."""
    max_len, min_len = int(params["max_path_length"]), int(params.get("min_path_length", 1))
    min_score = int(params["min_string_score"])
    per_pair, max_total = int(params["max_paths_per_pair"]), int(params["max_total_paths"])
    max_exp = int(params.get("max_expansions_per_source", 2_000_000))
    allow_lab = bool(params.get("allow_labeled_intermediates", False))
    min_pw_nodes = int(params.get("min_pathway_nodes", 2))
    rej: Counter = Counter()
    ninfo = nodes.set_index("node_id").to_dict("index")
    adj = build_adjacency(edges, min_score, rej) if len(edges) else {}
    labeled = sorted(n for n, v in ninfo.items() if v["node_type"] in GENE_NODE_TYPES and v["cancer_role"] in KNOWN_ROLES)

    raw: dict = defaultdict(list)       # (src,tgt) -> list[(nodes tuple, hops)]
    truncated = []
    labeled_set = set(labeled)
    for src in labeled:
        stack = [(src, (src,), [])]
        expansions = 0
        while stack:
            cur, trail, hops = stack.pop()
            for nxt in sorted(adj.get(cur, {})):
                expansions += 1
                if expansions > max_exp:
                    truncated.append(src); stack.clear(); break
                if nxt in trail:
                    rej["repeated_node"] += 1; continue
                nh = hops + [(cur, nxt, adj[cur][nxt])]
                nt = trail + (nxt,)
                is_lab = nxt in labeled_set
                if is_lab:
                    if len(nh) >= min_len:
                        raw[(src, nxt)].append((nt, nh))
                    if not allow_lab:
                        continue
                if len(nh) < max_len:
                    stack.append((nxt, nt, nh))
    # canonical dedup of reversed equivalents
    kept: dict = {}
    for (s, t), lst in raw.items():
        for nt, hops in lst:
            reversible = all(any(e["direction"] == "undirected" for e in evs) and
                             all(e["direction"] == "undirected" for e in evs) for _, _, evs in hops)
            if reversible and nt[0] > nt[-1]:
                rej["duplicate_reverse_orientation"] += 1; continue
            key = nt
            if key in kept:
                rej["duplicate_path"] += 1; continue
            kept[key] = (nt, hops)
    # pair limit
    bypair = defaultdict(list)
    for nt, hops in kept.values():
        mean = sum((max([e["score_1000"] or 0 for e in evs]) for _, _, evs in hops)) / len(hops)
        bypair[(nt[0], nt[-1])].append((len(nt) - 1, -mean, nt, hops))
    final = []
    for pair in sorted(bypair):
        lst = sorted(bypair[pair], key=lambda x: (x[0], x[1], x[2]))
        rej["pair_limit_exceeded"] += max(0, len(lst) - per_pair)
        final += lst[:per_pair]
    final.sort(key=lambda x: (x[2][0], x[2][-1], x[0], x[1], x[2]))
    if len(final) > max_total:
        rej["total_limit_exceeded"] += len(final) - max_total
        final = final[:max_total]

    # pathway membership
    member = defaultdict(set)
    pw_info, mem_edges = {}, defaultdict(list)
    if len(edges):
        for r in edges[edges["relation"] == "member_of"].to_dict("records"):
            member[r["source"]].add(r["target"]); mem_edges[(r["source"], r["target"])].append(r)
    for pn, v in ninfo.items():
        if v["node_type"] == "pathway":
            pw_info[pn] = v

    paths, evid = [], []
    for i, (plen, _, nt, hops) in enumerate(final, 1):
        counts = Counter(p for n in nt for p in member.get(n, ()))
        pws = sorted(p for p, c in counts.items() if c >= min_pw_nodes)
        hop_s = [_hop_summary(a, b, evs) for a, b, evs in hops]
        chan_src = sorted({s for h in hop_s for s in h["evidence_sources"]} | ({"Reactome"} if pws else set()))
        scores = [h["combined_score_1000"] for h in hop_s]
        known_scores = [s for s in scores if s is not None]
        dir_known = sum(h["direction"] == "source_to_target" for h in hop_s) / len(hop_s)
        complete = sum(1 for h in hop_s if h["edge_ids"] and h["combined_score_1000"] is not None) / len(hop_s)
        src, tgt = nt[0], nt[-1]
        rec = {"path_id": f"CP_{i:06d}", "nodes": list(nt), "gene_symbols": [ninfo[n]["symbol"] for n in nt],
               "edges": hop_s, "source_gene": ninfo[src]["symbol"], "target_gene": ninfo[tgt]["symbol"],
               "intermediate_proteins": [ninfo[n]["symbol"] for n in nt[1:-1]],
               "pathways": pws, "pathway_names": [pw_info[p]["pathway_name"] for p in pws],
               "pathway_coverage": {p: [ninfo[n]["symbol"] for n in nt if p in member.get(n, ())] for p in pws},
               "edge_confidences": scores, "evidence_channels": sorted({c for h in hop_s for c in h["relations"]}),
               "evidence_sources": chan_src, "evidence_database_ids": [e for h in hop_s for e in h["edge_ids"]],
               "relation_sequence": [h["relations"] for h in hop_s], "directions": [h["direction"] for h in hop_s],
               "signs": [h["sign"] for h in hop_s], "path_length": plen,
               "source_cancer_role": ninfo[src]["cancer_role"], "target_cancer_role": ninfo[tgt]["cancer_role"],
               "cancer_context": None, "evidence_completeness": round(complete, 4),
               "direction_known_fraction": round(dir_known, 4), "min_edge_score_1000": min(known_scores) if known_scores else None,
               "mean_edge_score_1000": round(sum(known_scores) / len(known_scores), 2) if known_scores else None,
               "annotation_status": "unannotated", "annotation_label": None,
               "note": "Candidate hypothesis only; association is not causation."}
        paths.append(rec)
        evid.append({"path_id": rec["path_id"],
                     "hops": [{"hop_index": k, "from": h["from"], "to": h["to"],
                               "evidence_edges": [e for e in hops[k][2] if e["edge_id"] in h["edge_ids"]]}
                              for k, h in enumerate(hop_s)],
                     "pathway_membership_evidence": [e for p in pws for n in nt for e in mem_edges.get((n, p), [])]})
    manifest = {"software_version": SOFTWARE_VERSION, "generated_at": utc_now(), "parameters": params,
                "n_labeled_endpoint_genes": len(labeled), "total_paths": len(paths),
                "unique_paths": len({tuple(p["nodes"]) for p in paths}),
                "paths_by_length": dict(Counter(p["path_length"] for p in paths)),
                "paths_by_source_gene": dict(Counter(p["source_gene"] for p in paths)),
                "paths_by_target_gene": dict(Counter(p["target_gene"] for p in paths)),
                "paths_with_intermediate_proteins": sum(1 for p in paths if p["intermediate_proteins"]),
                "paths_with_reactome_context": sum(1 for p in paths if p["pathways"]),
                "paths_without_reactome_context": sum(1 for p in paths if not p["pathways"]),
                "paths_by_evidence_source": dict(Counter("+".join(p["evidence_sources"]) for p in paths)),
                "rejected_paths_and_hops": dict(rej), "sources_truncated_by_expansion_cap": sorted(set(truncated)),
                "notes": ["Candidate paths are hypotheses; STRING edges are undirected associations.",
                          "Source/target orientation of undirected paths is canonical (alphabetical), not causal."]}
    if not paths:
        manifest["warning"] = ("No candidate paths generated. If the graph has no interaction edges, "
                               "check data/enriched/enrichment_manifest.json for failed sources.")
    return paths, evid, manifest
