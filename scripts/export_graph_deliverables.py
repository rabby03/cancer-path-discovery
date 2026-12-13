#!/usr/bin/env python
"""Export task deliverables derived from existing enrichment/graph outputs.

Writes (without new API calls and without modifying source data):
  data/enriched/intermediate_proteins.csv       (section 3)
  data/enriched/network_expansion_manifest.json (section 3)
  data/graph/heterogeneous_graph.pt             (section 4, copy of graph.pt)
  data/graph/graph_nodes.csv / graph_edges.csv  (section 4, copies of nodes/edges.csv)
  data/graph/graph_validation.json              (section 4, recomputed checks)

Provenance is recorded in each manifest: these files are derived from the
live enrichment run of 2026-12-11 recorded in enrichment_manifest.json.
"""
import csv, json, shutil, sys
from collections import Counter, defaultdict, deque
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.common import ROOT, resolve, utc_now, write_json


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def classify(a, b, seeds):
    sa, sb = a in seeds, b in seeds
    return "seed-seed" if sa and sb else ("seed-intermediate" if sa or sb else "intermediate-intermediate")


def main():
    enriched = resolve("data/enriched")
    graph_dir = resolve("data/graph")
    manifest = json.loads((enriched / "enrichment_manifest.json").read_text())
    seeds = {r["gene_symbol"].upper() for r in read_csv(resolve("data/seed_cancer_genes.csv"))}
    proteins = read_csv(enriched / "proteins.csv")
    functional = read_csv(enriched / "string_interactions.csv")
    physical = read_csv(enriched / "string_physical_interactions.csv")

    # ---- intermediate proteins with connection statistics
    stats = defaultdict(lambda: {"n_functional": 0, "n_physical": 0, "seed_partners": set(), "max_score_1000": 0})
    for rows, key in ((functional, "n_functional"), (physical, "n_physical")):
        for r in rows:
            for g in (r["gene_a"], r["gene_b"]):
                s = stats[g.upper()]
                s[key] += 1
                s["max_score_1000"] = max(s["max_score_1000"], int(float(r.get("combined_score_1000") or 0)))
            for g, other in ((r["gene_a"], r["gene_b"]), (r["gene_b"], r["gene_a"])):
                if other.upper() in seeds:
                    stats[g.upper()]["seed_partners"].add(other.upper())
    inter = []
    for r in proteins:
        if str(r.get("is_seed")).lower() == "true":
            continue
        s = stats[r["gene_symbol"].upper()]
        inter.append({
            "gene_symbol": r["gene_symbol"], "string_id": r["string_id"],
            "discovered_round": r.get("discovered_round", ""), "node_origin": r.get("node_origin", ""),
            "n_functional_interactions": s["n_functional"], "n_physical_interactions": s["n_physical"],
            "n_seed_partners": len(s["seed_partners"]), "seed_partners": ";".join(sorted(s["seed_partners"])),
            "max_combined_score_1000": s["max_score_1000"],
        })
    inter.sort(key=lambda x: (-x["n_seed_partners"], x["gene_symbol"]))
    with open(enriched / "intermediate_proteins.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(inter[0])); w.writeheader(); w.writerows(inter)

    expansion = {
        "derived_at": utc_now(),
        "provenance": ("Derived from the existing live enrichment outputs (enrichment run 2026-12-11, "
                       "data/enriched/enrichment_manifest.json). No new API requests were made by this script."),
        "parameters": manifest.get("configuration", {}),
        "n_seed_genes": manifest.get("n_seed_genes"),
        "n_total_genes_after_expansion": manifest.get("n_total_genes_after_expansion"),
        "n_new_proteins_discovered": manifest.get("apis", {}).get("STRING", {}).get("new_proteins_discovered"),
        "functional_interactions": {
            "total": len(functional),
            "by_endpoint_class": dict(Counter(classify(r["gene_a"].upper(), r["gene_b"].upper(), seeds) for r in functional)),
            "self_interactions": sum(1 for r in functional if r["gene_a"].upper() == r["gene_b"].upper()),
            "duplicate_undirected_pairs": len(functional) - len({tuple(sorted((r["gene_a"], r["gene_b"]))) for r in functional}),
        },
        "physical_interactions": {
            "total": len(physical),
            "by_endpoint_class": dict(Counter(classify(r["gene_a"].upper(), r["gene_b"].upper(), seeds) for r in physical)),
            "self_interactions": sum(1 for r in physical if r["gene_a"].upper() == r["gene_b"].upper()),
        },
        "intermediate_proteins_file": "intermediate_proteins.csv",
        "n_intermediate_proteins": len(inter),
        "string_source_block": manifest.get("apis", {}).get("STRING", {}),
        "notes": [
            "STRING scores are functional/physical association evidence, not causal relationships.",
            "Expansion uses interaction_partners rounds (config string_rounds, default 1) plus a network completion step over all known proteins; see src/enrichment/string_db.py and pipeline.py.",
        ],
    }
    write_json(enriched / "network_expansion_manifest.json", expansion)

    # ---- graph deliverables (copies + recomputed validation)
    shutil.copyfile(graph_dir / "nodes.csv", graph_dir / "graph_nodes.csv")
    shutil.copyfile(graph_dir / "edges.csv", graph_dir / "graph_edges.csv")
    try:
        import torch
        g = torch.load(graph_dir / "graph.pt", map_location="cpu", weights_only=False)
        torch.save(g, graph_dir / "heterogeneous_graph.pt")
        ser = "re-saved from existing data/graph/graph.pt (same node_index/edge_index_dict content)"
    except Exception as e:  # graph.pt copy still preserves the tensor graph
        shutil.copyfile(graph_dir / "graph.pt", graph_dir / "heterogeneous_graph.pt")
        ser = f"copied from data/graph/graph.pt (re-save failed: {type(e).__name__}: {e})"
    nodes = read_csv(graph_dir / "nodes.csv"); edges = read_csv(graph_dir / "edges.csv")
    node_ids = [r["node_id"] for r in nodes]; idset = set(node_ids)
    degree = Counter()
    adj = defaultdict(set)
    for e in edges:
        degree[e["source"]] += 1; degree[e["target"]] += 1
        if e["relation"] in ("protein_association", "physical_interaction"):
            adj[e["source"]].add(e["target"]); adj[e["target"]].add(e["source"])
    seen, comps = set(), []
    for n in adj:
        if n in seen: continue
        q, seen_add, sz = deque([n]), seen.add(n), 0
        seen.add(n)
        while q:
            x = q.popleft(); sz += 1
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); q.append(y)
        comps.append(sz)
    def bad_score(e):
        try:
            raw = float(e["score_raw"]); return not (0.0 <= raw <= 1.0)
        except Exception:
            return e["score_raw"] not in ("", None)
    validation = {
        "computed_at": utc_now(),
        "provenance": "Recomputed from data/graph/nodes.csv and edges.csv by scripts/export_graph_deliverables.py.",
        "n_nodes": len(nodes), "n_edges": len(edges),
        "duplicate_node_ids": len(nodes) - len(idset),
        "duplicate_edge_ids": len(edges) - len({e["edge_id"] for e in edges}),
        "edges_with_invalid_endpoint_refs": sum(1 for e in edges if e["source"] not in idset or e["target"] not in idset),
        "nodes_missing_id": sum(1 for r in nodes if not r["node_id"].strip()),
        "edges_with_invalid_score": sum(1 for e in edges if bad_score(e)),
        "isolated_nodes_degree_zero": sorted(r["node_id"] for r in nodes if degree[r["node_id"]] == 0)[:50],
        "n_isolated_nodes": sum(1 for r in nodes if degree[r["node_id"]] == 0),
        "protein_graph_components": {"n_components": len(comps), "largest_sizes": sorted(comps, reverse=True)[:5]},
        "gene_nodes_without_entrez_id": sorted(r["node_id"] for r in nodes if r["node_type"] != "pathway" and not r.get("entrez_id", "").strip()),
        "nodes_by_type": dict(Counter(r["node_type"] for r in nodes)),
        "edges_by_relation": dict(Counter(e["relation"] for e in edges)),
        "direction_counts": dict(Counter(e["direction"] for e in edges)),
        "sign_counts": dict(Counter(e["sign"] for e in edges)),
        "serialized_tensor_graph": "heterogeneous_graph.pt",
        "serialization_note": ser,
        "builder_validation": json.loads((graph_dir / "graph_metadata.json").read_text()).get("validation"),
    }
    write_json(graph_dir / "graph_validation.json", validation)
    print(f"intermediate_proteins: {len(inter)} rows")
    print("wrote data/enriched/intermediate_proteins.csv, network_expansion_manifest.json")
    print("wrote data/graph/heterogeneous_graph.pt, graph_nodes.csv, graph_edges.csv, graph_validation.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
