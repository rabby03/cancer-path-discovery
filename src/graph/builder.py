"""Heterogeneous molecular graph: gene/protein + pathway nodes, evidence-carrying edges.

Node types : cancer_gene | intermediate_protein | pathway   (extensible: add to NODE_TYPES)
Relations  : protein_association (STRING functional, undirected)
             physical_interaction (STRING *physical* subnetwork only)
             regulates (only from user-supplied directional evidence file)
             member_of (gene -> Reactome pathway)
             participates_in (schema-supported; no source currently populates it)
Unknown direction / sign stay 'unknown'/'undirected'."""
from __future__ import annotations
import json
from pathlib import Path

import pandas as pd

from src.common import SOFTWARE_VERSION, software_versions, utc_now, write_json

NODE_TYPES = ["cancer_gene", "intermediate_protein", "pathway"]
GENE_NODE_TYPES = {"cancer_gene", "intermediate_protein"}
RELATIONS = ["protein_association", "physical_interaction", "regulates", "member_of", "participates_in"]
DIRECTIONS = {"undirected", "source_to_target", "unknown"}
SIGNS = {"unknown", "activation", "inhibition"}
KNOWN_ROLES = {"oncogene", "tumor_suppressor"}
NODE_COLS = ["node_id", "node_type", "symbol", "entrez_id", "ensembl_id", "gene_name", "gene_type", "cancer_role",
             "label_source", "label_confidence", "is_seed", "node_origin", "discovered_round", "string_id",
             "cancer_type", "metadata_status", "pathway_name", "species", "pathway_url", "evidence_source",
             "retrieved_at"]
EDGE_COLS = ["edge_id", "source", "target", "relation", "directed", "direction", "sign", "score_raw",
             "score_1000", "score_scale", "evidence_channels", "source_db", "evidence_id", "evidence_url",
             "retrieved_at", "mapping_method", "notes"]
CHANNELS = ["neighborhood", "fusion", "cooccurrence", "coexpression", "experimental", "database", "textmining"]
STRING_SCALE = "STRING raw 0-1 float (score_1000 = round(1000*raw)); association confidence, not probability/causality"


def gid(sym: str) -> str:
    return f"GENE:{sym.upper()}"


def pid(stid: str) -> str:
    return f"PATHWAY:{stid}"


def _read(path: Path) -> pd.DataFrame:
    if path.exists() and path.stat().st_size > 0:
        try:
            return pd.read_csv(path, dtype=str).fillna("")
        except pd.errors.EmptyDataError:
            pass
    return pd.DataFrame()


def _string_edges(df: pd.DataFrame, relation: str, min_score_1000: int = 0) -> list[dict]:
    rows = []
    for r in df.to_dict("records"):
        s = float(r["combined_score"])
        if round(s * 1000) < min_score_1000:
            continue
        a, b = sorted([gid(r["gene_a"]), gid(r["gene_b"])])
        ch = {c: (float(r[f"score_{c}"]) if r.get(f"score_{c}", "") != "" else None) for c in CHANNELS}
        ia, ib = (r["string_id_a"], r["string_id_b"]) if gid(r["gene_a"]) == a else (r["string_id_b"], r["string_id_a"])
        rows.append({"source": a, "target": b, "relation": relation, "directed": False, "direction": "undirected",
                     "sign": "unknown", "score_raw": s, "score_1000": int(round(s * 1000)),
                     "score_scale": STRING_SCALE, "evidence_channels": json.dumps(ch), "source_db": "STRING",
                     "evidence_id": f"{ia}|{ib}", "evidence_url": f"https://string-db.org/network/{ia}",
                     "retrieved_at": r.get("retrieved_at", ""), "mapping_method": f"STRING_{r.get('network_type', '')}",
                     "notes": ""})
    return rows


def build_graph_tables(seed_csv, enriched_dir, regulatory_csv=None, physical_min_score=0, now: str | None = None):
    """Return (nodes_df, edges_df). Never fabricates records: absent files => absent edges."""
    enriched_dir = Path(enriched_dir)
    seeds = pd.read_csv(seed_csv, dtype=str).fillna("")
    meta = _read(enriched_dir / "gene_metadata.csv")
    prot = _read(enriched_dir / "proteins.csv")
    sf = _read(enriched_dir / "string_interactions.csv")
    sp = _read(enriched_dir / "string_physical_interactions.csv")
    rp = _read(enriched_dir / "reactome_pathways.csv")
    meta_i = meta.set_index("requested_symbol").to_dict("index") if len(meta) else {}

    genes: dict[str, dict] = {}
    for r in seeds.to_dict("records"):
        genes[r["gene_symbol"].upper()] = {"symbol": r["gene_symbol"], "cancer_role": r["cancer_role"] or "unknown",
            "label_source": r["label_source"], "label_confidence": r["label_confidence"],
            "is_seed": str(r["is_seed"]).lower() == "true", "node_origin": "seed", "discovered_round": 0}
    for r in prot.to_dict("records") if len(prot) else []:
        k = r["gene_symbol"].upper()
        if k not in genes:
            genes[k] = {"symbol": r["gene_symbol"], "cancer_role": "unknown", "label_source": "none",
                        "label_confidence": "not_applicable", "is_seed": False, "node_origin": "string_expansion",
                        "discovered_round": int(r.get("discovered_round") or 1)}
        genes[k]["string_id"] = r.get("string_id", "")
    for df in (sf, sp):
        for r in df.to_dict("records") if len(df) else []:
            for g, i in ((r["gene_a"], r["string_id_a"]), (r["gene_b"], r["string_id_b"])):
                k = g.upper()
                if k not in genes:
                    genes[k] = {"symbol": g, "cancer_role": "unknown", "label_source": "none",
                                "label_confidence": "not_applicable", "is_seed": False,
                                "node_origin": "string_expansion", "discovered_round": 1}
                genes[k].setdefault("string_id", i)
    for r in rp.to_dict("records") if len(rp) else []:
        genes.setdefault(r["gene_symbol"].upper(), None)
    genes = {k: v for k, v in genes.items() if v is not None}

    node_rows = []
    for k, g in sorted(genes.items()):
        m = meta_i.get(g["symbol"])
        ntype = "cancer_gene" if g["cancer_role"] in KNOWN_ROLES else "intermediate_protein"
        node_rows.append({"node_id": gid(g["symbol"]), "node_type": ntype, "symbol": g["symbol"],
            "entrez_id": m["entrez_id"] if m else "", "ensembl_id": m["ensembl_id"] if m else "",
            "gene_name": m["gene_name"] if m else "", "gene_type": m["gene_type"] if m else "",
            "cancer_role": g["cancer_role"], "label_source": g["label_source"],
            "label_confidence": g["label_confidence"], "is_seed": g["is_seed"], "node_origin": g["node_origin"],
            "discovered_round": g["discovered_round"], "string_id": g.get("string_id", ""), "cancer_type": "",
            "metadata_status": "retrieved" if m else "missing", "evidence_source": "MyGene.info" if m else "",
            "retrieved_at": m["retrieved_at"] if m else ""})
    edges = _string_edges(sf, "protein_association", 0) if len(sf) else []
    if len(sp):
        edges += _string_edges(sp, "physical_interaction", physical_min_score)
    if len(rp):
        for stid, grp in rp.groupby("reactome_id"):
            f = grp.iloc[0]
            node_rows.append({"node_id": pid(stid), "node_type": "pathway", "symbol": "", "pathway_name": f["pathway_name"],
                              "species": f["species"], "pathway_url": f["pathway_url"], "evidence_source": "Reactome",
                              "retrieved_at": f["retrieved_at"], "metadata_status": "retrieved"})
        for r in rp.to_dict("records"):
            edges.append({"source": gid(r["gene_symbol"]), "target": pid(r["reactome_id"]), "relation": "member_of",
                          "directed": True, "direction": "source_to_target", "sign": "unknown", "score_raw": None,
                          "score_1000": None, "score_scale": "not_applicable", "evidence_channels": "{}",
                          "source_db": "Reactome", "evidence_id": r["reactome_id"], "evidence_url": r["pathway_url"],
                          "retrieved_at": r["retrieved_at"], "mapping_method": r["mapping_method"], "notes": ""})
    if regulatory_csv and Path(regulatory_csv).exists():
        reg = pd.read_csv(regulatory_csv, dtype=str).fillna("")
        need = {"source_symbol", "target_symbol", "sign", "source_db", "evidence_id"}
        if not need <= set(reg.columns):
            raise ValueError(f"regulatory evidence file needs columns {sorted(need)}")
        for r in reg.to_dict("records"):
            sign = r["sign"].lower() if r["sign"].lower() in SIGNS else "unknown"
            edges.append({"source": gid(r["source_symbol"]), "target": gid(r["target_symbol"]), "relation": "regulates",
                          "directed": True, "direction": "source_to_target", "sign": sign, "score_raw": None,
                          "score_1000": None, "score_scale": "not_applicable", "evidence_channels": "{}",
                          "source_db": r["source_db"], "evidence_id": r["evidence_id"], "evidence_url": r.get("evidence_url", ""),
                          "retrieved_at": r.get("retrieved_at", ""), "mapping_method": "user_supplied", "notes": ""})
    nodes = pd.DataFrame(node_rows).reindex(columns=NODE_COLS)
    nodes = nodes.astype(object).fillna("")
    edf = pd.DataFrame(edges).reindex(columns=EDGE_COLS[1:])
    if len(edf):
        edf = edf.sort_values(["relation", "source", "target", "source_db", "evidence_id"]).reset_index(drop=True)
    edf.insert(0, "edge_id", [f"E{i:07d}" for i in range(len(edf))])
    return nodes.reset_index(drop=True), edf


def validate_graph(nodes: pd.DataFrame, edges: pd.DataFrame) -> dict:
    errors, warnings = [], []
    if nodes["node_id"].duplicated().any():
        errors.append(f"duplicate node ids: {nodes['node_id'][nodes['node_id'].duplicated()].tolist()[:5]}")
    bad = set(nodes["node_type"]) - set(NODE_TYPES)
    if bad:
        errors.append(f"invalid node types: {sorted(bad)}")
    ids = set(nodes["node_id"])
    if len(edges):
        miss = edges[~edges["source"].isin(ids) | ~edges["target"].isin(ids)]
        if len(miss):
            errors.append(f"{len(miss)} edges with missing endpoints, e.g. {miss['edge_id'].tolist()[:3]}")
        badr = set(edges["relation"]) - set(RELATIONS)
        if badr:
            errors.append(f"invalid relations: {sorted(badr)}")
        if set(edges["direction"]) - DIRECTIONS:
            errors.append("invalid direction values")
        if set(edges["sign"]) - SIGNS:
            errors.append("invalid sign values")
        if edges["edge_id"].duplicated().any():
            errors.append("duplicate edge ids")
        sc = pd.to_numeric(edges["score_raw"], errors="coerce")
        s1 = pd.to_numeric(edges["score_1000"], errors="coerce")
        if ((sc < 0) | (sc > 1)).any() or ((s1 < 0) | (s1 > 1000)).any():
            errors.append("score outside documented range (raw 0-1, scaled 0-1000)")
        key = ["source", "target", "relation", "source_db", "evidence_id"]
        d = edges.duplicated(key)
        if d.any():
            errors.append(f"{int(d.sum())} duplicate edge records")
        und = edges[edges["direction"] == "undirected"]
        if (und["source"] > und["target"]).any():
            errors.append("undirected edges must be stored in canonical (sorted) endpoint order")
        if (edges["source_db"] == "").any() or (edges["evidence_id"] == "").any():
            errors.append("edges missing provenance (source_db/evidence_id)")
        gi = nodes.drop_duplicates("node_id").set_index("node_id")["node_type"]
        for rel, (st, dt) in {"protein_association": (GENE_NODE_TYPES, GENE_NODE_TYPES),
                              "physical_interaction": (GENE_NODE_TYPES, GENE_NODE_TYPES),
                              "regulates": (GENE_NODE_TYPES, GENE_NODE_TYPES), "member_of": (GENE_NODE_TYPES, {"pathway"})}.items():
            e = edges[edges["relation"] == rel]
            if len(e) and not (e["source"].map(gi).isin(st).all() and e["target"].map(gi).isin(dt).all()):
                errors.append(f"relation {rel} connects invalid node types")
    else:
        warnings.append("graph has no edges (no interaction evidence available)")
    g = nodes[nodes["node_type"].isin(GENE_NODE_TYPES)]
    missing_meta = int((g["metadata_status"] == "missing").sum())
    if missing_meta:
        warnings.append(f"{missing_meta} gene nodes lack MyGene metadata (kept explicit as missing)")
    return {"valid": not errors, "errors": errors, "warnings": warnings}


def graph_summary(nodes, edges) -> dict:
    return {"n_nodes": len(nodes), "nodes_by_type": nodes["node_type"].value_counts().to_dict(),
            "n_edges": len(edges), "edges_by_relation": edges["relation"].value_counts().to_dict() if len(edges) else {},
            "n_seed_genes": int(((nodes["node_type"].isin(GENE_NODE_TYPES)) & (nodes["is_seed"].astype(str) == "True")).sum()),
            "n_expanded_proteins": int((nodes["node_origin"] == "string_expansion").sum()),
            "n_pathways": int((nodes["node_type"] == "pathway").sum())}


def save_graph(nodes, edges, out_dir, extra_meta=None) -> dict:
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    nodes.to_csv(out / "nodes.csv", index=False)
    edges.to_csv(out / "edges.csv", index=False)
    write_json(out / "graph.json", {"nodes": nodes.to_dict("records"), "edges": edges.to_dict("records")})
    val = validate_graph(nodes, edges)
    meta = {"software_version": SOFTWARE_VERSION, "created_at": utc_now(), "summary": graph_summary(nodes, edges),
            "validation": val, "node_types": NODE_TYPES, "relations": RELATIONS, "software_environment": software_versions(),
            "notes": ["Protein associations are undirected STRING functional associations.",
                      "member_of edges give pathway context only.", "Unknown direction/sign preserved as unknown."]}
    if extra_meta:
        meta.update(extra_meta)
    try:
        import torch
        idx = {t: {n: i for i, n in enumerate(nodes.loc[nodes.node_type == t, "node_id"])} for t in NODE_TYPES}
        nt = nodes.set_index("node_id")["node_type"].to_dict()
        hetero = {}
        for (st, rel, dt), g in (edges.assign(_s=edges["source"].map(nt), _d=edges["target"].map(nt))
                                 .groupby(["_s", "relation", "_d"]) if len(edges) else []):
            hetero[f"{st}|{rel}|{dt}"] = torch.tensor([[idx[st][s] for s in g["source"]], [idx[dt][t] for t in g["target"]]])
        torch.save({"node_index": idx, "edge_index_dict": hetero}, out / "graph.pt")
        meta["serialized_tensor_graph"] = "graph.pt"
    except ImportError:
        meta["serialized_tensor_graph"] = None
    write_json(out / "graph_metadata.json", meta)
    return meta


def load_graph_tables(graph_dir):
    graph_dir = Path(graph_dir)
    nodes = pd.read_csv(graph_dir / "nodes.csv", dtype=str).fillna("")
    edges = pd.read_csv(graph_dir / "edges.csv", dtype=str).fillna("")
    return nodes, edges
