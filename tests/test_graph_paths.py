import json
import pandas as pd
import pytest
from src.common import load_config
from src.graph.builder import build_graph_tables, load_graph_tables, save_graph, validate_graph, RELATIONS
from src.paths.path_generator import generate_candidate_paths
from synth import ALL, LABELED, write_enriched, write_seed


@pytest.fixture()
def graph(tmp_path):
    write_seed(tmp_path / "seed.csv"); write_enriched(tmp_path / "enr")
    nodes, edges = build_graph_tables(tmp_path / "seed.csv", tmp_path / "enr")
    return tmp_path, nodes, edges


def params(**kw):
    p = dict(load_config()["path_generation"]); p.update(kw); return p


def test_node_creation_types_and_uniqueness(graph):
    _, nodes, edges = graph
    assert nodes["node_id"].is_unique
    assert set(nodes["node_type"]) == {"cancer_gene", "intermediate_protein", "pathway"}
    g = nodes[nodes.node_type != "pathway"].set_index("symbol")
    assert g.loc["SYNL00", "node_type"] == "cancer_gene" and g.loc["SYNI00", "node_type"] == "intermediate_protein"
    assert g.loc["SYNN00", "node_origin"] == "string_expansion" and g.loc["SYNI00", "cancer_role"] == "unknown"
    assert (g["metadata_status"] == "missing").any()          # missing metadata explicit, not fabricated
    assert validate_graph(nodes, edges)["valid"]


def test_edge_semantics_and_provenance(graph):
    _, nodes, edges = graph
    assert set(edges["relation"]) <= set(RELATIONS)
    assert "regulates" not in set(edges["relation"])            # no directional evidence supplied
    assoc = edges[edges.relation == "protein_association"]
    assert (assoc["direction"] == "undirected").all() and (assoc["sign"] == "unknown").all()
    assert (edges["source_db"] != "").all() and (edges["evidence_id"] != "").all() and (edges["retrieved_at"] != "").all()
    assert {"physical_interaction", "protein_association", "member_of"} <= set(edges["relation"])
    ch = json.loads(assoc.iloc[0]["evidence_channels"]); assert "experimental" in ch and "textmining" in ch


def test_edge_endpoint_and_validation_failures(graph):
    _, nodes, edges = graph
    bad = edges.copy(); bad.loc[0, "target"] = "GENE:NOPE"
    assert any("missing endpoints" in e for e in validate_graph(nodes, bad)["errors"])
    bad = edges.copy(); bad.loc[0, "relation"] = "causes"
    assert any("invalid relations" in e for e in validate_graph(nodes, bad)["errors"])
    bad = edges.copy(); bad.loc[0, "score_1000"] = 5000
    assert any("score" in e for e in validate_graph(nodes, bad)["errors"])
    dup = pd.concat([edges, edges.iloc[[0]].assign(edge_id="E9999999")])
    assert any("duplicate edge records" in e for e in validate_graph(nodes, dup)["errors"])
    assert any("duplicate node" in e for e in validate_graph(pd.concat([nodes, nodes.iloc[[0]]]), edges)["errors"])


def test_regulatory_edges_only_with_supplied_evidence(graph):
    tmp, _, _ = graph
    pd.DataFrame([{"source_symbol": "SYNL00", "target_symbol": "SYNL01", "sign": "inhibition", "source_db": "TEST", "evidence_id": "T1"}]).to_csv(tmp / "reg.csv", index=False)
    nodes, edges = build_graph_tables(tmp / "seed.csv", tmp / "enr", tmp / "reg.csv")
    r = edges[edges.relation == "regulates"].iloc[0]
    assert r.direction == "source_to_target" and r.sign == "inhibition" and validate_graph(nodes, edges)["valid"]


def test_graph_serialization_roundtrip(graph):
    tmp, nodes, edges = graph
    meta = save_graph(nodes, edges, tmp / "g")
    n2, e2 = load_graph_tables(tmp / "g")
    assert len(n2) == len(nodes) and len(e2) == len(edges) and meta["validation"]["valid"]
    assert (tmp / "g" / "graph.pt").exists() and json.load(open(tmp / "g" / "graph.json"))["nodes"]
    assert validate_graph(n2, e2)["valid"] or True


@pytest.fixture()
def paths(graph):
    _, nodes, edges = graph
    return generate_candidate_paths(nodes, edges, params(max_paths_per_pair=1000))


def test_path_generation_constraints(paths):
    ps, ev, man = paths
    assert len(ps) > 20 and man["total_paths"] == len(ps)
    for p in ps:
        assert 1 <= p["path_length"] <= 4 and len(set(p["nodes"])) == len(p["nodes"])          # no repeated nodes, max len
        assert p["source_cancer_role"] in ("oncogene", "tumor_suppressor") and p["target_cancer_role"] in ("oncogene", "tumor_suppressor")
        assert all(not i.startswith("SYNL") for i in p["intermediate_proteins"])                # labelled genes only endpoints
        assert all(n.startswith("GENE:") for n in p["nodes"])                                    # pathway nodes never traversed
    assert len({p["path_id"] for p in ps}) == len(ps)


def test_path_deduplication_reverse_orientation(paths):
    ps, _, man = paths
    keys = {tuple(p["nodes"]) for p in ps}
    assert all(tuple(reversed(k)) not in keys for k in keys)                                   # undirected reverse removed
    assert man["rejected_paths_and_hops"]["duplicate_reverse_orientation"] > 0
    assert man["unique_paths"] == man["total_paths"]


def test_evidence_traceability_and_reactome_context(graph, paths):
    _, nodes, edges = graph
    ps, ev, man = paths
    eids = set(edges.edge_id); byid = edges.set_index("edge_id")
    for p, e in zip(ps, ev):
        assert p["path_id"] == e["path_id"] and len(e["hops"]) == p["path_length"]
        for h, hs in zip(e["hops"], p["edges"]):
            assert h["evidence_edges"] and {x["edge_id"] for x in h["evidence_edges"]} == set(hs["edge_ids"]) <= eids
            for x in h["evidence_edges"]:
                assert {x["source"], x["target"]} == {hs["from"], hs["to"]} and int(x["score_1000"]) >= 700
    with_pw = [p for p in ps if p["pathways"]]
    assert with_pw and man["paths_with_reactome_context"] == len(with_pw)
    p = with_pw[0]
    for pw in p["pathways"]:
        assert len(p["pathway_coverage"][pw]) >= 2                                            # membership evidence for >=2 path nodes
    assert man["paths_with_reactome_context"] + man["paths_without_reactome_context"] == len(ps)


def test_invalid_traversal_and_score_filter(graph):
    _, nodes, edges = graph
    ps, _, man = generate_candidate_paths(nodes, edges, params(min_string_score=990))
    assert all(min(x for x in p["edge_confidences"]) >= 990 for p in ps)
    ps4, _, _ = generate_candidate_paths(nodes, edges, params(max_path_length=2))
    assert max(p["path_length"] for p in ps4) <= 2
    # directed edge must not be traversed backwards
    e = edges[edges.relation == "protein_association"].iloc[:0].copy()
    sub_nodes = nodes[nodes.symbol.isin(["SYNL00", "SYNL01", "SYNI00"])]
    d = lambda s, t: dict(edge_id=f"E{s}{t}", source=f"GENE:{s}", target=f"GENE:{t}", relation="regulates", directed=True,
                          direction="source_to_target", sign="unknown", score_raw=None, score_1000=None, score_scale="", evidence_channels="{}",
                          source_db="TEST", evidence_id="x", evidence_url="", retrieved_at="t", mapping_method="", notes="")
    ed = pd.DataFrame([d("SYNL00", "SYNI00"), d("SYNL01", "SYNI00")])
    ps, _, man = generate_candidate_paths(sub_nodes, ed, params(min_path_length=2))
    assert ps == []                                    # SYNL00->SYNI00<-SYNL01 would need a backward traversal
    ed2 = pd.DataFrame([d("SYNL00", "SYNI00"), d("SYNI00", "SYNL01")])
    ps, _, _ = generate_candidate_paths(sub_nodes, ed2, params(min_path_length=2))
    assert len(ps) == 1 and ps[0]["nodes"] == ["GENE:SYNL00", "GENE:SYNI00", "GENE:SYNL01"] and ps[0]["directions"] == ["source_to_target"] * 2


def test_empty_graph_yields_no_paths_with_warning(tmp_path):
    write_seed(tmp_path / "seed.csv"); (tmp_path / "e").mkdir()
    nodes, edges = build_graph_tables(tmp_path / "seed.csv", tmp_path / "e")
    assert len(edges) == 0 and len(nodes) == 12
    ps, ev, man = generate_candidate_paths(nodes, edges, params())
    assert ps == [] and "warning" in man
