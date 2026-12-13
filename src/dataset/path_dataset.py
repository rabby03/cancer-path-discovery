"""Path-level dataset. Each sample is ONE candidate path rendered as a small
heterogeneous graph: ordered gene nodes + pathway-context nodes, evidence-carrying
edges (both traversal directions), and a path-level context vector.

Separation: model inputs = x_gene, x_path, edge_*, ctx.  `label` and `meta`
are never fed to the model (meta holds IDs / genes for splitting & evaluation)."""
from __future__ import annotations
import math
from collections import defaultdict

import numpy as np
import pandas as pd
import torch

from src.graph.builder import CHANNELS, GENE_NODE_TYPES

RELATIONS = ["protein_association", "physical_interaction", "regulates", "member_of", "participates_in"]
REL_ID = {r: i for i, r in enumerate(RELATIONS)}
ROLES = ["oncogene", "tumor_suppressor", "unknown"]
GTYPES = ["protein-coding", "ncRNA", "pseudo", "other", "missing"]
SIGNS = ["unknown", "activation", "inhibition"]

GENE_FEATURES = (["is_seed"] + [f"role_{r}" for r in ROLES] + [f"gtype_{g}" for g in GTYPES] +
                 ["has_entrez", "has_ensembl", "has_summary_or_name", "log_degree", "mean_assoc_score",
                  "is_source", "is_target", "is_intermediate", "rel_position"])
GENE_METADATA_COLS = [i for i, n in enumerate(GENE_FEATURES)
                      if n.startswith(("role_", "gtype_")) or n in ("has_entrez", "has_ensembl", "has_summary_or_name")]
PATHWAY_FEATURES = ["log_size", "has_name", "coverage_fraction"]
EDGE_FEATURES = (["score"] + [f"ch_{c}" for c in CHANNELS] +
                 ["score_present", "direction_known", "is_reverse"] + [f"sign_{s}" for s in SIGNS])
STRING_COLS = [0] + list(range(1, 1 + len(CHANNELS))) + [1 + len(CHANNELS)]   # score, channels, score_present
CTX_BASE = ["length", "log_n_pathways", "mean_score", "min_score", "evidence_completeness",
            "direction_known_fraction", "has_pathway", "has_cancer_type"]
ABLATIONS = ("no_string", "no_reactome", "no_gene_metadata", "no_gene_role", "no_edge_evidence",
             "no_path_context", "no_relation", "no_message_passing")


def _gtype(x: str) -> str:
    x = (x or "").lower()
    if not x:
        return "missing"
    if x == "protein-coding":
        return "protein-coding"
    if "rna" in x:
        return "ncRNA"
    if "pseudo" in x:
        return "pseudo"
    return "other"


class GraphStats:
    """Graph-wide node statistics used as (label-free) node features."""
    def __init__(self, nodes: pd.DataFrame, edges: pd.DataFrame):
        self.nodes = nodes.set_index("node_id").to_dict("index")
        deg, ssum = defaultdict(int), defaultdict(float)
        self.pw_size = defaultdict(int)
        for r in edges.to_dict("records") if len(edges) else []:
            if r["relation"] in ("protein_association", "physical_interaction", "regulates"):
                for n in (r["source"], r["target"]):
                    deg[n] += 1
                    if r["score_1000"] not in ("", None):
                        ssum[n] += float(r["score_1000"]) / 1000
            elif r["relation"] == "member_of":
                self.pw_size[r["target"]] += 1
        self.deg, self.ssum = deg, ssum


def _edge_vec(hop_edge: dict | None, reverse: bool, sign: str, direction_known: bool):
    v = np.zeros(len(EDGE_FEATURES), dtype=np.float32)
    if hop_edge is not None:
        s = hop_edge["score_1000"]
        if s not in ("", None) and not (isinstance(s, float) and math.isnan(s)):
            v[0] = float(s) / 1000.0
            v[1 + len(CHANNELS)] = 1.0
        ch = hop_edge["evidence_channels"]
        if isinstance(ch, str):
            import json; ch = json.loads(ch or "{}")
        for i, c in enumerate(CHANNELS):
            if ch.get(c) is not None:
                v[1 + i] = float(ch[c])
    o = 2 + len(CHANNELS)
    v[o] = 1.0 if direction_known else 0.0
    v[o + 1] = 1.0 if reverse else 0.0
    v[o + 2 + SIGNS.index(sign if sign in SIGNS else "unknown")] = 1.0
    return v


def build_sample(path: dict, stats: GraphStats, edge_lookup: dict, cancer_vocab=(), label=None) -> dict:
    nodes = path["nodes"]; L = len(nodes)
    xg = np.zeros((L, len(GENE_FEATURES)), dtype=np.float32)
    for i, n in enumerate(nodes):
        info = stats.nodes[n]
        f = {name: 0.0 for name in GENE_FEATURES}
        f["is_seed"] = float(str(info["is_seed"]) == "True")
        role = info["cancer_role"] if info["cancer_role"] in ROLES else "unknown"
        f[f"role_{role}"] = 1.0
        f[f"gtype_{_gtype(info['gene_type'])}"] = 1.0
        f["has_entrez"] = float(bool(info["entrez_id"])); f["has_ensembl"] = float(bool(info["ensembl_id"]))
        f["has_summary_or_name"] = float(bool(info["gene_name"]))
        d = stats.deg.get(n, 0)
        f["log_degree"] = math.log1p(d); f["mean_assoc_score"] = stats.ssum.get(n, 0.0) / d if d else 0.0
        f["is_source"], f["is_target"] = float(i == 0), float(i == L - 1)
        f["is_intermediate"] = float(0 < i < L - 1); f["rel_position"] = i / max(L - 1, 1)
        xg[i] = [f[k] for k in GENE_FEATURES]
    pws = path["pathways"]
    xp = np.zeros((len(pws), len(PATHWAY_FEATURES)), dtype=np.float32)
    src, dst, rel, ea = [], [], [], []
    for j, p in enumerate(pws):
        info = stats.nodes[p]
        cov = len(path["pathway_coverage"].get(p, []))
        xp[j] = [math.log1p(stats.pw_size.get(p, 0)), float(bool(info["pathway_name"])), cov / L]
    for k, h in enumerate(path["edges"]):
        a, b = k, k + 1
        for eid in h["edge_ids"]:
            e = edge_lookup[eid]
            directed = e["direction"] == "source_to_target"
            fwd = e["source"] == nodes[k]          # path orientation agrees with stored edge orientation
            for (s_, t_, path_fwd) in ((a, b, True), (b, a, False)):
                rev = (fwd != path_fwd) if directed else False
                src.append(s_); dst.append(t_); rel.append(REL_ID[e["relation"]])
                ea.append(_edge_vec(e, rev, e["sign"], directed))
    member = edge_lookup.get("__member__", {})
    for j, p in enumerate(pws):
        for gi, n in enumerate(nodes):
            if (n, p) in member:
                for (s_, t_, rev) in ((gi, L + j, False), (L + j, gi, True)):
                    src.append(s_); dst.append(t_); rel.append(REL_ID["member_of"])
                    ea.append(_edge_vec(None, rev, "unknown", True))
    scores = [s for s in path["edge_confidences"] if s is not None]
    ctx = [path["path_length"] / 10.0, math.log1p(len(pws)), (np.mean(scores) / 1000 if scores else 0.0),
           (min(scores) / 1000 if scores else 0.0), path["evidence_completeness"], path["direction_known_fraction"],
           float(bool(pws)), float(path.get("cancer_context") is not None)]
    ctx += [float(path.get("cancer_context") == c) for c in cancer_vocab]
    return {"x_gene": torch.tensor(xg), "x_path": torch.tensor(xp), "edge_index": torch.tensor([src, dst], dtype=torch.long),
            "edge_rel": torch.tensor(rel, dtype=torch.long),
            "edge_attr": torch.tensor(np.array(ea), dtype=torch.float32).reshape(len(ea), len(EDGE_FEATURES)),
            "ctx": torch.tensor(ctx, dtype=torch.float32),
            "label": -1 if label is None else int(label),
            "meta": {"path_id": path["path_id"], "source_gene": path["source_gene"], "target_gene": path["target_gene"],
                     "gene_symbols": path["gene_symbols"], "evidence_ids": path["evidence_database_ids"],
                     "nodes": path["nodes"], "path_length": path["path_length"]}}


def build_samples(paths: list[dict], nodes: pd.DataFrame, edges: pd.DataFrame, labels: dict | None = None,
                  cancer_vocab=()) -> list[dict]:
    stats = GraphStats(nodes, edges)
    lookup = {r["edge_id"]: r for r in edges.to_dict("records")}
    lookup["__member__"] = {(r["source"], r["target"]): r for r in edges[edges["relation"] == "member_of"].to_dict("records")} if len(edges) else {}
    return [build_sample(p, stats, lookup, cancer_vocab, (labels or {}).get(p["path_id"])) for p in paths]


def feature_dims(cancer_vocab=()):
    return {"gene_dim": len(GENE_FEATURES), "path_dim": len(PATHWAY_FEATURES), "edge_dim": len(EDGE_FEATURES),
            "ctx_dim": len(CTX_BASE) + len(cancer_vocab), "n_rel": len(RELATIONS)}


def apply_ablation(s: dict, flags: dict | None) -> dict:
    """Return a copy with ablation masks applied (inputs only; labels untouched).
    ``no_message_passing`` has no dataset-level mask: it is honoured by the trainer
    (model built with num_layers=0)."""
    if not flags:
        return s
    s = dict(s)
    if flags.get("no_gene_metadata"):
        x = s["x_gene"].clone(); x[:, GENE_METADATA_COLS] = 0; s["x_gene"] = x
    if flags.get("no_gene_role"):
        x = s["x_gene"].clone(); x[:, [GENE_FEATURES.index(f"role_{r}") for r in ROLES]] = 0; s["x_gene"] = x
    if flags.get("no_edge_evidence"):
        a = s["edge_attr"].clone(); a[:] = 0; s["edge_attr"] = a
    if flags.get("no_path_context"):
        c = s["ctx"].clone(); c[:] = 0; s["ctx"] = c
    if flags.get("no_string"):
        a = s["edge_attr"].clone(); a[:, STRING_COLS] = 0; s["edge_attr"] = a
        c = s["ctx"].clone(); c[[2, 3]] = 0; s["ctx"] = c          # mean/min score
        x = s["x_gene"].clone(); x[:, GENE_FEATURES.index("mean_assoc_score")] = 0; s["x_gene"] = x
    if flags.get("no_reactome"):
        L = s["x_gene"].shape[0]
        keep = (s["edge_index"] < L).all(0) & (s["edge_rel"] != REL_ID["member_of"])
        s["edge_index"], s["edge_rel"], s["edge_attr"] = s["edge_index"][:, keep], s["edge_rel"][keep], s["edge_attr"][keep]
        s["x_path"] = s["x_path"][:0]
        c = s["ctx"].clone(); c[[1, 6]] = 0; s["ctx"] = c
    return s


class PathDataset(torch.utils.data.Dataset):
    def __init__(self, samples: list[dict], ablation: dict | None = None):
        self.samples, self.ablation = samples, ablation

    def __len__(self):
        return len(self.samples)

    def __getitem__(self, i):
        return apply_ablation(self.samples[i], self.ablation)

    @property
    def path_ids(self):
        return [s["meta"]["path_id"] for s in self.samples]

    def save(self, path):
        torch.save({"samples": self.samples, "path_ids": self.path_ids}, path)

    @classmethod
    def load(cls, path, ablation=None):
        d = torch.load(path, weights_only=False)
        ds = cls(d["samples"], ablation)
        assert ds.path_ids == d["path_ids"], "sample identity changed on reload"
        return ds


def collate(batch: list[dict]) -> dict:
    """Batch variable-size path graphs. Node order: all gene nodes, then all pathway nodes."""
    ng = [b["x_gene"].shape[0] for b in batch]; npw = [b["x_path"].shape[0] for b in batch]
    G = sum(ng); g_off = np.concatenate([[0], np.cumsum(ng)[:-1]]); p_off = np.concatenate([[0], np.cumsum(npw)[:-1]])
    ei, er, ea, gb, pb, src_i, tgt_i = [], [], [], [], [], [], []
    for i, b in enumerate(batch):
        e = b["edge_index"].clone(); L = ng[i]
        is_g = e < L
        e = torch.where(is_g, e + int(g_off[i]), e - L + G + int(p_off[i]))
        ei.append(e); er.append(b["edge_rel"]); ea.append(b["edge_attr"])
        gb.append(torch.full((L,), i, dtype=torch.long)); pb.append(torch.full((npw[i],), i, dtype=torch.long))
        src_i.append(int(g_off[i])); tgt_i.append(int(g_off[i]) + L - 1)
    return {"x_gene": torch.cat([b["x_gene"] for b in batch]), "x_path": torch.cat([b["x_path"] for b in batch]),
            "edge_index": torch.cat(ei, 1), "edge_rel": torch.cat(er), "edge_attr": torch.cat(ea),
            "gene_batch": torch.cat(gb), "path_batch": torch.cat(pb), "source_idx": torch.tensor(src_i),
            "target_idx": torch.tensor(tgt_i), "ctx": torch.stack([b["ctx"] for b in batch]),
            "label": torch.tensor([b["label"] for b in batch]), "num_graphs": len(batch),
            "meta": [b["meta"] for b in batch]}
