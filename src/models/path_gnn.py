"""Relation-aware path-level GNN (native PyTorch message passing; PyG not required).

Input  : batch of candidate-path graphs (see src/dataset/path_dataset.collate)
Layers : type-specific node encoders -> evidence/relation edge encoder ->
         L x relation-aware message passing (per-relation weights, evidence-gated messages,
         mean aggregation, residual + LayerNorm) -> path pooling
         [mean(genes), source, target, mean(pathways)] -> fusion with path context -> classifier.
Output : ONE logit per path. Probabilities are model scores, NOT causal evidence."""
from __future__ import annotations
import torch
import torch.nn as nn
import torch.nn.functional as F


def scatter_mean(x, index, n):
    out = torch.zeros(n, x.shape[1], device=x.device, dtype=x.dtype).index_add_(0, index, x)
    cnt = torch.zeros(n, device=x.device, dtype=x.dtype).index_add_(0, index, torch.ones(index.shape[0], device=x.device, dtype=x.dtype))
    return out / cnt.clamp(min=1).unsqueeze(1)


class RelationAwareLayer(nn.Module):
    def __init__(self, h, n_rel, relation_specific=True, dropout=0.2):
        super().__init__()
        self.relation_specific = relation_specific
        self.rel_lin = nn.ModuleList([nn.Linear(h, h, bias=False) for _ in range(n_rel if relation_specific else 1)])
        self.gate = nn.Linear(h, h)
        self.self_lin = nn.Linear(h, h)
        self.norm = nn.LayerNorm(h)
        self.drop = nn.Dropout(dropout)

    def forward(self, h, edge_index, edge_rel, edge_emb):
        src, dst = edge_index
        msg = torch.zeros(src.shape[0], h.shape[1], device=h.device, dtype=h.dtype)
        if self.relation_specific:
            for r, lin in enumerate(self.rel_lin):
                m = edge_rel == r
                if m.any():
                    msg[m] = lin(h[src[m]])
        else:
            msg = self.rel_lin[0](h[src])
        msg = msg * torch.sigmoid(self.gate(edge_emb))
        agg = scatter_mean(msg, dst, h.shape[0])
        return self.drop(self.norm(h + F.relu(self.self_lin(h) + agg)))


class PathGNN(nn.Module):
    def __init__(self, gene_dim, path_dim, edge_dim, ctx_dim, n_rel=5, hidden_dim=64, num_layers=3,
                 dropout=0.2, relation_specific=True):
        super().__init__()
        self.cfg = dict(gene_dim=gene_dim, path_dim=path_dim, edge_dim=edge_dim, ctx_dim=ctx_dim, n_rel=n_rel,
                        hidden_dim=hidden_dim, num_layers=num_layers, dropout=dropout, relation_specific=relation_specific)
        h = hidden_dim
        self.relation_specific = relation_specific
        self.gene_enc = nn.Sequential(nn.Linear(gene_dim, h), nn.ReLU(), nn.Linear(h, h))
        self.path_enc = nn.Sequential(nn.Linear(path_dim, h), nn.ReLU(), nn.Linear(h, h))
        self.evidence_enc = nn.Sequential(nn.Linear(edge_dim, h), nn.ReLU(), nn.Linear(h, h))
        self.rel_emb = nn.Embedding(n_rel, h)
        self.layers = nn.ModuleList([RelationAwareLayer(h, n_rel, relation_specific, dropout) for _ in range(num_layers)])
        self.ctx_enc = nn.Sequential(nn.Linear(ctx_dim, h), nn.ReLU())
        self.fuse = nn.Sequential(nn.Linear(4 * h + h, h), nn.ReLU(), nn.Dropout(dropout))
        self.head = nn.Linear(h, 1)

    def forward(self, b: dict) -> torch.Tensor:
        G = b["x_gene"].shape[0]; B = b["num_graphs"]
        h = torch.cat([self.gene_enc(b["x_gene"]), self.path_enc(b["x_path"])], 0)
        e = self.evidence_enc(b["edge_attr"])
        if self.relation_specific:
            e = e + self.rel_emb(b["edge_rel"])
        for layer in self.layers:
            h = layer(h, b["edge_index"], b["edge_rel"], e)
        hg, hp = h[:G], h[G:]
        pooled = torch.cat([scatter_mean(hg, b["gene_batch"], B), hg[b["source_idx"]], hg[b["target_idx"]],
                            scatter_mean(hp, b["path_batch"], B) if hp.shape[0] else torch.zeros(B, h.shape[1], device=h.device)], 1)
        z = self.fuse(torch.cat([pooled, self.ctx_enc(b["ctx"])], 1))
        return self.head(z).squeeze(-1)

    @torch.no_grad()
    def predict(self, b: dict, threshold=0.5, mc_samples=0) -> list[dict]:
        """Per-path outputs. Evidence identifiers/nodes come from the stored path record
        (meta), not from model internals. Optional MC-dropout std as uncertainty."""
        was_training = self.training
        try:
            self.eval()
            p = torch.sigmoid(self(b))
            unc = [None] * len(p)
            if mc_samples > 0:
                self.train()  # dropout on; LayerNorm has no batch stats so this is safe
                draws = torch.stack([torch.sigmoid(self(b)) for _ in range(mc_samples)])
                unc = draws.std(0).tolist()
        finally:
            self.train(was_training)
        return [{"path_id": m["path_id"], "predicted_label": int(p[i] >= threshold), "positive_probability": float(p[i]),
                 "path_score": float(torch.logit(p[i].clamp(1e-6, 1 - 1e-6))),
                 "uncertainty_mc_dropout_std": unc[i], "nodes": m["nodes"], "gene_symbols": m["gene_symbols"],
                 "supporting_evidence_ids": m["evidence_ids"]}
                for i, m in enumerate(b["meta"])]


def to_device(b: dict, device) -> dict:
    return {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in b.items()}
