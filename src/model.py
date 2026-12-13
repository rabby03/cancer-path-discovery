import torch
from torch import nn
import torch.nn.functional as F

class RelationalGraphConv(nn.Module):
    """Small relation-aware message-passing layer for a directed gene graph."""
    def __init__(self, in_dim, out_dim, num_relations):
        super().__init__()
        self.self_linear=nn.Linear(in_dim,out_dim)
        self.rel_linears=nn.ModuleList([nn.Linear(in_dim,out_dim,bias=False)
                                        for _ in range(num_relations)])
        self.norm=nn.LayerNorm(out_dim)

    def forward(self, x, edge_index, edge_type):
        # edge_index: [2,E], directed source -> target
        out=self.self_linear(x)
        if edge_index.numel():
            src,dst=edge_index
            for rel,linear in enumerate(self.rel_linears):
                mask=(edge_type==rel)
                if mask.any():
                    msg=linear(x[src[mask]])
                    agg=torch.zeros_like(out)
                    agg.index_add_(0,dst[mask],msg)
                    deg=torch.zeros(x.size(0),device=x.device)
                    deg.index_add_(0,dst[mask],torch.ones_like(dst[mask],dtype=torch.float))
                    out=out+agg/deg.clamp_min(1).unsqueeze(-1)
        return F.relu(self.norm(out))

class CancerGeneGNN(nn.Module):
    """Gene-role baseline; not a path-level causal model."""
    def __init__(self, in_dim, hidden=64, num_relations=8, dropout=0.25):
        super().__init__()
        self.conv1=RelationalGraphConv(in_dim,hidden,num_relations)
        self.conv2=RelationalGraphConv(hidden,hidden,num_relations)
        self.dropout=dropout
        self.classifier=nn.Linear(hidden,2)

    def forward(self,x,edge_index,edge_type):
        x=self.conv1(x,edge_index,edge_type)
        x=F.dropout(x,p=self.dropout,training=self.training)
        x=self.conv2(x,edge_index,edge_type)
        return self.classifier(x)
