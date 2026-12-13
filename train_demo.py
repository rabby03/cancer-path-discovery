"""Tiny smoke-test trainer for the starter gene labels.

This is NOT a valid scientific benchmark: the seed set is tiny and imbalanced,
and labels are curated gene-role annotations. Replace with release-pinned,
cancer-context labels and leakage-safe splits before reporting results.
"""
from pathlib import Path
import sys
import pandas as pd
import networkx as nx
import torch
from sklearn.preprocessing import OneHotEncoder
from src.build_graph import build_graph
from src.model import CancerGeneGNN

ROOT=Path(__file__).resolve().parent
genes=pd.read_csv(ROOT/"data/seed_cancer_genes.csv").fillna("")
G=build_graph()
nodes=list(G.nodes()); idx={n:i for i,n in enumerate(nodes)}
relations=sorted({d.get("relation","unknown") for _,_,d in G.edges(data=True)})
rel_id={r:i for i,r in enumerate(relations)}
edge_src=[]; edge_dst=[]; edge_type=[]
for u,v,d in G.edges(data=True):
    edge_src.append(idx[u]); edge_dst.append(idx[v]); edge_type.append(rel_id[d.get("relation","unknown")])
edge_index=torch.tensor([edge_src,edge_dst],dtype=torch.long) if edge_src else torch.empty((2,0),dtype=torch.long)
edge_type=torch.tensor(edge_type,dtype=torch.long)
# Minimal node input: role labels are targets, not input features.
x=torch.eye(len(nodes),dtype=torch.float32)
label_map={"oncogene":0,"tumor_suppressor":1}
y=torch.full((len(nodes),),-1,dtype=torch.long)
for _,r in genes.iterrows():
    if r.gene_symbol in idx and r.seed_label in label_map:
        y[idx[r.gene_symbol]]=label_map[r.seed_label]
mask=y>=0
if mask.sum()<4:
    raise SystemExit("Not enough labeled seed genes.")
model=CancerGeneGNN(x.shape[1],hidden=32,num_relations=max(1,len(relations)))
opt=torch.optim.Adam(model.parameters(),lr=1e-3,weight_decay=1e-4)
for epoch in range(1,101):
    model.train(); opt.zero_grad()
    logits=model(x,edge_index,edge_type)
    loss=torch.nn.functional.cross_entropy(logits[mask],y[mask])
    loss.backward(); opt.step()
    if epoch%20==0: print(f"epoch={epoch:03d} training_loss={loss.item():.4f}")
print("Demo complete. Do not interpret training fit as generalization or discovery.")
