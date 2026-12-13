"""Train a small gene-role GNN with separate train/validation/test gene splits.

IMPORTANT:
- This starter has only 15 labeled seed genes. Metrics are smoke-test outputs,
  not scientifically meaningful performance estimates.
- The graph topology is transductive (unlabeled nodes/edges are visible); labels
  are split by gene. For a rigorous study, use a larger release-pinned dataset,
  independent cancer cohorts, and leakage-aware graph construction.
"""
from pathlib import Path
import json, random
import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import train_test_split
from sklearn.metrics import (accuracy_score, balanced_accuracy_score, f1_score,
                             precision_score, recall_score, confusion_matrix,
                             classification_report)
from src.build_graph import build_graph
from src.model import CancerGeneGNN

SEED=42
random.seed(SEED); np.random.seed(SEED); torch.manual_seed(SEED)
ROOT=Path(__file__).resolve().parent
OUT=ROOT/"results"; OUT.mkdir(exist_ok=True)

genes=pd.read_csv(ROOT/"data/seed_cancer_genes.csv").fillna("")
label_map={"oncogene":0,"tumor_suppressor":1}
labeled=genes[genes.seed_label.isin(label_map)].copy()
if len(labeled)<10:
    raise SystemExit("Need at least 10 labeled genes for train/validation/test splitting.")

# Split labeled genes first; all labels for validation/test are withheld from training.
train_df, temp_df=train_test_split(
    labeled,test_size=0.40,random_state=SEED,stratify=labeled.seed_label)
val_df,test_df=train_test_split(
    temp_df,test_size=0.50,random_state=SEED,stratify=temp_df.seed_label)

G=build_graph()
nodes=sorted(G.nodes())
idx={n:i for i,n in enumerate(nodes)}
relations=sorted({d.get("relation","unknown") for _,_,d in G.edges(data=True)})
rel_id={r:i for i,r in enumerate(relations)}
src=[]; dst=[]; et=[]
for u,v,d in G.edges(data=True):
    src.append(idx[u]); dst.append(idx[v]); et.append(rel_id[d.get("relation","unknown")])
edge_index=torch.tensor([src,dst],dtype=torch.long) if src else torch.empty((2,0),dtype=torch.long)
edge_type=torch.tensor(et,dtype=torch.long)

# Structural node features, not gene IDs or target labels.
undirected=G.to_undirected()
deg=dict(undirected.degree())
in_deg=dict(G.in_degree()); out_deg=dict(G.out_degree())
x=torch.tensor([
    [np.log1p(deg.get(n,0)),np.log1p(in_deg.get(n,0)),np.log1p(out_deg.get(n,0)),
     float(G.nodes[n].get("node_type")=="gene")]
    for n in nodes
],dtype=torch.float32)

y=torch.full((len(nodes),),-1,dtype=torch.long)
for _,r in labeled.iterrows():
    if r.gene_symbol in idx:
        y[idx[r.gene_symbol]]=label_map[r.seed_label]

def ids(frame):
    return torch.tensor([idx[s] for s in frame.gene_symbol if s in idx],dtype=torch.long)
train_ids,val_ids,test_ids=ids(train_df),ids(val_df),ids(test_df)
if min(len(train_ids),len(val_ids),len(test_ids))==0:
    raise SystemExit("A split is empty. Add more labeled genes or adjust split ratios.")

model=CancerGeneGNN(in_dim=x.shape[1],hidden=32,
                    num_relations=max(1,len(relations)),dropout=0.25)
optimizer=torch.optim.Adam(model.parameters(),lr=0.01,weight_decay=1e-3)
best_val=float("inf"); best_state=None; patience=30; wait=0
train_labels=y[train_ids]

for epoch in range(1,301):
    model.train(); optimizer.zero_grad()
    logits=model(x,edge_index,edge_type)
    loss=torch.nn.functional.cross_entropy(logits[train_ids],train_labels)
    loss.backward(); optimizer.step()

    model.eval()
    with torch.no_grad():
        val_logits=model(x,edge_index,edge_type)
        val_loss=torch.nn.functional.cross_entropy(val_logits[val_ids],y[val_ids]).item()
    if val_loss < best_val:
        best_val=val_loss
        best_state={k:v.detach().cpu().clone() for k,v in model.state_dict().items()}
        wait=0
    else:
        wait+=1
    if epoch%25==0:
        print(f"epoch={epoch:03d} train_loss={loss.item():.4f} val_loss={val_loss:.4f}")
    if wait>=patience:
        print(f"Early stopping at epoch {epoch}")
        break

if best_state is None:
    raise SystemExit("Training failed to produce a checkpoint.")
model.load_state_dict(best_state)
model.eval()
with torch.no_grad():
    logits=model(x,edge_index,edge_type)
    pred=logits.argmax(dim=1)

def evaluate(name, node_ids):
    truth=y[node_ids].cpu().numpy()
    guess=pred[node_ids].cpu().numpy()
    return {
        "split":name,"n":int(len(truth)),
        "accuracy":float(accuracy_score(truth,guess)),
        "balanced_accuracy":float(balanced_accuracy_score(truth,guess)),
        "macro_f1":float(f1_score(truth,guess,average="macro",zero_division=0)),
        "macro_precision":float(precision_score(truth,guess,average="macro",zero_division=0)),
        "macro_recall":float(recall_score(truth,guess,average="macro",zero_division=0)),
        "confusion_matrix_labels_0_1":confusion_matrix(truth,guess,labels=[0,1]).tolist()
    }

metrics=[evaluate("train",train_ids),evaluate("validation",val_ids),evaluate("test",test_ids)]
report={
    "seed":SEED,
    "label_mapping":{"0":"oncogene","1":"tumor_suppressor"},
    "split_gene_symbols":{
        "train":train_df.gene_symbol.tolist(),
        "validation":val_df.gene_symbol.tolist(),
        "test":test_df.gene_symbol.tolist()
    },
    "metrics":metrics,
    "caveats":[
        "Only 15 labeled seed genes are included; test metrics are highly unstable.",
        "This is transductive node classification, not candidate-path discovery.",
        "Graph edges are visible across splits; only gene labels are withheld.",
        "Do not report these smoke-test metrics as evidence of generalization."
    ]
}
(OUT/"evaluation.json").write_text(json.dumps(report,indent=2))
torch.save({"model_state_dict":model.state_dict(),"input_dim":x.shape[1],
            "num_relations":max(1,len(relations)),"relations":relations,
            "label_mapping":{"oncogene":0,"tumor_suppressor":1},
            "seed":SEED},OUT/"best_model.pt")
print("\\nFinal evaluation:")
for m in metrics:
    print(f"{m['split']:>10} n={m['n']:2d} acc={m['accuracy']:.3f} "
          f"balanced_acc={m['balanced_accuracy']:.3f} macro_f1={m['macro_f1']:.3f}")
print(f"Saved: {OUT/'evaluation.json'}")
print(f"Saved: {OUT/'best_model.pt'}")
