import csv, json, sys
import numpy as np
sys.path.insert(0,'.')
from src.common import resolve
from src.evaluation.metrics import compute_metrics, mcc_sensitivity_specificity

preds=list(csv.DictReader(open(resolve('results/predictions/path_predictions.csv'))))
paths={p['path_id']:p for p in (json.loads(l) for l in open(resolve('data/candidate_paths/candidate_paths.jsonl')))}
for r in preds:
    r['prob']=float(r['positive_probability']); r['y']=int(float(r['label']))
    r['hops']=paths[r['path_id']]['path_length']; r['pair']=(paths[r['path_id']]['source_gene'],paths[r['path_id']]['target_gene'])

def show(name, rows):
    if not rows: print(name,'none'); return
    y=[r['y'] for r in rows]; p=[r['prob'] for r in rows]
    m=compute_metrics(y,p); e=mcc_sensitivity_specificity(y,p)
    def f(x): return f"{x:.3f}" if x is not None else "n/a(single-class)"
    print(f"{name}: n={len(rows)} pos={sum(y)} acc={f(m['accuracy'])} balacc={f(m['balanced_accuracy'])} macroF1={f(m['macro_f1'])} ROC={f(m['roc_auc'])} MCC={f(e['mcc'])}")

show('ALL test', preds)
show('hops 2-3 only (length-matched sensitivity)', [r for r in preds if r['hops'] in (2,3)])
show('hop<=3', [r for r in preds if r['hops']<=3])
show('hop4 only', [r for r in preds if r['hops']==4])
for h in (1,2,3,4): show(f'hop={h}', [r for r in preds if r['hops']==h])

# ranking metrics within endpoint pairs: Recall@k, Precision@k, NDCG@k averaged over pairs with >=1 positive
def ranking_metrics(k=10):
    from collections import defaultdict
    by=defaultdict(list)
    for r in preds: by[r['pair']].append(r)
    recs, precs, ndcgs = [],[],[]
    for pair, rows in by.items():
        pos=sum(r['y'] for r in rows)
        if pos==0: continue
        ranked=sorted(rows,key=lambda r:-r['prob'])[:k]
        hits=sum(r['y'] for r in ranked)
        recs.append(hits/pos); precs.append(hits/len(ranked))
        dcg=sum((2**r['y']-1)/np.log2(i+2) for i,r in enumerate(ranked))
        ideal=sorted(rows,key=lambda r:-r['y'])[:k]
        idcg=sum((2**r['y']-1)/np.log2(i+2) for i,r in enumerate(ideal))
        ndcgs.append(dcg/idcg if idcg else 0)
    print(f"ranking @{k}: pairs_with_pos={len(recs)} Recall@{k}={np.mean(recs):.3f} Precision@{k}={np.mean(precs):.3f} NDCG@{k}={np.mean(ndcgs):.3f}")
for k in (5,10,20): ranking_metrics(k)

# bootstrap CIs for GNN test metrics (path-level resampling)
rng=np.random.default_rng(42)
y=np.array([r['y'] for r in preds]); p=np.array([r['prob'] for r in preds])
vals={k:[] for k in ('balanced_accuracy','macro_f1','roc_auc','mcc')}
for b in range(1000):
    idx=rng.integers(0,len(y),len(y))
    if len(set(y[idx].tolist()))<2: continue
    m=compute_metrics(y[idx],p[idx]); e=mcc_sensitivity_specificity(y[idx],p[idx])
    vals['balanced_accuracy'].append(m['balanced_accuracy']); vals['macro_f1'].append(m['macro_f1']); vals['roc_auc'].append(m['roc_auc']); vals['mcc'].append(e['mcc'])
for k,v in vals.items():
    lo,hi=np.percentile(v,[2.5,97.5]); print(f"bootstrap {k}: {np.mean(v):.3f} 95% CI [{lo:.3f}, {hi:.3f}]")

# strong support: single PMID supporting >=2 edges / all edges, from detailed proofs
det=list(csv.DictReader(open(resolve('data/annotations/paper_validation_detailed.csv'))))
from collections import Counter
c=Counter()
for r in det:
    proof=json.loads(r['edge_proof'])
    pmids=[v['pmid'] for v in proof.values() if v]
    mc=Counter(pmids).most_common(1)
    mx=mc[0][1] if mc else 0
    c['paths']+=1
    if mx>=2: c['single_pmid_supports_>=2_edges']+=1
    if mx==len(proof): c['single_pmid_supports_all_edges']+=1
print('strong-support (detailed proofs):',dict(c))
