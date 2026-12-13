from pathlib import Path
import pandas as pd
import networkx as nx

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"

def build_graph():
    genes=pd.read_csv(DATA/"seed_cancer_genes.csv").fillna("")
    G=nx.MultiDiGraph()
    for _,r in genes.iterrows():
        G.add_node(r.gene_symbol,node_type="gene",seed_label=r.seed_label,
                   description=r.description)
    edge_files=[DATA/"seed_interactions.csv", DATA/"enriched"/"string_interactions.csv"]
    for file in edge_files:
        if not file.exists(): continue
        df=pd.read_csv(file).fillna("")
        for _,r in df.iterrows():
            s,t=r.get("source_gene",""),r.get("target_gene","")
            if not s or not t: continue
            G.add_node(s,node_type="gene"); G.add_node(t,node_type="gene")
            G.add_edge(s,t,relation=r.get("relation","unknown"),
                       source=r.get("source","seed"),score=r.get("combined_score",""))
    return G

if __name__=="__main__":
    g=build_graph()
    print(f"Graph: {g.number_of_nodes()} nodes, {g.number_of_edges()} directed edges")
