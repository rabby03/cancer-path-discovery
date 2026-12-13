#!/usr/bin/env python
"""Build the heterogeneous graph from seed genes + enriched evidence."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from src.common import load_config, resolve
from src.graph.builder import build_graph_tables, save_graph


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config"); ap.add_argument("--out")
    a = ap.parse_args(argv)
    cfg = load_config(a.config); P = cfg["paths"]
    nodes, edges = build_graph_tables(resolve(P["seed_genes"]), resolve(P["enriched_dir"]),
                                      resolve(P["optional_regulatory_evidence"]), cfg["graph"]["physical_min_score"])
    meta = save_graph(nodes, edges, resolve(a.out or P["graph_dir"]))
    print(meta["summary"]); print("validation:", meta["validation"])
    return 0 if meta["validation"]["valid"] else 1


if __name__ == "__main__":
    sys.exit(main())
