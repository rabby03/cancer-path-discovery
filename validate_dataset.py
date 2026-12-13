#!/usr/bin/env python
"""Validate seed file, enrichment outputs, graph, candidate paths, and annotations."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd
from src.common import load_config, read_json, read_jsonl, resolve
from src.dataset.annotations import AnnotationError, load_reviewed
from src.graph.builder import load_graph_tables, validate_graph


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__); ap.add_argument("--config")
    cfg = load_config(ap.parse_args(argv).config); P = cfg["paths"]
    errors, warns = [], []
    seeds = pd.read_csv(resolve(P["seed_genes"]), dtype=str).fillna("")
    if seeds["gene_symbol"].duplicated().any(): errors.append("duplicate seed genes")
    lab = seeds[seeds["cancer_role"].isin(["oncogene", "tumor_suppressor"])]
    print(f"seed genes: {len(seeds)} ({len(lab)} labelled, {len(seeds) - len(lab)} unlabelled intermediates)")
    man = resolve(P["enriched_dir"]) / "enrichment_manifest.json"
    if man.exists():
        for n, b in read_json(man)["apis"].items():
            print(f"enrichment {n}: {b['status']}")
            if b["status"] in ("failed", "empty", "partial_success"):
                warns.append(f"{n} enrichment status {b['status']}")
    else:
        warns.append("no enrichment manifest (run enrich_dataset.py)")
    gd = resolve(P["graph_dir"])
    if (gd / "nodes.csv").exists():
        nodes, edges = load_graph_tables(gd)
        v = validate_graph(nodes, edges); errors += v["errors"]; warns += v["warnings"]
        print(f"graph: {len(nodes)} nodes, {len(edges)} edges, valid={v['valid']}")
    else:
        errors.append("graph not built (run build_graph.py)")
    pj = resolve(P["paths_dir"]) / "candidate_paths.jsonl"; ids = None
    if pj.exists():
        paths = read_jsonl(pj); ids = {p["path_id"] for p in paths}
        if len(ids) != len(paths): errors.append("duplicate path ids")
        if any(p["path_length"] != len(p["nodes"]) - 1 or len(set(p["nodes"])) != len(p["nodes"]) for p in paths): errors.append("invalid path structure")
        if any(not h["edge_ids"] for p in paths for h in p["edges"]): errors.append("path hop without evidence")
        print(f"candidate paths: {len(paths)}")
        if not paths: warns.append("0 candidate paths")
    else:
        errors.append("candidate paths not generated")
    ap_ = resolve(P["reviewed_annotations"])
    if ap_.exists():
        try:
            print("reviewed labelled paths:", len(load_reviewed(ap_, ids)))
        except AnnotationError as e:
            errors.append(str(e))
    else:
        warns.append("no reviewed annotations (data/annotations/path_annotations.csv): supervised training NOT possible")
    for w in warns: print("WARNING:", w)
    for e in errors: print("ERROR:", e)
    print("VALIDATION", "FAILED" if errors else f"PASSED (structural checks only; {len(warns)} warnings - see above)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
