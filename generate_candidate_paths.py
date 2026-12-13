#!/usr/bin/env python
"""Generate candidate molecular paths from the heterogeneous graph."""
import argparse, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from src.common import load_config, resolve, write_json, write_jsonl
from src.graph.builder import load_graph_tables
from src.paths.path_generator import generate_candidate_paths
import pandas as pd


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config"); ap.add_argument("--graph-dir"); ap.add_argument("--out")
    ap.add_argument("--max-length", type=int); ap.add_argument("--min-score", type=int)
    ap.add_argument("--max-per-pair", type=int); ap.add_argument("--max-total", type=int)
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    return run(cfg, a)


def run(cfg, a):
    gp = cfg.get("path_generation") or {}
    params = dict(gp)
    for k, v in (("max_path_length", a.max_length), ("min_string_score", a.min_score),
                 ("max_paths_per_pair", a.max_per_pair), ("max_total_paths", a.max_total)):
        if v is not None:
            params[k] = v
    nodes, edges = load_graph_tables(resolve(a.graph_dir or cfg["paths"]["graph_dir"]))
    paths, evid, manifest = generate_candidate_paths(nodes, edges, params)
    out = resolve(a.out or cfg["paths"]["paths_dir"])
    write_jsonl(out / "candidate_paths.jsonl", paths)
    write_jsonl(out / "path_evidence.jsonl", evid)
    from src.paths.evidence import split_path_evidence
    _man = split_path_evidence(out / "path_evidence.jsonl")
    print(f"path_evidence split into {len(_man['parts'])} parts (<=25MiB each) for repository storage")
    flat = [{**{k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in p.items()}} for p in paths]
    pd.DataFrame(flat).to_csv(out / "candidate_paths.csv", index=False)
    write_json(out / "path_generation_manifest.json", manifest)
    print(f"candidate paths: {manifest['total_paths']}  rejections: {manifest['rejected_paths_and_hops']}")
    if "warning" in manifest:
        print("WARNING:", manifest["warning"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
