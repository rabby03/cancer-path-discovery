#!/usr/bin/env python
"""Retrieve STRING / MyGene.info / Reactome evidence. Failures are reported in
data/enriched/enrichment_manifest.json; previously saved valid records are kept."""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from src.common import ROOT, load_config, resolve
from src.enrichment.pipeline import run_enrichment


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genes"); ap.add_argument("--out"); ap.add_argument("--config")
    ap.add_argument("--sources", default="string,mygene,reactome")
    ap.add_argument("--string-score", type=int); ap.add_argument("--max-partners", type=int)
    ap.add_argument("--rounds", type=int)
    ap.add_argument("--max-retries", type=int); ap.add_argument("--backoff", type=float); ap.add_argument("--timeout", type=float)
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    e = cfg["enrichment"]
    if a.string_score is not None: e["string_min_score"] = a.string_score
    if a.max_partners is not None: e["string_max_partners"] = a.max_partners
    if a.rounds is not None: e["string_rounds"] = a.rounds
    if a.max_retries is not None: e["http_max_retries"] = a.max_retries
    if a.backoff is not None: e["http_backoff_seconds"] = a.backoff
    if a.timeout is not None: e["http_timeout"] = a.timeout
    m = run_enrichment(cfg, resolve(a.genes or cfg["paths"]["seed_genes"]), resolve(a.out or cfg["paths"]["enriched_dir"]),
                       resolve(cfg["paths"]["cache_dir"]), tuple(a.sources.split(",")))
    for n, b in m["apis"].items():
        print(f"{n:12s} status={b['status']:16s} ok={b.get('successful_records')} failed={b.get('failed_requests')} empty={b.get('empty_responses')}")
    for w in m["warnings"]:
        print("WARNING:", w)
    return 0 if all(b["status"] in ("success", "skipped") for b in m["apis"].values()) else 1


if __name__ == "__main__":
    sys.exit(main())
